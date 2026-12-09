/* Dataset-independent classical, common/separate-nuisance and fixed ridge CCA.
   Extracted from thd_pls; legacy fitting, rank and inference policies are preserved. */
#include "thd_cca.h"
#include <limits.h>
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
/* EISPACK/f2c macros follow standard headers, as in thd_linalg.c. */
#include "eispack.h"

static int cca_error(char *err, int nerr, const char *fmt, ...)
{
   va_list ap;
   if (err && nerr > 0) {
      va_start(ap, fmt); vsnprintf(err, (size_t)nerr, fmt, ap); va_end(ap);
   }
   return 0;
}

static void *cca_array(size_t n, size_t p, size_t size)
{
   if (!n || !p || n > SIZE_MAX/size/p) return NULL;
   return calloc(n*p, size);
}

/* Inclusive upper tail with the same relative roundoff bound as PLSC. */
static int cca_null_exceeds(double value, double observed)
{
   return value>=observed || observed-value<=64*DBL_EPSILON*fmax(value,observed);
}

/* Release all fitted CCA state, including partially constructed models. */
void THD_cca_free(THD_cca_model *m)
{
   if (!m)
      return;
   free(m->xmean);
   free(m->ymean);
   free(m->xsd);
   free(m->ysd);
   free(m->xweight);
   free(m->yweight);
   free(m->xloading);
   free(m->yloading);
   free(m->rho);
   free(m->flags);
   free(m);
}

/* Center a block and compute training SDs before a thin, rank-revealing SVD.
   Constant columns stay in original feature order with exactly zero variance. */
static THD_svd *cca_block(const float *x, int n, int p, double tol, double *mean, double *sd,
                          char *err, int nerr)
{
   double *centered = cca_array(n, p, sizeof(double));
   THD_svd *svd = NULL;
   int i, j, constant;
   if (!centered) {
      cca_error(err, nerr, "cannot allocate centered CCA block");
      return NULL;
   }
   for (j = 0; j < p; j++) {
      constant = 1;
      for (i = 0; i < n; i++) {
         double value = x[(size_t)i * p + j];
         if (!isfinite(value)) {
            cca_error(err, nerr, "nonfinite CCA input at row %d, column %d", i + 1, j + 1);
            goto cleanup;
         }
         mean[j] += value;
         if (value != x[j])
            constant = 0;
      }
      mean[j] = constant ? x[j] : mean[j] / n;
      for (i = 0; i < n; i++) {
         double value = x[(size_t)i * p + j] - mean[j];
         centered[(size_t)i * p + j] = value;
         sd[j] = hypot(sd[j], value);
      }
      sd[j] /= sqrt((double)n - 1);
   }
   svd = THD_svd_prepare(centered, n, p, tol, THD_SVD_CANONICAL, err, nerr);
cleanup:
   free(centered);
   return svd;
}

/* Reduced residual coordinates already exclude the intercept. Their row mean
   is not a nuisance direction: use uncentered cross-products with df=n. */
static THD_svd *cca_residual_block(const double *x, int n, int p, double tol, double *sd, char *err,
                                   int nerr)
{
   int i, j;
   for (j = 0; j < p; j++) {
      for (i = 0; i < n; i++) {
         double value = x[(size_t)i * p + j];
         if (!isfinite(value)) {
            cca_error(err, nerr, "nonfinite CCA residual coordinate");
            return NULL;
         }
         sd[j] = hypot(sd[j], value);
      }
      sd[j] /= sqrt((double)n);
   }
   return THD_svd_prepare(x, n, p, tol, THD_SVD_CANONICAL, err, nerr);
}

/* Choose a retained training subspace. Splitting a tied PCA space would make
   the fitted estimand depend on the numerical library's arbitrary basis. */
static int cca_retained(const THD_svd *s, int cap, int rank, char *err, int nerr)
{
   int retained = cap > 0 && cap < rank ? cap : rank;
   if (retained < rank &&
       s->s[retained - 1] - s->s[retained] <= THD_CCA_GAP_TOL * s->s[retained - 1]) {
      cca_error(err, nerr, "CCA PCA cap splits a tied singular subspace");
      return 0;
   }
   return retained;
}

/* Back-project whitened coefficients into original feature coordinates.
   Structure loadings use the unwhitened covariance with unit-variance scores. */
static void cca_coefficients(const THD_svd *block, const double *rotation, int retained, int k,
                             const double *sd, double *weight, double *loading, int df)
{
   int j, a, c;
   double scale = sqrt((double)df);
   for (j = 0; j < block->p; j++)
      for (c = 0; c < k; c++) {
         size_t out = (size_t)j * k + c;
         if (sd[j] == 0) {
            loading[out] = NAN;
            continue;
         }
         for (a = 0; a < retained; a++) {
            double term = block->v[(size_t)j * block->r + a] * rotation[(size_t)a * k + c];
            weight[out] += scale * term / block->s[a];
            loading[out] += term * block->s[a] / scale / sd[j];
         }
      }
}

/* Remove previously selected coefficient directions twice to keep the null
   complement stable. q has dimension rows and stride columns; v is scratch. */
static double cca_remove_span(const double *q, double *v, int dimension, int stride, int count)
{
   int pass, i, j;
   double norm = 0;
   for (pass = 0; pass < 2; pass++)
      for (j = 0; j < count; j++) {
         double dot = 0;
         for (i = 0; i < dimension; i++)
            dot += q[(size_t)i * stride + j] * v[i];
         for (i = 0; i < dimension; i++)
            v[i] -= dot * q[(size_t)i * stride + j];
      }
   for (i = 0; i < dimension; i++)
      norm = hypot(norm, v[i]);
   return norm;
}

/* Complete canonical COEFFICIENTS in retained PCA coordinates, matching
   PermCCA's [A null(A')]. Whitened-score complements define different tails. */
static double *cca_complete(const THD_svd *block, const double *rotation, int retained, int k,
                            char *err, int nerr)
{
   double *q = cca_array(retained, retained, sizeof(double));
   double *v = cca_array(retained, 1, sizeof(double));
   double *out = cca_array(block->n, retained, sizeof(double));
   int i, j, a, count = 0, ok = 0;
   double norm, cutoff = 64 * DBL_EPSILON * retained;
   if (!q || !v || !out) {
      cca_error(err, nerr, "cannot allocate CCA null-space completion");
      goto cleanup;
   }
   /* A_pca = diag(1/s) rotation. QR fixes only its span, not CCA scores. */
   for (j = 0; j < k; j++) {
      norm = 0;
      for (a = 0; a < retained; a++) {
         v[a] = rotation[(size_t)a * k + j] / block->s[a];
         norm = hypot(norm, v[a]);
      }
      if (!isfinite(norm) || norm == 0)
         goto rank_failure;
      for (a = 0; a < retained; a++)
         v[a] /= norm;
      norm = cca_remove_span(q, v, retained, retained, count);
      if (norm <= cutoff)
         goto rank_failure;
      for (a = 0; a < retained; a++)
         q[(size_t)a * retained + count] = v[a] / norm;
      count++;
   }
   /* Project coordinate vectors into the complement; skip directions already
      spanned, but never drop a required retained dimension. */
   for (j = 0; j < retained && count < retained; j++) {
      memset(v, 0, (size_t)retained * sizeof(double));
      v[j] = 1;
      norm = cca_remove_span(q, v, retained, retained, count);
      if (norm <= cutoff)
         continue;
      for (a = 0; a < retained; a++)
         q[(size_t)a * retained + count] = v[a] / norm;
      count++;
   }
   if (count != retained)
      goto rank_failure;
   for (j = 0; j < retained; j++) {
      norm = 0;
      for (i = 0; i < block->n; i++) {
         double value = 0;
         for (a = 0; a < retained; a++)
            value +=
                block->u[(size_t)i * block->r + a] *
                (j < k ? rotation[(size_t)a * k + j] : block->s[a] * q[(size_t)a * retained + j]);
         out[(size_t)i * retained + j] = value;
         norm = hypot(norm, value);
      }
      if (!isfinite(norm) || norm == 0)
         goto rank_failure;
      /* Column scaling leaves every tail span unchanged and avoids artificial
         rank loss from mixing unit scores with raw-scale complement columns. */
      for (i = 0; i < block->n; i++)
         out[(size_t)i * retained + j] /= norm;
   }
   ok = 1;
   goto cleanup;
rank_failure:
   cca_error(err, nerr, "CCA null-space completion lost a required dimension");
cleanup:
   free(q);
   free(v);
   if (!ok) {
      free(out);
      out = NULL;
   }
   return out;
}

/* Training covariance units and stable singular-space ridge denominators.
   hypot avoids squaring a large singular value in the denominator. */
static int cca_ridge_scale(const THD_svd *s, int rank, int df, double alpha, double *tau, double *lambda,
                           double *denom, char *err, int nerr)
{
   int a;
   double sum = 0, penalty;
   for (a = 0; a < rank; a++) {
      double v = s->s[a] / sqrt((double)df);
      sum += v * v / rank;
   }
   *tau = sum;
   *lambda = alpha * sum;
   penalty = df * (*lambda);
   if (!isfinite(sum) || sum <= 0 || !isfinite(*lambda) || !isfinite(penalty))
      return cca_error(err, nerr, "unrepresentable ridge covariance/crossproduct penalty");
   for (a = 0; a < rank; a++)
      denom[a] = hypot(s->s[a], sqrt(penalty));
   return 1;
}

/* Back-project penalized-unit coefficients and residual-feature correlations.
   Each score SD is the norm of F*rotation, accumulated with hypot so strong
   ridge need not underflow a sum of squared shrinkage factors. */
static int cca_ridge_coefficients(const THD_svd *s, const double *rotation, int rank, int k,
                                  const double *denom, int df, const double *sd, double *weight,
                                  double *loading, double *score_sd, char *err, int nerr)
{
   int a, c, j;
   double scale = sqrt((double)df);
   for (c = 0; c < k; c++) {
      for (a = 0; a < rank; a++)
         score_sd[c] = hypot(score_sd[c], (s->s[a] / denom[a]) * rotation[(size_t)a * k + c]);
      if (!isfinite(score_sd[c]) || score_sd[c] <= 0)
         return cca_error(err, nerr, "unrepresentable ridge score normalization");
      for (j = 0; j < s->p; j++) {
         size_t out = (size_t)j * k + c;
         if (sd[j] == 0) {
            loading[out] = NAN;
            continue;
         }
         for (a = 0; a < rank; a++) {
            double rot = rotation[(size_t)a * k + c], v = s->v[(size_t)j * s->r + a];
            weight[out] += scale * (v * rot) / denom[a];
            loading[out] += v * ((s->s[a] / scale) / sd[j]) * ((s->s[a] / denom[a]) * rot / score_sd[c]);
         }
         if (!isfinite(weight[out]) || !isfinite(loading[out]))
            return cca_error(err, nerr, "nonfinite ridge coefficient/loading");
      }
   }
   return 1;
}

/* Actual training Pearson correlations, independent of the objective roots.
   Compute standardized score vectors from U and F*rotation/SD; this avoids
   dividing a possibly underflowing root by the product of two very small SDs. */
static int cca_ridge_correlations(const THD_svd *sx, const THD_svd *sy, const THD_svd *cross, int rx,
                                  int ry, const double *dx, const double *dy, THD_cca_ridge *ridge,
                                  char *err, int nerr)
{
   double *x = cca_array(sx->n, 1, sizeof(double)), *y = cca_array(sx->n, 1, sizeof(double));
   int i, a, c, ok = 0, k = cross->r, n = sx->n;
   if (!x || !y) {
      cca_error(err, nerr, "cannot allocate ridge score correlation scratch");
      goto cleanup;
   }
   for (c = 0; c < k; c++) {
      double mx = 0, my = 0, nx = 0, ny = 0, value = 0;
      for (i = 0; i < n; i++) {
         x[i] = y[i] = 0;
         for (a = 0; a < rx; a++)
            x[i] += sx->u[(size_t)i * sx->r + a] *
                    ((sx->s[a] / dx[a]) * cross->u[(size_t)a * k + c] / ridge->xscore_sd[c]);
         for (a = 0; a < ry; a++)
            y[i] += sy->u[(size_t)i * sy->r + a] *
                    ((sy->s[a] / dy[a]) * cross->v[(size_t)a * k + c] / ridge->yscore_sd[c]);
         mx += x[i] / n;
         my += y[i] / n;
      }
      for (i = 0; i < n; i++) {
         nx = hypot(nx, x[i] - mx);
         ny = hypot(ny, y[i] - my);
      }
      if (!isfinite(nx) || !isfinite(ny) || nx <= 0 || ny <= 0) {
         cca_error(err, nerr, "undefined ridge training score correlation");
         goto cleanup;
      }
      for (i = 0; i < n; i++)
         value += ((x[i] - mx) / nx) * ((y[i] - my) / ny);
      if (!isfinite(value) || fabs(value) > 1 + 64 * DBL_EPSILON * n) {
         cca_error(err, nerr, "ridge training correlation exceeds one beyond roundoff");
         goto cleanup;
      }
      ridge->training_correlations[c] = fmax(-1, fmin(1, value));
   }
   ok = 1;
cleanup:
   free(x);
   free(y);
   return ok;
}
/* Fit principal angles without p-by-p covariance storage. Ordinary inputs are
   centered floats; residual inputs are doubles already excluding the intercept.
   df=0 preserves legacy normalization; positive df supplies training residual
   capacity. If both saved factor pointers are supplied, transfer their ownership
   only on success. Callers initialize these outputs to NULL. Optional ridge
   state selects the fixed-penalty compact solve; legacy callers pass NULL. */
static THD_cca_model *cca_fit_factors(const void *x, const void *y, int n, int p, int q, int pca_x,
                                   int pca_y, double tol, int residual, double **xc, double **yc,
                                   char *err, int nerr, int df,
                                   THD_svd **saved_x, THD_svd **saved_y, THD_cca_ridge *ridge)
{
   THD_cca_model *m = NULL;
   THD_svd *sx = NULL, *sy = NULL, *cross = NULL;
   double *product = NULL, *dx = NULL, *dy = NULL, roundoff;
   int i, j, a, b, k, pivot, ok = 0;
   if (!x || !y || n < 2 || p < 1 || q < 1 || pca_x < 0 || pca_y < 0 || !isfinite(tol) ||
       tol <= 0 || tol >= 1 || (size_t)n > SIZE_MAX / sizeof(double) / (size_t)p ||
       (size_t)n > SIZE_MAX / sizeof(double) / (size_t)q) {
      cca_error(err, nerr, "invalid CCA dimensions, PCA caps or rank tolerance");
      return NULL;
   }
   m = calloc(1, sizeof(*m));
   if (!m) {
      cca_error(err, nerr, "cannot allocate CCA model");
      return NULL;
   }
   m->n = n;
   m->residual = residual;
   m->df = df > 0 ? df : (residual ? n : n - 1);
   m->p = p;
   m->q = q;
   m->pca_x = pca_x;
   m->pca_y = pca_y;
   m->rank_tol = tol;
   m->xmean = cca_array(p, 1, sizeof(double));
   m->ymean = cca_array(q, 1, sizeof(double));
   m->xsd = cca_array(p, 1, sizeof(double));
   m->ysd = cca_array(q, 1, sizeof(double));
   if (!m->xmean || !m->ymean || !m->xsd || !m->ysd)
      goto allocation_failure;
   sx = residual ? cca_residual_block(x, n, p, tol, m->xsd, err, nerr)
                 : cca_block(x, n, p, tol, m->xmean, m->xsd, err, nerr);
   if (!sx)
      goto cleanup;
   sy = residual ? cca_residual_block(y, n, q, tol, m->ysd, err, nerr)
                 : cca_block(y, n, q, tol, m->ymean, m->ysd, err, nerr);
   if (!sy)
      goto cleanup;
   /* C2 residuals remain in original training rows; their covariance divisor
      and rank capacity exclude fitted nuisance, not merely the intercept.
      Legacy residual-coordinate paths keep df=n and their arithmetic unchanged. */
   if (residual && m->df != n) {
      double scale = sqrt((double)n / m->df);
      for (j = 0; j < p; j++) m->xsd[j] *= scale;
      for (j = 0; j < q; j++) m->ysd[j] *= scale;
   }
   /* Rank capacity is the training residual dimension. For the legacy rotated
      residual inputs this equals their number of coordinate rows. */
   m->rank_x = sx->rank < m->df ? sx->rank : m->df;
   m->rank_y = sy->rank < m->df ? sy->rank : m->df;
   if (!m->rank_x || !m->rank_y) {
      cca_error(err, nerr, residual ? "CCA requires nonzero residual rank in both blocks"
                                    : "CCA requires nonzero centered rank in both blocks");
      goto cleanup;
   }
   m->rx = cca_retained(sx, pca_x, m->rank_x, err, nerr);
   m->ry = cca_retained(sy, pca_y, m->rank_y, err, nerr);
   if (!m->rx || !m->ry)
      goto cleanup;
   m->k = k = m->rx < m->ry ? m->rx : m->ry;
   /* This equivalent subtraction avoids overflowing rx+ry for large designs. */
   m->forced = m->rx > m->df - m->ry ? m->rx - (m->df - m->ry) : 0;
   product = cca_array(m->rx, m->ry, sizeof(double));
   m->xweight = cca_array(p, k, sizeof(double));
   m->yweight = cca_array(q, k, sizeof(double));
   m->xloading = cca_array(p, k, sizeof(double));
   m->yloading = cca_array(q, k, sizeof(double));
   m->rho = cca_array(k, 1, sizeof(double));
   m->flags = cca_array(k, 1, sizeof(int));
   if (!product || !m->xweight || !m->yweight || !m->xloading || !m->yloading || !m->rho ||
       !m->flags)
      goto allocation_failure;
   if (ridge) {
      dx=cca_array(m->rx,1,sizeof(double));dy=cca_array(m->ry,1,sizeof(double));
      ridge->xscore_sd=cca_array(k,1,sizeof(double));
      ridge->yscore_sd=cca_array(k,1,sizeof(double));
      ridge->training_correlations=cca_array(k,1,sizeof(double));
      if (!dx || !dy || !ridge->xscore_sd || !ridge->yscore_sd || !ridge->training_correlations)
         goto allocation_failure;
      if (!cca_ridge_scale(sx,m->rx,m->df,ridge->alpha_x,&ridge->tau_x,&ridge->lambda_x,dx,err,nerr) ||
          !cca_ridge_scale(sy,m->ry,m->df,ridge->alpha_y,&ridge->tau_y,&ridge->lambda_y,dy,err,nerr)) goto cleanup;
      ridge->identifiability_scale=(sx->s[0]/dx[0])*(sy->s[0]/dy[0]);
      if (!isfinite(ridge->identifiability_scale) || ridge->identifiability_scale<=0) {
         cca_error(err,nerr,"unrepresentable ridge identification scale");goto cleanup;
      }
   }
   for (a = 0; a < m->rx; a++)
      for (b = 0; b < m->ry; b++)
         for (i = 0; i < n; i++)
            product[(size_t)a * m->ry + b] +=
                sx->u[(size_t)i * sx->r + a] * sy->u[(size_t)i * sy->r + b];
   /* Divide out the maximum contraction before SVD. Its rotations are unchanged,
      and identification thresholds remain meaningful under large penalties. */
   if (ridge)
      for (a=0;a<m->rx;a++) for (b=0;b<m->ry;b++)
         product[(size_t)a*m->ry+b] *= ((sx->s[a]/dx[a])/(sx->s[0]/dx[0]))*
                                       ((sy->s[b]/dy[b])/(sy->s[0]/dy[0]));
   cross = THD_svd_prepare(product, m->rx, m->ry, tol, THD_SVD_CANONICAL, err, nerr);
   if (!cross)
      goto cleanup;
   /* Classical angles, or ridge roots divided by maximum contraction, cannot
      exceed one. Permit accumulated dot-product roundoff only. */
   roundoff = 64 * DBL_EPSILON * n;
   for (a = 0; a < k; a++) {
      if (cross->s[a] > 1 + roundoff) {
         cca_error(err, nerr, "CCA correlation exceeds one beyond roundoff");
         goto cleanup;
      }
      m->rho[a] = fmin(1, cross->s[a]);
      if (m->rho[a] <= tol)
         m->flags[a] |= THD_CCA_ZERO;
      for (b = 0; b < a; b++)
         if (fabs(m->rho[a] - m->rho[b]) <= THD_CCA_GAP_TOL) {
            m->flags[a] |= THD_CCA_TIED;
            m->flags[b] |= THD_CCA_TIED;
         }
   }
   if (ridge) {
      for (a=0;a<k;a++) m->rho[a]*=ridge->identifiability_scale;
      if (!cca_ridge_coefficients(sx,cross->u,m->rx,k,dx,m->df,m->xsd,m->xweight,m->xloading,
                                  ridge->xscore_sd,err,nerr) ||
          !cca_ridge_coefficients(sy,cross->v,m->ry,k,dy,m->df,m->ysd,m->yweight,m->yloading,
                                  ridge->yscore_sd,err,nerr) ||
          !cca_ridge_correlations(sx,sy,cross,m->rx,m->ry,dx,dy,ridge,err,nerr)) goto cleanup;
   } else {
   cca_coefficients(sx, cross->u, m->rx, k, m->xsd, m->xweight, m->xloading, m->df);
   cca_coefficients(sy, cross->v, m->ry, k, m->ysd, m->yweight, m->yloading, m->df);
   }
   for (a = 0; a < k; a++) {
      pivot = 0;
      for (j = 1; j < p; j++)
         if (fabs(m->xweight[(size_t)j * k + a]) > fabs(m->xweight[(size_t)pivot * k + a]))
            pivot = j;
      if (m->xweight[(size_t)pivot * k + a] < 0) {
         for (j = 0; j < p; j++) {
            m->xweight[(size_t)j * k + a] *= -1;
            m->xloading[(size_t)j * k + a] *= -1;
         }
         for (j = 0; j < q; j++) {
            m->yweight[(size_t)j * k + a] *= -1;
            m->yloading[(size_t)j * k + a] *= -1;
         }
      }
   }
   if (xc && !m->forced && m->rho[0] < 1 - THD_CCA_GAP_TOL) {
      *xc = cca_complete(sx, cross->u, m->rx, k, err, nerr);
      if (!*xc)
         goto cleanup;
      *yc = cca_complete(sy, cross->v, m->ry, k, err, nerr);
      if (!*yc)
         goto cleanup;
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err, nerr, "cannot allocate CCA fit arrays");
cleanup:
   free(product);free(dx);free(dy);
   if (ok && saved_x && saved_y) {
      *saved_x = sx; *saved_y = sy;
      sx = sy = NULL;
   }
   THD_svd_free(sx);
   THD_svd_free(sy);
   THD_svd_free(cross);
   if (!ok) {
      if (xc) {
         free(*xc);
         *xc = NULL;
         free(*yc);
         *yc = NULL;
      }
      THD_cca_free(m);
      m = NULL;
   }
   return m;
}

/* Preserve legacy fitting/inference defaults; frozen C2/M9a requests save factors
   and a residual df distinct from the physical number of input rows. */
static THD_cca_model *cca_fit_core(const void *x, const void *y, int n, int p, int q, int px,
                                  int py, double tol, int residual, double **xc, double **yc,
                                  char *err, int nerr)
{
   return cca_fit_factors(x, y, n, p, q, px, py, tol, residual, xc, yc,
                          err, nerr, 0, NULL, NULL, NULL);
}

/* Public descriptive fit: avoid retaining inference-only completion arrays. */
THD_cca_model *THD_cca_fit(const float *x, const float *y, int n, int p, int q, int pca_x,
                           int pca_y, double tol, char *err, int nerr)
{
   return cca_fit_core(x, y, n, p, q, pca_x, pca_y, tol, 0, NULL, NULL, err, nerr);
}

/* Project either block through the immutable training model; a new row never
   contributes to means, PCA, ranks, normalization, signs or canonical weights. */
int THD_cca_project(const THD_cca_model *m, const float *x, const float *y, int n, double *xs,
                    double *ys, char *err, int nerr)
{
   int block, i, j, a;
   if (!m || m->residual || n < 1 || (!x && !y) || (!!x != !!xs) || (!!y != !!ys) ||
       (size_t)n > SIZE_MAX / sizeof(double) / (size_t)m->k)
      return cca_error(err, nerr, "invalid CCA projection arguments");
   for (block = 0; block < 2; block++) {
      const float *input = block ? y : x;
      const double *mean = block ? m->ymean : m->xmean;
      const double *weight = block ? m->yweight : m->xweight;
      double *output = block ? ys : xs;
      int p = block ? m->q : m->p;
      if (!input)
         continue;
      if ((size_t)n > SIZE_MAX / sizeof(float) / (size_t)p)
         return cca_error(err, nerr, "CCA projection size overflow");
      for (i = 0; i < n; i++) {
         for (a = 0; a < m->k; a++)
            output[(size_t)i * m->k + a] = 0;
         for (j = 0; j < p; j++) {
            double value = input[(size_t)i * p + j] - mean[j];
            if (!isfinite(value))
               return cca_error(err, nerr, "nonfinite CCA projection input");
            for (a = 0; a < m->k; a++)
               output[(size_t)i * m->k + a] += value * weight[(size_t)j * m->k + a];
         }
         for (a = 0; a < m->k; a++)
            if (!isfinite(output[(size_t)i * m->k + a]))
               return cca_error(err, nerr, "nonfinite CCA projected score");
      }
   }
   return 1;
}

/* Release a training transform, including any partially constructed state. */
static void cca_transform_clear(THD_cca_transform *t)
{
   free(t->mean);
   free(t->beta);
   free(t->singular);
   free(t->pca);
   free(t->excluded);
}

void THD_cca_train_free(THD_cca_train *fit)
{
   if (!fit) return;
   cca_transform_clear(&fit->x);
   cca_transform_clear(&fit->y);
   free(fit->zmean);
   free(fit->zscale);
   free(fit->design_projector);
   THD_cca_free(fit->model);
   free(fit);
}

/* Normalize training nuisance only. Retain all schema columns, even constants;
   their row-space projector later detects non-estimable held-out values. */
static double *cca_train_design(THD_cca_train *fit, const float *z, char *err, int nerr)
{
   int i, j, n = fit->n, nz = fit->nz, w = nz + 1;
   double *design = cca_array(n, w, sizeof(double));
   if (!design) {
      cca_error(err, nerr, "cannot allocate CCA training design");
      return NULL;
   }
   for (i = 0; i < n; i++) design[(size_t)i*w] = 1 / sqrt((double)n);
   for (j = 0; j < nz; j++) {
      double mean = 0, norm = 0;
      for (i = 0; i < n; i++) {
         double value = z[(size_t)i*nz+j];
         if (!isfinite(value)) {
            cca_error(err, nerr, "nonfinite CCA training nuisance");
            free(design);
            return NULL;
         }
         mean += value;
      }
      mean /= n;
      for (i = 0; i < n; i++) norm = hypot(norm, z[(size_t)i*nz+j] - mean);
      if (norm == 0) norm = 1;
      fit->zmean[j] = mean;
      fit->zscale[j] = norm;
      for (i = 0; i < n; i++)
         design[(size_t)i*w+j+1] = (z[(size_t)i*nz+j] - mean) / norm;
   }
   return design;
}

/* Fit nuisance to centered features, retaining coefficients and exclusions.
   Returned residuals remain in training-row order, with no second centering.
   SVD multiplication implements D^+ without forming an n-by-n projector. */
static double *cca_train_residual(const float *value, int n, int p, int nz,
                                 const double *design, const THD_svd *s,
                                 double tol, THD_cca_transform *t, char *err, int nerr)
{
   int i, j, a, b, w = nz + 1;
   double *residual = NULL;
   t->p = p;
   t->mean = cca_array(p, 1, sizeof(double));
   t->beta = cca_array(w, p, sizeof(double));
   t->excluded = cca_array(p, 1, sizeof(unsigned char));
   residual = cca_array(n, p, sizeof(double));
   if (!t->mean || !t->beta || !t->excluded || !residual) {
      cca_error(err, nerr, "cannot allocate CCA training residuals");
      free(residual);
      return NULL;
   }
   for (j = 0; j < p; j++) {
      double original = 0, remaining = 0;
      for (i = 0; i < n; i++) {
         double v = value[(size_t)i*p+j];
         if (!isfinite(v)) {
            cca_error(err, nerr, "nonfinite CCA training feature");
            free(residual);
            return NULL;
         }
         t->mean[j] += v;
      }
      t->mean[j] /= n;
      for (i = 0; i < n; i++) {
         double v = value[(size_t)i*p+j] - t->mean[j];
         residual[(size_t)i*p+j] = v;
         original = hypot(original, v);
      }
      if (nz) {
         for (a = 0; a < s->rank; a++) {
            double dot = 0;
            for (i = 0; i < n; i++) dot += s->u[(size_t)i*s->r+a]*residual[(size_t)i*p+j];
            dot /= s->s[a];
            for (b = 0; b < w; b++) t->beta[(size_t)b*p+j] += s->v[(size_t)b*s->r+a]*dot;
         }
         for (i = 0; i < n; i++)
            for (b = 0; b < w; b++)
               residual[(size_t)i*p+j] -= design[(size_t)i*w+b]*t->beta[(size_t)b*p+j];
      }
      for (i = 0; i < n; i++) remaining = hypot(remaining, residual[(size_t)i*p+j]);
      if (remaining <= tol*original) {
         t->excluded[j] = 1;
         for (i = 0; i < n; i++) residual[(size_t)i*p+j] = 0;
      }
   }
   return residual;
}

/* Keep only feature-space PCA state: training-row singular vectors are scratch.
   The canonical weights already compose PCA, whitening and CCA rotations. */
static int cca_train_pca(THD_cca_transform *t, const THD_svd *s, int retained)
{
   int j, a;
   t->nsingular = s->r;
   t->retained = retained;
   t->singular = cca_array(s->r, 1, sizeof(double));
   t->pca = cca_array(t->p, retained, sizeof(double));
   if (!t->singular || !t->pca) return 0;
   memcpy(t->singular, s->s, (size_t)s->r*sizeof(double));
   for (j = 0; j < t->p; j++)
      for (a = 0; a < retained; a++)
         t->pca[(size_t)j*retained+a] = s->v[(size_t)j*s->r+a];
   return 1;
}

/* Shared frozen preprocessing for C2 and M9a. Only training data enter
   nuisance regression, feature masks, PCA, ranks, normalizations and signs. */
static THD_cca_train *cca_train_fit(const float *x, const float *y, const float *z,
                               int n, int p, int q, int nz, int px, int py,
                               double tol, char *err, int nerr, THD_cca_ridge *ridge)
{
   THD_cca_train *fit = NULL;
   THD_svd *design_svd = NULL, *sx = NULL, *sy = NULL;
   double *design = NULL, *xr = NULL, *yr = NULL;
   int i, j, a, w, ok = 0;
   size_t limit = THD_CCA_TEST_LIMIT / sizeof(double);
   if (!x || !y || n < 3 || p < 1 || q < 1 || nz < 0 || nz == INT_MAX ||
       (!!z != (nz > 0)) || px < 0 || py < 0 || !isfinite(tol) || tol <= 0 || tol >= 1) {
      cca_error(err, nerr, "invalid CCA training dimensions, nuisance or controls");
      return NULL;
   }
   w = nz + 1;
   if ((size_t)n > limit/p || (size_t)n > limit/q || (size_t)n > limit/w ||
       (size_t)w > limit/w || (size_t)w > limit/p || (size_t)w > limit/q) {
      cca_error(err, nerr, "excessive CCA training workspace dimensions");
      return NULL;
   }
   fit = calloc(1, sizeof(*fit));
   if (!fit) goto allocation_failure;
   fit->n = n; fit->nz = nz;
   if (nz) {
      fit->zmean = cca_array(nz, 1, sizeof(double));
      fit->zscale = cca_array(nz, 1, sizeof(double));
      if (!fit->zmean || !fit->zscale) goto allocation_failure;
   }
   fit->design_projector = cca_array(w, w, sizeof(double));
   if (!fit->design_projector) goto allocation_failure;
   design = cca_train_design(fit, z, err, nerr);
   if (!design) goto cleanup;
   design_svd = THD_svd_prepare(design, n, w, tol, THD_SVD_CANONICAL, err, nerr);
   if (!design_svd) goto cleanup;
   fit->nuisance_rank = design_svd->rank;
   fit->df = n - fit->nuisance_rank;
   if (fit->df < 2) {
      cca_error(err, nerr, "CCA training nuisance leaves fewer than two residual dimensions");
      goto cleanup;
   }
   for (i = 0; i < w; i++)
      for (j = 0; j < w; j++)
         for (a = 0; a < design_svd->rank; a++)
            fit->design_projector[(size_t)i*w+j] +=
               design_svd->v[(size_t)i*design_svd->r+a]*design_svd->v[(size_t)j*design_svd->r+a];
   xr = cca_train_residual(x, n, p, nz, design, design_svd, tol, &fit->x, err, nerr);
   if (!xr) goto cleanup;
   yr = cca_train_residual(y, n, q, nz, design, design_svd, tol, &fit->y, err, nerr);
   if (!yr) goto cleanup;
   fit->model = cca_fit_factors(xr, yr, n, p, q, px, py, tol, 1, NULL, NULL,
                                err, nerr, fit->df, &sx, &sy, ridge);
   if (!fit->model) goto cleanup;
   if (!cca_train_pca(&fit->x, sx, fit->model->rx) ||
       !cca_train_pca(&fit->y, sy, fit->model->ry)) goto allocation_failure;
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err, nerr, "cannot allocate CCA frozen training state");
cleanup:
   free(design); free(xr); free(yr);
   THD_svd_free(design_svd); THD_svd_free(sx); THD_svd_free(sy);
   if (!ok) { THD_cca_train_free(fit); fit = NULL; }
   return fit;
}

/* Classical C2 entry preserves the original arithmetic and interpretation. */
THD_cca_train *THD_cca_train_fit(const float *x, const float *y, const float *z, int n, int p, int q,
                                 int nz, int px, int py, double tol, char *err, int nerr)
{
   return cca_train_fit(x, y, z, n, p, q, nz, px, py, tol, err, nerr, NULL);
}

void THD_cca_ridge_free(THD_cca_ridge *r)
{
   if (!r)
      return;
   cca_transform_clear(&r->x);
   cca_transform_clear(&r->y);
   free(r->zmean);
   free(r->zscale);
   free(r->design_projector);
   free(r->xsd);
   free(r->ysd);
   free(r->xweight);
   free(r->yweight);
   free(r->xloading);
   free(r->yloading);
   free(r->objective_roots);
   free(r->flags);
   free(r->training_correlations);
   free(r->xscore_sd);
   free(r->yscore_sd);
   free(r);
}

/* Reuse C2 preprocessing, then move its owned transforms and compact ridge solve
   into a distinct public type. Temporary model rho never escapes as classical
   correlations. Cleanup retains only residual zero-mean scratch in that model. */
THD_cca_ridge *THD_cca_ridge_fit(const float *x, const float *y, const float *z, int n, int p, int q,
                                 int nz, int px, int py, double ax, double ay, double tol, char *err,
                                 int nerr)
{
   THD_cca_ridge *r;
   THD_cca_train *t;
   THD_cca_model *m;
   if (!isfinite(ax) || !isfinite(ay) || ax < 0 || ay < 0) {
      cca_error(err, nerr, "ridge penalties must be finite and nonnegative");
      return NULL;
   }
   r = calloc(1, sizeof(*r));
   if (!r) {
      cca_error(err, nerr, "cannot allocate ridge training state");
      return NULL;
   }
   r->alpha_x = ax;
   r->alpha_y = ay;
   t = cca_train_fit(x, y, z, n, p, q, nz, px, py, tol, err, nerr, r);
   if (!t) {
      THD_cca_ridge_free(r);
      return NULL;
   }
   m = t->model;
   r->n = n;
   r->p = p;
   r->q = q;
   r->k = m->k;
   r->nz = nz;
   r->px = px;
   r->py = py;
   r->rank_tol = tol;
   r->df = t->df;
   r->nuisance_rank = t->nuisance_rank;
   r->rank_x = m->rank_x;
   r->rank_y = m->rank_y;
   r->support_intersection = m->forced;
   r->x = t->x;
   r->y = t->y;
   memset(&t->x, 0, sizeof(t->x));
   memset(&t->y, 0, sizeof(t->y));
#define MOVE(field, from)                                                                               \
   r->field = from->field;                                                                              \
   from->field = NULL
   MOVE(zmean, t);
   MOVE(zscale, t);
   MOVE(design_projector, t);
   MOVE(xsd, m);
   MOVE(ysd, m);
   MOVE(xweight, m);
   MOVE(yweight, m);
   MOVE(xloading, m);
   MOVE(yloading, m);
   MOVE(flags, m);
#undef MOVE
   r->objective_roots = m->rho;
   m->rho = NULL;
   THD_cca_train_free(t);
   return r;
}
/* Row-local frozen projection. The opposite held-out block is inaccessible and
   grouping, metric centering and fold aggregation are deliberately outside it. */
int THD_cca_train_project(const THD_cca_train *fit, int block, const float *value,
                         int n, int p, const float *z, int nz, double *scores,
                         char *err, int nerr)
{
   const THD_cca_transform *t;
   const double *weight;
   double *row;
   int i, j, a, b, w, k, ok = 0;
   if (!fit || !fit->model || (block != THD_CCA_BLOCK_X && block != THD_CCA_BLOCK_Y) ||
       !value || !scores || n < 1 || nz != fit->nz || (!!z != (nz > 0)))
      return cca_error(err, nerr, "invalid CCA frozen projection arguments/nuisance");
   t = block == THD_CCA_BLOCK_X ? &fit->x : &fit->y;
   weight = block == THD_CCA_BLOCK_X ? fit->model->xweight : fit->model->yweight;
   w = nz + 1; k = fit->model->k;
   if (p != t->p || (size_t)n > SIZE_MAX/sizeof(double)/(size_t)k ||
       (size_t)n > SIZE_MAX/sizeof(float)/(size_t)p ||
       (size_t)n > SIZE_MAX/sizeof(float)/(size_t)w)
      return cca_error(err, nerr, "CCA frozen projection feature dimensions/size differ");
   row = cca_array(w, 1, sizeof(double));
   if (!row) return cca_error(err, nerr, "cannot allocate CCA frozen projection scratch");
   for (i = 0; i < n; i++) {
      double norm = 0, outside = 0;
      row[0] = 1 / sqrt((double)fit->n);
      for (j = 0; j < nz; j++) {
         double v = z[(size_t)i*nz+j];
         if (!isfinite(v)) {
            cca_error(err, nerr, "nonfinite CCA projection nuisance");
            goto cleanup;
         }
         row[j+1] = (v-fit->zmean[j])/fit->zscale[j];
      }
      for (j = 0; j < w; j++) {
         double projected = 0;
         norm = hypot(norm, row[j]);
         for (b = 0; b < w; b++) projected += row[b]*fit->design_projector[(size_t)b*w+j];
         outside = hypot(outside, row[j]-projected);
      }
      if (outside > fit->model->rank_tol*fmax(1, norm)) {
         cca_error(err, nerr, "held-out CCA nuisance outside training estimable space");
         goto cleanup;
      }
      for (a = 0; a < k; a++) scores[(size_t)i*k+a] = 0;
      for (j = 0; j < p; j++) {
         double v = value[(size_t)i*p+j] - t->mean[j];
         if (!isfinite(v)) {
            cca_error(err, nerr, "nonfinite CCA projection feature");
            goto cleanup;
         }
         if (t->excluded[j]) continue;
         for (b = 0; b < w; b++) v -= row[b]*t->beta[(size_t)b*p+j];
         for (a = 0; a < k; a++) scores[(size_t)i*k+a] += v*weight[(size_t)j*k+a];
      }
      for (a = 0; a < k; a++)
         if (!isfinite(scores[(size_t)i*k+a])) {
            cca_error(err, nerr, "nonfinite CCA frozen projected score");
            goto cleanup;
         }
   }
   ok = 1;
cleanup:
   free(row);
   return ok;
}

/* A borrowed stack view routes only projection through C2's already checked
   row-local transform. It owns nothing and cannot escape or enter inference. */
int THD_cca_ridge_project(const THD_cca_ridge *r, int block, const float *value, int n, int p,
                          const float *z, int nz, double *scores, char *err, int nerr)
{
   THD_cca_train t = {0};
   THD_cca_model m = {0};
   if (!r)
      return cca_error(err, nerr, "missing frozen ridge model");
   t.n = r->n;
   t.nz = r->nz;
   t.x = r->x;
   t.y = r->y;
   t.zmean = r->zmean;
   t.zscale = r->zscale;
   t.design_projector = r->design_projector;
   t.model = &m;
   m.k = r->k;
   m.rank_tol = r->rank_tol;
   m.xweight = r->xweight;
   m.yweight = r->yweight;
   return THD_cca_train_project(&t, block, value, n, p, z, nz, scores, err, nerr);
}
/* Scale each score column before accumulating: equivalent to Pearson on raw
   frozen scores, without overflow in finite large scores or their means/norms. */
int THD_cca_score_metrics(const THD_cca_train *fit, const double *xs, const double *ys,
                          int n, int units, int modes, double *values, int *flags,
                          char *err, int nerr)
{
   int i, a, k;
   if (!fit || !fit->model || !xs || !ys || !values || !flags || n < 1 ||
       units < 0 || modes < 1 || (size_t)modes > SIZE_MAX/sizeof(double))
      return cca_error(err,nerr,"invalid CCA score metric arguments");
   k = fit->model->k;
   if (k < 1 || (size_t)n > SIZE_MAX/sizeof(double)/(size_t)k)
      return cca_error(err,nerr,"invalid CCA score metric dimensions");
   for (i = 0; i < n; i++) for (a = 0; a < k; a++)
      if (!isfinite(xs[(size_t)i*k+a]) || !isfinite(ys[(size_t)i*k+a]))
         return cca_error(err,nerr,"nonfinite CCA score metric input");
   for (a = 0; a < modes; a++) {
      double sx = 0, sy = 0, mx = 0, my = 0, nx = 0, ny = 0, ox = 0, oy = 0, dot = 0;
      values[a] = NAN; flags[a] = 0;
      if (a >= k) flags[a] |= THD_CCA_EVAL_MISSING;
      else {
         if (fit->model->flags[a] & THD_CCA_ZERO) flags[a] |= THD_CCA_EVAL_ZERO;
         if (fit->model->flags[a] & THD_CCA_TIED) flags[a] |= THD_CCA_EVAL_TIED;
      }
      if (n < 3 || units < 2) flags[a] |= THD_CCA_EVAL_SMALL;
      if (flags[a]) continue;
      for (i = 0; i < n; i++) {
         sx = fmax(sx,fabs(xs[(size_t)i*k+a]));
         sy = fmax(sy,fabs(ys[(size_t)i*k+a]));
      }
      if (sx == 0 || sy == 0) { flags[a] |= THD_CCA_EVAL_CONSTANT; continue; }
      for (i = 0; i < n; i++) {
         mx += xs[(size_t)i*k+a]/sx; my += ys[(size_t)i*k+a]/sy;
      }
      mx /= n; my /= n;
      for (i = 0; i < n; i++) {
         double x = xs[(size_t)i*k+a]/sx, y = ys[(size_t)i*k+a]/sy;
         nx = hypot(nx,x-mx); ny = hypot(ny,y-my);
         ox = hypot(ox,x); oy = hypot(oy,y);
      }
      if (nx <= fit->model->rank_tol*fmax(1/sx,ox) ||
          ny <= fit->model->rank_tol*fmax(1/sy,oy)) {
         flags[a] |= THD_CCA_EVAL_CONSTANT; continue;
      }
      for (i = 0; i < n; i++)
         dot += ((xs[(size_t)i*k+a]/sx-mx)/nx)*((ys[(size_t)i*k+a]/sy-my)/ny);
      values[a] = fmax(-1,fmin(1,dot));
   }
   return 1;
}

/* All planned folds count, including NaNs from failed/undefined folds. */
int THD_cca_score_aggregate(const double *values, int nf, int modes,
                            double *mean, int *count, char *err, int nerr)
{
   int f, a;
   if (!values || !mean || !count || nf < 1 || modes < 1 ||
       (size_t)nf > SIZE_MAX/sizeof(double)/(size_t)modes)
      return cca_error(err,nerr,"invalid CCA aggregation dimensions");
   for (a = 0; a < modes; a++) {
      double sum = 0;
      count[a] = 0; mean[a] = NAN;
      for (f = 0; f < nf; f++) {
         double v = values[(size_t)f*modes+a];
         if (isnan(v)) continue;
         if (!isfinite(v) || fabs(v) > 1)
            return cca_error(err,nerr,"invalid CCA fold correlation");
         count[a]++; sum += v;
      }
      if (count[a] == nf) mean[a] = sum/nf;
   }
   return 1;
}

/* Borrow only the metric fields; objective roots never enter Pearson scoring. */
int THD_cca_ridge_metrics(const THD_cca_ridge *fit, const double *xs, const double *ys, int n, int units,
                          int modes, double *values, int *flags, char *err, int nerr)
{
   THD_cca_train t = {0};
   THD_cca_model m = {0};
   if (!fit)
      return cca_error(err, nerr, "missing ridge metric model");
   m.k = fit->k;
   m.flags = fit->flags;
   m.rank_tol = fit->rank_tol;
   t.model = &m;
   return THD_cca_score_metrics(&t, xs, ys, n, units, modes, values, flags, err, nerr);
}

/* Determine the actual maximum before the ordered tolerance tie-break. A
   running pairwise tie rule could drift across a chain of near-equal means. */
int THD_cca_ridge_select(const double *values, int nc, int nf, double *mean, int *count, int *selected,
                         char *err, int nerr)
{
   int c;
   double best = -INFINITY;
   if (!values || !mean || !count || !selected || nc < 1 || nf < 1 ||
       (size_t)nc > THD_CCA_TEST_LIMIT / sizeof(double) / (size_t)nf)
      return cca_error(err, nerr, "invalid ridge selection dimensions");
   *selected = -1;
   for (c = 0; c < nc; c++) {
      if (!THD_cca_score_aggregate(values + (size_t)c * nf, nf, 1, mean + c, count + c, err, nerr))
         return 0;
      if (isfinite(mean[c]) && mean[c] > best)
         best = mean[c];
   }
   for (c = 0; c < nc; c++)
      if (isfinite(mean[c]) && mean[c] >= best - THD_CCA_RIDGE_SELECTION_TOL) {
         *selected = c;
         break;
      }
   return 1;
}

/* Release every sequential inference array, including partial allocations. */
void THD_cca_null_free(THD_cca_null *r)
{
   if (!r)
      return;
   free(r->rho);
   free(r->statistics);
   free(r->p);
   free(r->p_fwer);
   free(r->mode_flags);
   free(r->test_flags);
   free(r->count);
   free(r);
}

/* A full-rank observation-space QR basis. Keeping this separate from THD_svd
   avoids pretending that QR's rank checks are another singular decomposition. */
typedef struct {
   int n, r;
   double *u;
} CCA_tail;

/* Release a partial or complete tail basis. */
static void cca_tail_free(CCA_tail *tail)
{
   if (tail) {
      free(tail->u);
      free(tail);
   }
}

/* Whiten a completed tail by twice-reorthogonalized QR. Canonical score
   columns can already be orthonormal: their repeated unit singular values
   need no SVD, and exposed EISPACK nonconvergence in the first calibration.
   Row permutation preserves this basis's within-block covariance. */
static CCA_tail *cca_tail(const double *complete, int n, int rank, int start, double tol, char *err,
                          int nerr)
{
   int i, j, width = rank - start, ok = 0;
   CCA_tail *tail = calloc(1, sizeof(*tail));
   double *v = cca_array(n, 1, sizeof(double));
   if (tail) {
      tail->n = n;
      tail->r = width;
      tail->u = cca_array(n, width, sizeof(double));
   }
   if (!tail || !tail->u || !v) {
      cca_error(err, nerr, "cannot allocate CCA sequential tail");
      goto cleanup;
   }
   for (j = 0; j < width; j++) {
      double norm;
      for (i = 0; i < n; i++)
         v[i] = complete[(size_t)i * rank + start + j];
      norm = cca_remove_span(tail->u, v, n, width, j);
      /* Completed columns have unit norm. A negligible QR residual is a
         numerical failure, never permission to reduce a hypothesis's dimension. */
      if (!isfinite(norm) || norm <= tol) {
         cca_error(err, nerr, "CCA sequential tail lost a required dimension");
         goto cleanup;
      }
      for (i = 0; i < n; i++)
         tail->u[(size_t)i * width + j] = v[i] / norm;
   }
   ok = 1;
cleanup:
   free(v);
   if (!ok) {
      cca_tail_free(tail);
      tail = NULL;
   }
   return tail;
}

/* Evaluate a crossproduct of orthonormal tail bases. n is the original ambient
   row count used for roundoff, including when separate coordinates are used.
   Permuted unit roots are +infinity, never clipped or dropped from the null. */
static int cca_wilks_product(double *product, int rx, int ry, int n, double tol,
                             double *statistic, char *err, int nerr)
{
   int a;
   THD_svd *s;
   double value = 0, roundoff = 64 * DBL_EPSILON * n;
   s = THD_svd_prepare(product, rx, ry, tol, THD_SVD_CANONICAL, err, nerr);
   if (!s)
      return 0;
   for (a = 0; a < s->r; a++) {
      double rho = s->s[a];
      if (rho > 1 + roundoff) {
         THD_svd_free(s);
         return cca_error(err, nerr, "CCA null correlation exceeds one beyond roundoff");
      }
      if (rho >= 1 - roundoff)
         value = INFINITY;
      else
         value -= log1p(-rho * rho);
   }
   THD_svd_free(s);
   *statistic = value;
   return 1;
}

/* Legacy common-row arithmetic and permutation side remain unchanged. */
static int cca_wilks(const CCA_tail *x, const CCA_tail *y, const int *rows, double tol,
                     double *product, double *statistic, char *err, int nerr)
{
   int i, a, b;
   memset(product, 0, (size_t)x->r*y->r*sizeof(double));
   for (i = 0; i < x->n; i++)
      for (a = 0; a < x->r; a++)
         for (b = 0; b < y->r; b++)
            product[(size_t)a*y->r+b] +=
                x->u[(size_t)i*x->r+a]*y->u[(size_t)rows[i]*y->r+b];
   return cca_wilks_product(product,x->r,y->r,x->n,tol,statistic,err,nerr);
}

/* Test the nested CCA hypotheses using PermCCA's completed coefficient spaces.
   Callers establish exchangeability and supply their validated row maps. */
static THD_cca_null *cca_permutation_core(const void *x, const void *y, int n, int p, int q,
                                          int pca_x, int pca_y, double tol, int np, const int *rows,
                                          int exact, int residual, char *err, int nerr)
{
   THD_cca_model *m = NULL;
   THD_cca_null *r = NULL;
   CCA_tail *tx = NULL, *ty = NULL;
   double *xc = NULL, *yc = NULL, *product = NULL, closed = 0;
   int *seen = NULL, i, ip = 0, k = 0, ok = 0, blocked = 0;
   char detail[512] = "";
   if (n < 2 || !rows || np < 1 || (exact != 0 && exact != 1) || (!exact && np < 2) ||
       (size_t)np > SIZE_MAX / sizeof(int) / (size_t)n) {
      cca_error(err, nerr, "invalid unrestricted CCA permutation configuration");
      return NULL;
   }
   seen = cca_array(n, 1, sizeof(int));
   if (!seen) {
      cca_error(err, nerr, "cannot allocate CCA mapping validation");
      return NULL;
   }
   for (ip = 0; ip < np; ip++) {
      memset(seen, 0, (size_t)n * sizeof(int));
      for (i = 0; i < n; i++) {
         int source = rows[(size_t)ip * n + i];
         if (source < 0 || source >= n || seen[source] || (!ip && source != i)) {
            cca_error(detail, sizeof(detail), "invalid/nonidentity CCA row map");
            goto cleanup;
         }
         seen[source] = 1;
      }
   }
   ip = 0;
   m = cca_fit_core(x, y, n, p, q, pca_x, pca_y, tol, residual, &xc, &yc, detail, sizeof(detail));
   if (!m)
      goto cleanup;
   if ((size_t)np > THD_CCA_TEST_LIMIT / sizeof(double) / (size_t)m->k) {
      cca_error(detail, sizeof(detail), "CCA null statistics exceed 256 MiB budget");
      goto cleanup;
   }
   r = calloc(1, sizeof(*r));
   if (!r)
      goto allocation_failure;
   r->k = m->k;
   r->nperm = np;
   r->is_exact = exact;
   r->rx = m->rx;
   r->ry = m->ry;
   r->rho = cca_array(m->k, 1, sizeof(double));
   r->statistics = cca_array(np, m->k, sizeof(double));
   r->p = cca_array(m->k, 1, sizeof(double));
   r->p_fwer = cca_array(m->k, 1, sizeof(double));
   r->mode_flags = cca_array(m->k, 1, sizeof(int));
   r->test_flags = cca_array(m->k, 1, sizeof(int));
   r->count = cca_array(m->k, 1, sizeof(int));
   if (!r->rho || !r->statistics || !r->p || !r->p_fwer || !r->mode_flags || !r->test_flags ||
       !r->count)
      goto allocation_failure;
   for (k = 0; k < m->k; k++) {
      r->rho[k] = m->rho[k];
      r->mode_flags[k] = m->flags[k];
      r->count[k] = -1;
      r->p[k] = r->p_fwer[k] = NAN;
      for (ip = 0; ip < np; ip++)
         r->statistics[(size_t)ip * m->k + k] = NAN;
      if (m->forced || m->rho[0] >= 1 - THD_CCA_GAP_TOL)
         r->test_flags[k] = THD_CCA_TEST_UNIT;
      else if (k && m->rho[k - 1] - m->rho[k] <= THD_CCA_GAP_TOL)
         r->test_flags[k] = THD_CCA_TEST_TIED_CUT;
   }
   /* A tied cut is not assigned an arbitrary basis-dependent p-value. Keep
      subsequent unadjusted tests, but never bypass it in the closure family. */
   for (k = 0; k < m->k; k++) {
      if (r->test_flags[k]) {
         blocked = 1;
         continue;
      }
      ip = 0;
      tx = cca_tail(xc, n, m->rx, k, tol, detail, sizeof(detail));
      if (!tx)
         goto cleanup;
      ty = cca_tail(yc, n, m->ry, k, tol, detail, sizeof(detail));
      if (!ty)
         goto cleanup;
      product = cca_array(tx->r, ty->r, sizeof(double));
      if (!product)
         goto allocation_failure;
      r->count[k] = 0;
      for (ip = 0; ip < np; ip++) {
         double *value = r->statistics + (size_t)ip * m->k + k;
         if (!cca_wilks(tx, ty, rows + (size_t)ip * n, tol, product, value, detail, sizeof(detail)))
            goto cleanup;
         /* A numerically zero observed tail has the minimum statistic and
            p=1, avoiding arbitrary comparisons of squared roundoff at zero. */
         if (!ip && m->rho[k] <= tol)
            *value = 0;
         if (!ip && !isfinite(*value)) {
            cca_error(detail, sizeof(detail), "singular observed CCA sequential statistic");
            goto cleanup;
         }
         if (cca_null_exceeds(*value, r->statistics[k]))
            r->count[k]++;
      }
      r->p[k] = (double)r->count[k] / np;
      if (blocked)
         r->test_flags[k] |= THD_CCA_TEST_CLOSURE;
      else {
         closed = fmax(closed, r->p[k]);
         r->p_fwer[k] = closed;
      }
      cca_tail_free(tx);
      tx = NULL;
      cca_tail_free(ty);
      ty = NULL;
      free(product);
      product = NULL;
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(detail, sizeof(detail), "cannot allocate CCA sequential inference");
cleanup:
   cca_tail_free(tx);
   cca_tail_free(ty);
   THD_cca_free(m);
   free(seen);
   free(xc);
   free(yc);
   free(product);
   if (!ok) {
      cca_error(err, nerr, "CCA hypothesis %d, arrangement %d: %s", k + 1, ip + 1, detail);
      THD_cca_null_free(r);
      r = NULL;
   }
   return r;
}

/* Preserve the original independent-subject entry point and arithmetic. */
THD_cca_null *THD_cca_permutation_test(const float *x, const float *y, int n, int p, int q, int px,
                                       int py, double tol, int np, const int *rows, int exact,
                                       char *err, int nerr)
{
   return cca_permutation_core(x, y, n, p, q, px, py, tol, np, rows, exact, 0, err, nerr);
}

/* Release every owned residual-space object, including partially built fits. */
void THD_cca_partial_free(THD_cca_partial *fit)
{
   if (!fit)
      return;
   THD_cca_free(fit->model);
   free(fit->basis);
   free(fit->x);
   free(fit->y);
   free(fit);
}

/* Complete an orthonormal nuisance span with Householder reflectors. h[n][r]
   is caller-owned scratch and is overwritten; return owned Q[n][n-r]. Shared
   by the legacy common design and C1, preserving the legacy loop order. */
static double *cca_basis_complement(double *h, int n, int r, char *err, int nerr)
{
   int i, j, a, d = n-r;
   double *basis = cca_array(n, d, sizeof(double));
   if (!basis) {
      cca_error(err, nerr, "cannot allocate CCA nuisance complement");
      return NULL;
   }
   /* Store normalized reflectors below each diagonal. Applying them to the
      unused coordinate axes in reverse order gives the residual columns of Q. */
   for (j = 0; j < r; j++) {
      double norm = 0;
      for (i = j; i < n; i++)
         norm = hypot(norm, h[(size_t)i * r + j]);
      if (norm <= 64 * DBL_EPSILON * n) {
         cca_error(err, nerr, "CCA nuisance basis lost a retained dimension");
         free(basis);
         return NULL;
      }
      h[(size_t)j * r + j] += copysign(norm, h[(size_t)j * r + j]);
      norm = 0;
      for (i = j; i < n; i++)
         norm = hypot(norm, h[(size_t)i * r + j]);
      for (i = j; i < n; i++)
         h[(size_t)i * r + j] /= norm;
      for (a = j + 1; a < r; a++) {
         double dot = 0;
         for (i = j; i < n; i++)
            dot += h[(size_t)i * r + j] * h[(size_t)i * r + a];
         for (i = j; i < n; i++)
            h[(size_t)i * r + a] -= 2 * dot * h[(size_t)i * r + j];
      }
   }
   for (a = 0; a < d; a++)
      basis[(size_t)(a + r) * d + a] = 1;
   for (j = r - 1; j >= 0; j--)
      for (a = 0; a < d; a++) {
         double dot = 0;
         for (i = j; i < n; i++)
            dot += h[(size_t)i * r + j] * basis[(size_t)i * d + a];
         for (i = j; i < n; i++)
            basis[(size_t)i * d + a] -= 2 * dot * h[(size_t)i * r + j];
      }
   return basis;
}

/* Build an orthonormal complement of [intercept, retained centered Z].
   Householder QR avoids decomposing a projector with repeated unit eigenvalues. */
static double *cca_residual_basis(const float *z, int n, int nz, double tol, int *rank, char *err,
                                  int nerr)
{
   double *scaled = NULL, *h = NULL, *basis = NULL;
   THD_svd *s = NULL;
   int i, j, r, d, ok = 0;
   scaled = cca_array(n, nz, sizeof(double));
   if (!scaled)
      goto allocation_failure;
   for (j = 0; j < nz; j++) {
      double mean = 0, norm = 0;
      for (i = 0; i < n; i++) {
         double value = z[(size_t)i * nz + j];
         if (!isfinite(value)) {
            cca_error(err, nerr, "nonfinite CCA nuisance at row %d, column %d", i + 1, j + 1);
            goto cleanup;
         }
         mean += value;
      }
      mean /= n;
      for (i = 0; i < n; i++) {
         double value = z[(size_t)i * nz + j] - mean;
         scaled[(size_t)i * nz + j] = value;
         norm = hypot(norm, value);
      }
      if (norm)
         for (i = 0; i < n; i++)
            scaled[(size_t)i * nz + j] /= norm;
   }
   s = THD_svd_prepare(scaled, n, nz, tol, THD_SVD_CANONICAL, err, nerr);
   if (!s)
      goto cleanup;
   r = 1 + (s->rank < n ? s->rank : n - 1);
   d = n - r;
   if (d < 2) {
      cca_error(err, nerr, "CCA nuisance leaves fewer than two residual dimensions");
      goto cleanup;
   }
   h = cca_array(n, r, sizeof(double));
   if (!h)
      goto allocation_failure;
   for (i = 0; i < n; i++) {
      h[(size_t)i * r] = 1 / sqrt((double)n);
      for (j = 1; j < r; j++)
         h[(size_t)i * r + j] = s->u[(size_t)i * s->r + j - 1];
   }
   basis = cca_basis_complement(h, n, r, err, nerr);
   if (!basis) goto cleanup;
   *rank = r;
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err, nerr, "cannot allocate CCA nuisance basis");
cleanup:
   free(scaled);
   free(h);
   THD_svd_free(s);
   if (!ok) {
      free(basis);
      basis = NULL;
   }
   return basis;
}

/* Transform one finite block to residual coordinates in double precision.
   Center before Q' multiplication to avoid cancellation from a large intercept. */
static double *cca_residual_coordinates(const float *x, int n, int p, const double *basis, int d,
                                        double tol, char *err, int nerr)
{
   double *out = cca_array(d, p, sizeof(double));
   int i, j, a;
   if (!out) {
      cca_error(err, nerr, "cannot allocate CCA residual coordinates");
      return NULL;
   }
   for (j = 0; j < p; j++) {
      double mean = 0, original = 0, residual = 0;
      for (i = 0; i < n; i++) {
         double value = x[(size_t)i * p + j];
         if (!isfinite(value)) {
            cca_error(err, nerr, "nonfinite CCA input at row %d, column %d", i + 1, j + 1);
            free(out);
            return NULL;
         }
         mean += value;
      }
      mean /= n;
      for (i = 0; i < n; i++) {
         double value = x[(size_t)i * p + j] - mean;
         original = hypot(original, value);
         for (a = 0; a < d; a++)
            out[(size_t)a * p + j] += basis[(size_t)i * d + a] * value;
      }
      for (a = 0; a < d; a++)
         residual = hypot(residual, out[(size_t)a * p + j]);
      /* Otherwise a completely explained block could acquire a spurious rank
         from roundoff, because its within-block relative cutoff is also tiny. */
      if (residual <= tol * original)
         for (a = 0; a < d; a++)
            out[(size_t)a * p + j] = 0;
   }
   return out;
}

/* C1 uses the full normalized design rank, including the intercept, whereas
   the legacy partial path keeps its historical rank calculation unchanged. */
static double *cca_separate_basis(const float *z, int n, int nz, double tol,
                                  int *rank, char *err, int nerr)
{
   THD_cca_train design_state = {0};
   THD_svd *s = NULL;
   double *design = NULL, *h = NULL, *basis = NULL;
   int i, j;
   design_state.n = n;
   design_state.nz = nz;
   if (nz) {
      design_state.zmean = cca_array(nz, 1, sizeof(double));
      design_state.zscale = cca_array(nz, 1, sizeof(double));
      if (!design_state.zmean || !design_state.zscale) {
         cca_error(err, nerr, "cannot allocate separate CCA nuisance normalization");
         goto cleanup;
      }
   }
   design = cca_train_design(&design_state, z, err, nerr);
   if (!design) goto cleanup;
   s = THD_svd_prepare(design, n, nz+1, tol, THD_SVD_CANONICAL, err, nerr);
   if (!s) goto cleanup;
   *rank = s->rank;
   if (n-s->rank < 2) {
      cca_error(err, nerr, "CCA nuisance leaves fewer than two residual dimensions");
      goto cleanup;
   }
   h = cca_array(n, s->rank, sizeof(double));
   if (!h) {
      cca_error(err, nerr, "cannot allocate separate CCA nuisance span");
      goto cleanup;
   }
   for (i = 0; i < n; i++)
      for (j = 0; j < s->rank; j++)
         h[(size_t)i*s->rank+j] = s->u[(size_t)i*s->r+j];
   basis = cca_basis_complement(h, n, s->rank, err, nerr);
cleanup:
   free(design_state.zmean);
   free(design_state.zscale);
   free(design);
   free(h);
   THD_svd_free(s);
   return basis;
}

/* Free partially or fully built C1 state; no arrays alias the input buffers. */
void THD_cca_separate_free(THD_cca_separate *fit)
{
   int side;
   if (!fit) return;
   for (side = 0; side < 2; side++) {
      THD_cca_separate_block *b = side ? &fit->y : &fit->x;
      free(b->basis);
      free(b->coordinates);
      free(b->sd);
      free(b->weight);
      free(b->loading);
   }
   free(fit->rho);
   free(fit->flags);
   free(fit);
}

/* Prepare one independent nuisance space and residual PCA. The caller owns
   returned factors and b's arrays, including partial state after failure. */
static THD_svd *cca_separate_block_fit(THD_cca_separate_block *b, const float *value,
                                       const float *z, int n, double tol, char *err, int nerr)
{
   THD_svd *s;
   b->basis = cca_separate_basis(z, n, b->nz, tol, &b->nuisance_rank, err, nerr);
   if (!b->basis) return NULL;
   b->d = n-b->nuisance_rank;
   b->coordinates = cca_residual_coordinates(value, n, b->p, b->basis, b->d, tol, err, nerr);
   if (!b->coordinates) return NULL;
   b->sd = cca_array(b->p, 1, sizeof(double));
   if (!b->sd) {
      cca_error(err, nerr, "cannot allocate separate CCA residual SDs");
      return NULL;
   }
   s = cca_residual_block(b->coordinates, b->d, b->p, tol, b->sd, err, nerr);
   if (!s) return NULL;
   b->rank = s->rank;
   if (!b->rank) {
      cca_error(err, nerr, "CCA requires nonzero residual rank in both blocks");
      THD_svd_free(s);
      return NULL;
   }
   b->retained = cca_retained(s, b->pca, b->rank, err, nerr);
   if (!b->retained) {
      THD_svd_free(s);
      return NULL;
   }
   return s;
}

/* Rank the union itself, rather than squaring its singular values in a Gram
   matrix. The latter loses the prescribed 1e-10 rank threshold near overlap. */
static int cca_separate_union(const THD_cca_separate *fit, char *err, int nerr)
{
   int i, width = fit->x.d+fit->y.d, rank = 0;
   double *joined = cca_array(fit->n, width, sizeof(double));
   THD_svd *s;
   if (!joined) {
      cca_error(err, nerr, "cannot allocate separate CCA ambient union");
      return 0;
   }
   for (i = 0; i < fit->n; i++) {
      memcpy(joined+(size_t)i*width, fit->x.basis+(size_t)i*fit->x.d,
             (size_t)fit->x.d*sizeof(double));
      memcpy(joined+(size_t)i*width+fit->x.d, fit->y.basis+(size_t)i*fit->y.d,
             (size_t)fit->y.d*sizeof(double));
   }
   s = THD_svd_prepare(joined, fit->n, width, fit->rank_tol, THD_SVD_CANONICAL, err, nerr);
   if (s) rank = s->rank;
   THD_svd_free(s);
   free(joined);
   return rank;
}

/* Lift retained left singular vectors, preserving the two distinct residual
   spaces. Their original-row inner product is Ux' Qx' Qy Uy. */
static double *cca_separate_lift(const THD_cca_separate_block *b, const THD_svd *s,
                                int n, char *err, int nerr)
{
   int i, a, j;
   double *lifted = cca_array(n, b->retained, sizeof(double));
   if (!lifted) {
      cca_error(err, nerr, "cannot allocate separate CCA lifted support");
      return NULL;
   }
   for (i = 0; i < n; i++)
      for (a = 0; a < b->d; a++)
         for (j = 0; j < b->retained; j++)
            lifted[(size_t)i*b->retained+j] +=
               b->basis[(size_t)i*b->d+a]*s->u[(size_t)a*s->r+j];
   return lifted;
}

/* Separate-space classical CCA; see the public contract and frozen C1 protocol
   for the covariance denominators and original-row geometry. */
THD_cca_separate *THD_cca_separate_fit(const float *x, const float *y,
   const float *zx, const float *zy, int n, int p, int q, int nzx, int nzy,
   int px, int py, double tol, char *err, int nerr)
{
   THD_cca_separate *fit = NULL;
   THD_svd *sx = NULL, *sy = NULL, *cross = NULL;
   double *ux = NULL, *uy = NULL, *product = NULL;
   int i, j, a, b, k, pivot, side, ok = 0;
   size_t limit = THD_CCA_TEST_LIMIT/sizeof(double);
   if (!x || !y || n < 3 || p < 1 || q < 1 || nzx < 0 || nzy < 0 ||
       nzx == INT_MAX || nzy == INT_MAX || (!!zx != (nzx > 0)) || (!!zy != (nzy > 0)) ||
       px < 0 || py < 0 || !isfinite(tol) || tol <= 0 || tol >= 1) {
      cca_error(err, nerr, "invalid separate CCA dimensions, nuisance or controls");
      return NULL;
   }
   /* Bound the union n-by-(dx+dy), input-sized scratch, and thin SVD factors
      before reading any input. This also bounds integer dimension sums. */
   if ((size_t)n > limit/(size_t)n/2 || (size_t)n > limit/(size_t)p ||
       (size_t)n > limit/(size_t)q || (size_t)n > limit/(size_t)(nzx+1) ||
       (size_t)n > limit/(size_t)(nzy+1)) {
      cca_error(err, nerr, "excessive separate CCA workspace dimensions");
      return NULL;
   }
   fit = calloc(1, sizeof(*fit));
   if (!fit) goto allocation_failure;
   fit->n = n; fit->rank_tol = tol;
   fit->x.p = p; fit->x.nz = nzx; fit->x.pca = px;
   fit->y.p = q; fit->y.nz = nzy; fit->y.pca = py;
   sx = cca_separate_block_fit(&fit->x, x, zx, n, tol, err, nerr);
   if (!sx) goto cleanup;
   sy = cca_separate_block_fit(&fit->y, y, zy, n, tol, err, nerr);
   if (!sy) goto cleanup;
   fit->union_dimension = cca_separate_union(fit, err, nerr);
   if (!fit->union_dimension) goto cleanup;
   fit->forced = fit->x.retained > fit->union_dimension-fit->y.retained ?
      fit->x.retained-(fit->union_dimension-fit->y.retained) : 0;
   fit->k = k = fit->x.retained < fit->y.retained ? fit->x.retained : fit->y.retained;
   ux = cca_separate_lift(&fit->x, sx, n, err, nerr);
   if (!ux) goto cleanup;
   uy = cca_separate_lift(&fit->y, sy, n, err, nerr);
   if (!uy) goto cleanup;
   product = cca_array(fit->x.retained, fit->y.retained, sizeof(double));
   fit->rho = cca_array(k, 1, sizeof(double));
   fit->flags = cca_array(k, 1, sizeof(int));
   for (side = 0; side < 2; side++) {
      THD_cca_separate_block *block = side ? &fit->y : &fit->x;
      block->weight = cca_array(block->p, k, sizeof(double));
      block->loading = cca_array(block->p, k, sizeof(double));
      if (!block->weight || !block->loading) goto allocation_failure;
   }
   if (!product || !fit->rho || !fit->flags) goto allocation_failure;
   for (a = 0; a < fit->x.retained; a++)
      for (b = 0; b < fit->y.retained; b++)
         for (i = 0; i < n; i++)
            product[(size_t)a*fit->y.retained+b] +=
               ux[(size_t)i*fit->x.retained+a]*uy[(size_t)i*fit->y.retained+b];
   cross = THD_svd_prepare(product, fit->x.retained, fit->y.retained, tol,
                           THD_SVD_CANONICAL, err, nerr);
   if (!cross) goto cleanup;
   for (a = 0; a < k; a++) {
      if (cross->s[a] > 1+64*DBL_EPSILON*n) {
         cca_error(err, nerr, "CCA correlation exceeds one beyond roundoff");
         goto cleanup;
      }
      fit->rho[a] = fmin(1, cross->s[a]);
      if (fit->rho[a] <= tol) fit->flags[a] |= THD_CCA_ZERO;
      for (b = 0; b < a; b++)
         if (fabs(fit->rho[a]-fit->rho[b]) <= THD_CCA_GAP_TOL) {
            fit->flags[a] |= THD_CCA_TIED;
            fit->flags[b] |= THD_CCA_TIED;
         }
   }
   cca_coefficients(sx, cross->u, fit->x.retained, k, fit->x.sd,
                    fit->x.weight, fit->x.loading, fit->x.d);
   cca_coefficients(sy, cross->v, fit->y.retained, k, fit->y.sd,
                    fit->y.weight, fit->y.loading, fit->y.d);
   for (a = 0; a < k; a++) {
      pivot = 0;
      for (j = 1; j < p; j++)
         if (fabs(fit->x.weight[(size_t)j*k+a]) > fabs(fit->x.weight[(size_t)pivot*k+a]))
            pivot = j;
      if (fit->x.weight[(size_t)pivot*k+a] < 0)
         for (side = 0; side < 2; side++) {
            THD_cca_separate_block *block = side ? &fit->y : &fit->x;
            for (j = 0; j < block->p; j++) {
               block->weight[(size_t)j*k+a] *= -1;
               block->loading[(size_t)j*k+a] *= -1;
            }
         }
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err, nerr, "cannot allocate separate CCA fit arrays");
cleanup:
   free(ux); free(uy); free(product);
   THD_svd_free(sx); THD_svd_free(sy); THD_svd_free(cross);
   if (!ok) { THD_cca_separate_free(fit); fit = NULL; }
   return fit;
}

/* Score through each block's own basis; scratch is private to this call. */
int THD_cca_separate_scores(const THD_cca_separate *fit, double *xs, double *ys,
                            char *err, int nerr)
{
   int side, i, a, j, k, d;
   double *reduced;
   if (!fit || !xs || !ys)
      return cca_error(err, nerr, "invalid separate CCA score arguments");
   d = fit->x.d > fit->y.d ? fit->x.d : fit->y.d;
   reduced = cca_array(d, fit->k, sizeof(double));
   if (!reduced) return cca_error(err, nerr, "cannot allocate separate CCA score scratch");
   for (side = 0; side < 2; side++) {
      const THD_cca_separate_block *b = side ? &fit->y : &fit->x;
      double *out = side ? ys : xs;
      memset(reduced, 0, (size_t)d*fit->k*sizeof(double));
      memset(out, 0, (size_t)fit->n*fit->k*sizeof(double));
      for (a = 0; a < b->d; a++)
         for (j = 0; j < b->p; j++)
            for (k = 0; k < fit->k; k++)
               reduced[(size_t)a*fit->k+k] += b->coordinates[(size_t)a*b->p+j]*b->weight[(size_t)j*fit->k+k];
      for (i = 0; i < fit->n; i++)
         for (a = 0; a < b->d; a++)
            for (k = 0; k < fit->k; k++)
               out[(size_t)i*fit->k+k] += b->basis[(size_t)i*b->d+a]*reduced[(size_t)a*fit->k+k];
   }
   free(reduced);
   return 1;
}

/* Validate C1's distinct X-coordinate stream before numerical work. Lehmer
   ranks enforce exhaustive uniqueness without sorting or modifying the maps. */
static int cca_separate_maps(int d, int np, const int *rows, int exact, char *err, int nerr)
{
   int i, j, ip, size = 1, ok = 0;
   int *seen = NULL;
   unsigned char *used = NULL;
   if (d < 2 || !rows || np < 1 || (exact != 0 && exact != 1) || (!exact && np < 2) ||
       (size_t)np > THD_CCA_TEST_LIMIT/sizeof(int)/(size_t)d)
      return cca_error(err,nerr,"invalid/excessive separate CCA mapping set");
   if (exact) {
      for (i = 2; i <= d; i++) {
         if (size > 100000/i)
            return cca_error(err,nerr,"exact separate CCA group exceeds 100000 arrangements");
         size *= i;
      }
      if (size != np) return cca_error(err,nerr,"incomplete exact separate CCA group");
      used = cca_array(size,1,sizeof(unsigned char));
      if (!used) goto allocation_failure;
   }
   seen = cca_array(d,1,sizeof(int));
   if (!seen) goto allocation_failure;
   for (ip = 0; ip < np; ip++) {
      int rank = 0;
      memset(seen,0,(size_t)d*sizeof(int));
      for (i = 0; i < d; i++) {
         int source = rows[(size_t)ip*d+i], smaller = 0;
         if (source < 0 || source >= d || seen[source] || (!ip && source != i)) {
            cca_error(err,nerr,"invalid/nonidentity separate CCA map at arrangement %d",ip+1);
            goto cleanup;
         }
         if (exact) {
            for (j = 0; j < source; j++) if (!seen[j]) smaller++;
            rank = rank*(d-i)+smaller;
         }
         seen[source] = 1;
      }
      if (exact) {
         if (used[rank]) {
            cca_error(err,nerr,"duplicate exact separate CCA arrangement");
            goto cleanup;
         }
         used[rank] = 1;
      }
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err,nerr,"cannot allocate separate CCA mapping validation");
cleanup:
   free(seen); free(used);
   return ok;
}

/* Recover retained coefficient coordinates from the immutable fitted weights.
   Re-decompose the owned coordinates only to recover their PCA support, never
   reselect it per permutation. cca_complete adds null(A_pca'), not null(scores'). */
static double *cca_separate_complete(const THD_cca_separate_block *b, int k, double tol,
                                     char *err, int nerr)
{
   THD_svd *s = THD_svd_prepare(b->coordinates,b->d,b->p,tol,THD_SVD_CANONICAL,err,nerr);
   double *rotation = NULL, *out = NULL;
   int a, j, c;
   if (!s) return NULL;
   if (s->rank != b->rank || cca_retained(s,b->pca,s->rank,err,nerr) != b->retained) {
      cca_error(err,nerr,"separate CCA retained support changed during inference");
      goto cleanup;
   }
   rotation = cca_array(b->retained,k,sizeof(double));
   if (!rotation) {
      cca_error(err,nerr,"cannot allocate separate CCA coefficient recovery");
      goto cleanup;
   }
   for (a = 0; a < b->retained; a++)
      for (c = 0; c < k; c++) {
         double dot = 0;
         for (j = 0; j < b->p; j++) dot += s->v[(size_t)j*s->r+a]*b->weight[(size_t)j*k+c];
         rotation[(size_t)a*k+c] = dot*s->s[a]/sqrt((double)b->d);
      }
   out = cca_complete(s,rotation,b->retained,k,err,nerr);
cleanup:
   free(rotation); THD_svd_free(s);
   return out;
}

/* Return Qx'Qy*Uy for a fixed orthonormal Y tail. This is a cross-space
   projection, NOT an orthonormal Y basis: normalizing/whitening it would erase
   the principal angles between the residual spaces and change the statistic. */
static double *cca_separate_fixed_tail(const THD_cca_separate *f, const CCA_tail *y,
                                       char *err, int nerr)
{
   double *lift = cca_array(f->n,y->r,sizeof(double));
   double *out = cca_array(f->x.d,y->r,sizeof(double));
   int i, a, j;
   if (!lift || !out) {
      cca_error(err,nerr,"cannot allocate separate CCA fixed-tail projection");
      free(lift); free(out);
      return NULL;
   }
   for (i = 0; i < f->n; i++)
      for (a = 0; a < f->y.d; a++)
         for (j = 0; j < y->r; j++)
            lift[(size_t)i*y->r+j] += f->y.basis[(size_t)i*f->y.d+a]*y->u[(size_t)a*y->r+j];
   for (a = 0; a < f->x.d; a++)
      for (i = 0; i < f->n; i++)
         for (j = 0; j < y->r; j++)
            out[(size_t)a*y->r+j] += f->x.basis[(size_t)i*f->x.d+a]*lift[(size_t)i*y->r+j];
   free(lift);
   return out;
}

/* Candidate C1 sequential tests using separate spaces, with the unchanged
   numerical policies. CLI enablement remains gated on fresh calibration. */
THD_cca_null *THD_cca_separate_test(const THD_cca_separate *f, int np, const int *rows,
                                   int exact, char *err, int nerr)
{
   THD_cca_null *r = NULL;
   CCA_tail *tx = NULL, *ty = NULL;
   double *xc = NULL, *yc = NULL, *fixed = NULL, *product = NULL, closed = 0;
   int i, a, b, side, k = 0, ip = 0, blocked = 0, ok = 0;
   size_t limit = THD_CCA_TEST_LIMIT/sizeof(double);
   char detail[512] = "";
   if (!f || f->n < 3 || f->k < 1 || !f->rho || !f->flags || !isfinite(f->rank_tol) ||
       f->rank_tol <= 0 || f->rank_tol >= 1 || (size_t)f->n > limit/(size_t)f->n/2) {
      cca_error(err,nerr,"invalid separate CCA inference fit");
      return NULL;
   }
   for (side = 0; side < 2; side++) {
      const THD_cca_separate_block *s = side ? &f->y : &f->x;
      if (s->d < 2 || s->d >= f->n || s->p < 1 || s->retained < f->k ||
          s->retained > s->rank || s->rank > s->d || s->rank > s->p || s->pca < 0 ||
          !s->basis || !s->coordinates || !s->weight || (size_t)f->n > limit/(size_t)s->p) {
         cca_error(err,nerr,"invalid separate CCA inference block");
         return NULL;
      }
   }
   if (np < 1 || (size_t)np > limit/(size_t)f->k) {
      cca_error(err,nerr,"invalid/excessive separate CCA null statistics");
      return NULL;
   }
   if (!cca_separate_maps(f->x.d,np,rows,exact,err,nerr)) return NULL;
   r = calloc(1,sizeof(*r));
   if (!r) goto allocation_failure;
   r->k = f->k; r->nperm = np; r->is_exact = exact;
   r->rx = f->x.retained; r->ry = f->y.retained;
   r->rho = cca_array(f->k,1,sizeof(double));
   r->statistics = cca_array(np,f->k,sizeof(double));
   r->p = cca_array(f->k,1,sizeof(double));
   r->p_fwer = cca_array(f->k,1,sizeof(double));
   r->count = cca_array(f->k,1,sizeof(int));
   r->mode_flags = cca_array(f->k,1,sizeof(int));
   r->test_flags = cca_array(f->k,1,sizeof(int));
   if (!r->rho || !r->statistics || !r->p || !r->p_fwer || !r->count || !r->mode_flags || !r->test_flags)
      goto allocation_failure;
   for (k = 0; k < f->k; k++) {
      r->rho[k] = f->rho[k]; r->mode_flags[k] = f->flags[k];
      r->p[k] = r->p_fwer[k] = NAN; r->count[k] = -1;
      for (ip = 0; ip < np; ip++) r->statistics[(size_t)ip*f->k+k] = NAN;
      if (f->forced || f->rho[0] >= 1-THD_CCA_GAP_TOL) r->test_flags[k] = THD_CCA_TEST_UNIT;
      else if (k && f->rho[k-1]-f->rho[k] <= THD_CCA_GAP_TOL) r->test_flags[k] = THD_CCA_TEST_TIED_CUT;
   }
   for (k = 0; k < f->k; k++) {
      if (r->test_flags[k]) { blocked = 1; continue; }
      ip = 0;
      if (!xc) {
         xc = cca_separate_complete(&f->x,f->k,f->rank_tol,detail,sizeof(detail));
         if (!xc) goto cleanup;
         yc = cca_separate_complete(&f->y,f->k,f->rank_tol,detail,sizeof(detail));
         if (!yc) goto cleanup;
      }
      tx = cca_tail(xc,f->x.d,r->rx,k,f->rank_tol,detail,sizeof(detail));
      if (!tx) goto cleanup;
      ty = cca_tail(yc,f->y.d,r->ry,k,f->rank_tol,detail,sizeof(detail));
      if (!ty) goto cleanup;
      fixed = cca_separate_fixed_tail(f,ty,detail,sizeof(detail));
      if (!fixed) goto cleanup;
      product = cca_array(tx->r,ty->r,sizeof(double));
      if (!product) goto allocation_failure;
      r->count[k] = 0;
      for (ip = 0; ip < np; ip++) {
         double *value = r->statistics+(size_t)ip*f->k+k;
         memset(product,0,(size_t)tx->r*ty->r*sizeof(double));
         for (i = 0; i < f->x.d; i++)
            for (a = 0; a < tx->r; a++)
               for (b = 0; b < ty->r; b++)
                  product[(size_t)a*ty->r+b] +=
                     tx->u[(size_t)rows[(size_t)ip*f->x.d+i]*tx->r+a]*fixed[(size_t)i*ty->r+b];
         if (!cca_wilks_product(product,tx->r,ty->r,f->n,f->rank_tol,value,detail,sizeof(detail)))
            goto cleanup;
         if (!ip && f->rho[k] <= f->rank_tol) *value = 0;
         if (!ip && !isfinite(*value)) {
            cca_error(detail,sizeof(detail),"singular observed separate CCA statistic");
            goto cleanup;
         }
         if (cca_null_exceeds(*value,r->statistics[k])) r->count[k]++;
      }
      r->p[k] = (double)r->count[k]/np;
      if (blocked) r->test_flags[k] |= THD_CCA_TEST_CLOSURE;
      else { closed = fmax(closed,r->p[k]); r->p_fwer[k] = closed; }
      cca_tail_free(tx); tx = NULL; cca_tail_free(ty); ty = NULL;
      free(fixed); fixed = NULL; free(product); product = NULL;
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(detail,sizeof(detail),"cannot allocate separate CCA inference");
cleanup:
   cca_tail_free(tx); cca_tail_free(ty);
   free(xc); free(yc); free(fixed); free(product);
   if (!ok) {
      cca_error(err,nerr,"separate CCA hypothesis %d, arrangement %d: %s",k+1,ip+1,detail);
      THD_cca_null_free(r); r = NULL;
   }
   return r;
}

/* Fit partial CCA in a shared Huh-Jhun residual basis (Winkler et al., 2020,
   doi:10.1016/j.neuroimage.2020.117065, Section 2.6). No subject-row shuffling. */
THD_cca_partial *THD_cca_partial_fit(const float *x, const float *y, const float *z, int n, int p,
                                     int q, int nz, int px, int py, double tol, char *err, int nerr)
{
   THD_cca_partial *fit = NULL;
   if (!x || !y || !z || n < 3 || p < 1 || q < 1 || nz < 1 || px < 0 || py < 0 || !isfinite(tol) ||
       tol <= 0 || tol >= 1 || (size_t)n > THD_CCA_TEST_LIMIT / sizeof(double) / (size_t)n ||
       (size_t)n > THD_CCA_TEST_LIMIT / sizeof(double) / (size_t)nz ||
       (size_t)n > SIZE_MAX / sizeof(double) / (size_t)p ||
       (size_t)n > SIZE_MAX / sizeof(double) / (size_t)q) {
      cca_error(err, nerr, "invalid/excessive partial CCA dimensions or rank tolerance");
      return NULL;
   }
   fit = calloc(1, sizeof(*fit));
   if (!fit) {
      cca_error(err, nerr, "cannot allocate partial CCA fit");
      return NULL;
   }
   fit->n = n;
   fit->nz = nz;
   fit->basis = cca_residual_basis(z, n, nz, tol, &fit->nuisance_rank, err, nerr);
   if (!fit->basis)
      goto failure;
   fit->d = n - fit->nuisance_rank;
   fit->x = cca_residual_coordinates(x, n, p, fit->basis, fit->d, tol, err, nerr);
   if (!fit->x)
      goto failure;
   fit->y = cca_residual_coordinates(y, n, q, fit->basis, fit->d, tol, err, nerr);
   if (!fit->y)
      goto failure;
   fit->model = cca_fit_core(fit->x, fit->y, fit->d, p, q, px, py, tol, 1, NULL, NULL, err, nerr);
   if (!fit->model)
      goto failure;
   return fit;
failure:
   THD_cca_partial_free(fit);
   return NULL;
}

/* Return original-row residual scores, preserving the model's joint signs. */
int THD_cca_partial_scores(const THD_cca_partial *fit, double *xs, double *ys, char *err, int nerr)
{
   int block, i, a, j, k;
   const THD_cca_model *m;
   double *reduced;
   if (!fit || !fit->model || !xs || !ys)
      return cca_error(err, nerr, "invalid partial CCA score arguments");
   m = fit->model;
   reduced = cca_array(fit->d, m->k, sizeof(double));
   if (!reduced)
      return cca_error(err, nerr, "cannot allocate partial CCA score scratch");
   for (block = 0; block < 2; block++) {
      int p = block ? m->q : m->p;
      const double *input = block ? fit->y : fit->x;
      const double *weight = block ? m->yweight : m->xweight;
      double *output = block ? ys : xs;
      memset(reduced, 0, (size_t)fit->d * m->k * sizeof(double));
      memset(output, 0, (size_t)fit->n * m->k * sizeof(double));
      for (a = 0; a < fit->d; a++)
         for (j = 0; j < p; j++)
            for (k = 0; k < m->k; k++)
               reduced[(size_t)a * m->k + k] +=
                   input[(size_t)a * p + j] * weight[(size_t)j * m->k + k];
      for (i = 0; i < fit->n; i++)
         for (a = 0; a < fit->d; a++)
            for (k = 0; k < m->k; k++)
               output[(size_t)i * m->k + k] +=
                   fit->basis[(size_t)i * fit->d + a] * reduced[(size_t)a * m->k + k];
   }
   free(reduced);
   return 1;
}

/* Reuse the sequential engine, with residual dimension and no recentering. */
THD_cca_null *THD_cca_partial_test(const THD_cca_partial *fit, int np, const int *rows, int exact,
                                   char *err, int nerr)
{
   const THD_cca_model *m;
   if (!fit || !fit->model) {
      cca_error(err, nerr, "invalid partial CCA test arguments");
      return NULL;
   }
   m = fit->model;
   return cca_permutation_core(fit->x, fit->y, fit->d, m->p, m->q, m->pca_x, m->pca_y, m->rank_tol,
                               np, rows, exact, 1, err, nerr);
}

/* Cluster-specific owned state. The model is an alias only in partial fits. */
void THD_cca_cluster_free(THD_cca_cluster *fit)
{
   if (!fit)
      return;
   if (fit->partial)
      THD_cca_partial_free(fit->partial);
   else
      THD_cca_free(fit->model);
   free(fit->design);
   free(fit->dropped);
   free(fit->retained);
   free(fit->x);
   free(fit->y);
   free(fit);
}

/* Principal SPD inverse square root for the small cluster-selection Gram
   matrix. Use the existing EISPACK symmetric solver with explicit status and
   positivity checks; repeated unit eigenvalues need no SVD or random retry.
   Input/output is symmetric row-major, so it also serves as column-major input. */
static double *cca_cluster_inverse_sqrt(const double *gram, int n, double tol,
                                        char *err, int nerr)
{
   double *vectors = cca_array(n, n, sizeof(double));
   double *values = cca_array(n, 1, sizeof(double));
   double *work1 = cca_array(n, 1, sizeof(double));
   double *work2 = cca_array(n, 1, sizeof(double));
   double *out = cca_array(n, n, sizeof(double));
   integer size = n, matz = 1, status = 0;
   int i, j, k, ok = 0;
   if (!vectors || !values || !work1 || !work2 || !out) {
      cca_error(err, nerr, "cannot allocate cluster Theil square root");
      goto cleanup;
   }
   memcpy(vectors, gram, (size_t)n * n * sizeof(double));
   rs_(&size, &size, vectors, values, &matz, vectors, work1, work2, &status);
   if (status || !isfinite(values[n-1]) || values[n-1] <= 0) {
      cca_error(err, nerr, "cluster Theil eigensolver failed (%d)", (int)status);
      goto cleanup;
   }
   for (k = 0; k < n; k++) {
      if (!isfinite(values[k]) || values[k] <= tol * values[n-1]) {
         cca_error(err, nerr, "cluster selection Gram matrix is deficient/ill-conditioned");
         goto cleanup;
      }
      for (i = 0; i < n; i++)
         for (j = 0; j < n; j++)
            out[(size_t)i*n+j] += vectors[(size_t)k*n+i] * vectors[(size_t)k*n+j] /
                                  sqrt(values[k]);
   }
   ok = 1;
cleanup:
   free(vectors);
   free(values);
   free(work1);
   free(work2);
   if (!ok) {
      free(out);
      out = NULL;
   }
   return out;
}

/* Construct Q=(R_c E_c (E_c' R_c E_c)^-1/2) kron I_m. Selection depends only
   on the normalized cluster design; losing rank never changes the estimand. */
static double *cca_cluster_basis(THD_cca_cluster *fit, const double *c, const int *dropped,
                                 double tol, char *err, int nerr)
{
   int g = fit->clusters, m = fit->members, r = fit->nc, h = g-r;
   int i, j, k, a, count = 0, ok = 0;
   int *selected = NULL;
   THD_svd *design = NULL, *subset = NULL;
   double *candidate = NULL, *re = NULL, *gram = NULL, *root = NULL, *basis = NULL;
   fit->design = cca_array(g, r, sizeof(double));
   fit->dropped = cca_array(r, 1, sizeof(int));
   fit->retained = cca_array(h, 1, sizeof(int));
   selected = cca_array(g, 1, sizeof(int));
   candidate = cca_array(r, r, sizeof(double));
   re = cca_array(g, h, sizeof(double));
   gram = cca_array(h, h, sizeof(double));
   basis = cca_array((size_t)g*m, (size_t)h*m, sizeof(double));
   if (!fit->design || !fit->dropped || !fit->retained || !selected || !candidate ||
       !re || !gram || !basis)
      goto allocation_failure;
   for (j = 0; j < r; j++) {
      double mean = 0, norm = 0;
      for (i = 0; i < g; i++) {
         double value = c[(size_t)i*r+j];
         if (!isfinite(value) || (!j && value != 1)) {
            cca_error(err, nerr, "cluster C must be finite with an initial intercept of ones");
            goto cleanup;
         }
         mean += value / g;
      }
      for (i = 0; i < g; i++) {
         double value = j ? c[(size_t)i*r+j] - mean : 1;
         fit->design[(size_t)i*r+j] = value;
         norm = hypot(norm, value);
      }
      if (!isfinite(norm) || norm == 0) {
         cca_error(err, nerr, "constant/overflowed cluster nuisance column");
         goto cleanup;
      }
      if (j)
         for (i = 0; i < g; i++)
            fit->design[(size_t)i*r+j] /= norm;
   }
   design = THD_svd_prepare(fit->design, g, r, tol, THD_SVD_CANONICAL, err, nerr);
   if (!design)
      goto cleanup;
   if (design->rank != r) {
      cca_error(err, nerr, "redundant cluster nuisance columns");
      goto cleanup;
   }
   for (i = 0; i < (dropped ? r : g) && count < r; i++) {
      int row = dropped ? dropped[i] : i;
      if (row < 0 || row >= g || selected[row]) {
         cca_error(err, nerr, "invalid/duplicate dropped cluster");
         goto cleanup;
      }
      memcpy(candidate + (size_t)count*r, fit->design + (size_t)row*r, r*sizeof(double));
      subset = THD_svd_prepare(candidate, count+1, r, tol, THD_SVD_CANONICAL, err, nerr);
      if (!subset)
         goto cleanup;
      k = subset->rank;
      THD_svd_free(subset);
      subset = NULL;
      if (k == count+1) {
         fit->dropped[count++] = row;
         selected[row] = 1;
      } else if (dropped) {
         cca_error(err, nerr, "dropped cluster design is not full rank");
         goto cleanup;
      }
   }
   if (count != r) {
      cca_error(err, nerr, "cannot select full-rank dropped clusters");
      goto cleanup;
   }
   count = 0;
   for (i = 0; i < g; i++)
      if (!selected[i])
         fit->retained[count++] = i;
   for (i = 0; i < g; i++)
      for (j = 0; j < h; j++) {
         double value = i == fit->retained[j] ? 1 : 0;
         for (k = 0; k < r; k++)
            value -= design->u[(size_t)i*r+k] * design->u[(size_t)fit->retained[j]*r+k];
         re[(size_t)i*h+j] = value;
      }
   for (i = 0; i < h; i++)
      for (j = 0; j < h; j++)
         gram[(size_t)i*h+j] = re[(size_t)fit->retained[i]*h+j];
   root = cca_cluster_inverse_sqrt(gram, h, tol, err, nerr);
   if (!root)
      goto cleanup;
   for (i = 0; i < g; i++)
      for (j = 0; j < h; j++) {
         double value = 0;
         for (k = 0; k < h; k++)
            value += re[(size_t)i*h+k] * root[(size_t)k*h+j];
         if (!isfinite(value)) {
            cca_error(err, nerr, "nonfinite cluster Theil basis");
            goto cleanup;
         }
         for (a = 0; a < m; a++)
            basis[((size_t)i*m+a)*(h*m)+j*m+a] = value;
      }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err, nerr, "cannot allocate cluster Theil basis");
cleanup:
   THD_svd_free(design);
   THD_svd_free(subset);
   free(selected);
   free(candidate);
   free(re);
   free(gram);
   free(root);
   if (!ok) {
      free(basis);
      basis = NULL;
   }
   return basis;
}

/* Own either ordinary float data or Theil residual coordinates. The existing
   fit engine controls PCA, feature ownership, signs and degeneracy unchanged. */
THD_cca_cluster *THD_cca_cluster_fit(const float *x, const float *y, const double *c,
   int g, int m, int p, int q, int nc, const int *dropped, int ndropped,
   int px, int py, double tol, char *err, int nerr)
{
   THD_cca_cluster *fit = NULL;
   int n;
   if (!x || !y || g < 2 || m < 1 || g > INT_MAX/m || p < 1 || q < 1 || nc < 0 ||
       nc > g-2 || px < 0 || py < 0 || !isfinite(tol) || tol <= 0 || tol >= 1 ||
       (!nc && (c || dropped || ndropped)) || (nc && !c) ||
       (dropped ? ndropped != nc : ndropped != 0)) {
      cca_error(err, nerr, "invalid cluster CCA dimensions/design/selection");
      return NULL;
   }
   n = g*m;
   if ((size_t)n > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)n ||
       (size_t)n > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)p ||
       (size_t)n > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)q) {
      cca_error(err, nerr, "cluster CCA arrays exceed 256 MiB budget");
      return NULL;
   }
   fit = calloc(1, sizeof(*fit));
   if (!fit) {
      cca_error(err, nerr, "cannot allocate cluster CCA fit");
      return NULL;
   }
   fit->clusters = g;
   fit->members = m;
   fit->nc = nc;
   fit->effective_clusters = g-nc;
   if (!nc) {
      fit->x = cca_array(n, p, sizeof(float));
      fit->y = cca_array(n, q, sizeof(float));
      if (!fit->x || !fit->y) {
         cca_error(err, nerr, "cannot allocate ordinary cluster inputs");
         goto failure;
      }
      memcpy(fit->x, x, (size_t)n*p*sizeof(float));
      memcpy(fit->y, y, (size_t)n*q*sizeof(float));
      fit->model = THD_cca_fit(x, y, n, p, q, px, py, tol, err, nerr);
   } else {
      THD_cca_partial *part = calloc(1, sizeof(*part));
      if (!part) {
         cca_error(err, nerr, "cannot allocate cluster residual fit");
         goto failure;
      }
      fit->partial = part;
      part->n = n;
      part->nz = nc*m-1;
      part->nuisance_rank = nc*m;
      part->d = (g-nc)*m;
      part->basis = cca_cluster_basis(fit, c, dropped, tol, err, nerr);
      if (!part->basis)
         goto failure;
      part->x = cca_residual_coordinates(x, n, p, part->basis, part->d, tol, err, nerr);
      if (!part->x)
         goto failure;
      part->y = cca_residual_coordinates(y, n, q, part->basis, part->d, tol, err, nerr);
      if (!part->y)
         goto failure;
      part->model = cca_fit_core(part->x, part->y, part->d, p, q, px, py, tol, 1,
                                 NULL, NULL, err, nerr);
      fit->model = part->model;
   }
   if (!fit->model)
      goto failure;
   return fit;
failure:
   THD_cca_cluster_free(fit);
   return NULL;
}

/* Both branches report training scores in the original cluster/role order. */
int THD_cca_cluster_scores(const THD_cca_cluster *fit, double *xs, double *ys,
                           char *err, int nerr)
{
   if (!fit || !fit->model || !xs || !ys)
      return cca_error(err, nerr, "invalid cluster CCA score arguments");
   if (fit->partial)
      return THD_cca_partial_scores(fit->partial, xs, ys, err, nerr);
   return THD_cca_project(fit->model, fit->x, fit->y, fit->clusters*fit->members,
                          xs, ys, err, nerr);
}

/* Validate the complete restricted group before any fit. A Lehmer rank gives
   each exact cluster permutation a unique bounded slot, independent of order.
   Monte Carlo maps may repeat; neither mode permits role swaps or split blocks. */
static int cca_cluster_maps(int h, int m, int np, const int *rows, int exact,
                             char *err, int nerr)
{
   int n = h*m, i, j, ip, size = 1, ok = 0;
   int *seen = NULL;
   unsigned char *arrangements = NULL;
   if (!rows || np < 1 || (exact != 0 && exact != 1) || (!exact && np < 2) ||
       (size_t)np > THD_CCA_TEST_LIMIT/sizeof(int)/(size_t)n)
      return cca_error(err, nerr, "invalid/excessive cluster mapping set");
   if (exact) {
      for (i = 2; i <= h; i++) {
         if (size > 200000/i)
            return cca_error(err, nerr, "exact cluster group exceeds 200000 arrangements");
         size *= i;
      }
      if (np != size)
         return cca_error(err, nerr, "incomplete exact cluster permutation group");
      arrangements = cca_array(size, 1, sizeof(unsigned char));
      if (!arrangements)
         goto allocation_failure;
   }
   seen = cca_array(h, 1, sizeof(int));
   if (!seen)
      goto allocation_failure;
   for (ip = 0; ip < np; ip++) {
      int rank = 0;
      memset(seen, 0, h*sizeof(int));
      for (i = 0; i < h; i++) {
         int first = rows[(size_t)ip*n+i*m], source = first/m, smaller = 0;
         if (first < 0 || first >= n || first % m || seen[source] || (!ip && source != i)) {
            cca_error(err, nerr, "invalid/nonidentity whole-cluster map");
            goto cleanup;
         }
         for (j = 1; j < m; j++)
            if (rows[(size_t)ip*n+i*m+j] != first+j) {
               cca_error(err, nerr, "cluster map changes member roles or splits a cluster");
               goto cleanup;
            }
         if (exact) {
            for (j = 0; j < source; j++)
               if (!seen[j])
                  smaller++;
            rank = rank*(h-i)+smaller;
         }
         seen[source] = 1;
      }
      if (exact) {
         if (arrangements[rank]) {
            cca_error(err, nerr, "duplicate exact cluster arrangement");
            goto cleanup;
         }
         arrangements[rank] = 1;
      }
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_error(err, nerr, "cannot allocate cluster mapping validation");
cleanup:
   free(seen);
   free(arrangements);
   return ok;
}

/* Restricted row maps feed the same numerical tail engine; ordinary and
   residual-coordinate arithmetic remain identical to their existing APIs. */
THD_cca_null *THD_cca_cluster_test(const THD_cca_cluster *fit, int np, const int *rows,
                                  int exact, char *err, int nerr)
{
   const THD_cca_model *m;
   if (!fit || !fit->model) {
      cca_error(err, nerr, "invalid cluster CCA test arguments");
      return NULL;
   }
   if (!cca_cluster_maps(fit->effective_clusters, fit->members, np, rows, exact, err, nerr))
      return NULL;
   m = fit->model;
   if (fit->partial)
      return THD_cca_partial_test(fit->partial, np, rows, exact, err, nerr);
   return THD_cca_permutation_test(fit->x, fit->y, fit->clusters*fit->members,
                                   m->p, m->q, m->pca_x, m->pca_y, m->rank_tol,
                                   np, rows, exact, err, nerr);
}
