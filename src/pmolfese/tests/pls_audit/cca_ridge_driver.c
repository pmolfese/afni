/* Non-installed M9a numeric adapter. stdin: n,p,q,nz,px,py,nt,alpha_x,alpha_y then row-major
   training X,Y,Z and new X,Y,Z. Test controls only; no 3dCCA CLI changes. */
#include "thd_cca.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static float *read_matrix(int n, int p)
{
   float *x;
   int i;
   if (!p)
      return NULL;
   x = calloc((size_t)n * p, sizeof(float));
   if (!x)
      return NULL;
   for (i = 0; i < n * p; i++)
      if (scanf("%f", x + i) != 1) {
         free(x);
         return NULL;
      }
   return x;
}
static void vector(const char *name, const double *x, size_t n)
{
   size_t i;
   printf("\"%s\":[", name);
   for (i = 0; i < n; i++) {
      if (i)
         putchar(',');
      if (isfinite(x[i]))
         printf("%.17g", x[i]);
      else
         fputs("null", stdout);
   }
   putchar(']');
}
/* Emit every numerical model/transform field so Python can check exact frozen
   state before/after projection, not just a subset of canonical correlations. */
static void state(const THD_cca_ridge *f)
{
   int block, j;
   printf("{\"n\":%d,\"p\":%d,\"q\":%d,\"k\":%d,\"nz\":%d,\"nuisance_rank\":%d,"
          "\"df\":%d,\"px\":%d,\"py\":%d,\"support_intersection\":%d,\"residual\":%d,\"rank_tol\":%.17g,"
          "\"model_n\":%d,\"model_df\":%d,",
          f->n, f->p, f->q, f->k, f->nz, f->nuisance_rank, f->df, f->px, f->py, f->support_intersection,
          1, f->rank_tol, f->n, f->df);
   printf("\"alpha_x\":%.17g,\"alpha_y\":%.17g,\"tau_x\":%.17g,\"tau_y\":%.17g,"
          "\"lambda_x\":%.17g,\"lambda_y\":%.17g,\"identifiability_scale\":%.17g,",
          f->alpha_x, f->alpha_y, f->tau_x, f->tau_y, f->lambda_x, f->lambda_y,
          f->identifiability_scale);
   vector("training_correlations", f->training_correlations, f->k);
   putchar(',');
   vector("xscore_sd", f->xscore_sd, f->k);
   putchar(',');
   vector("yscore_sd", f->yscore_sd, f->k);
   putchar(',');
   vector("zmean", f->zmean, f->nz);
   putchar(',');
   vector("zscale", f->zscale, f->nz);
   putchar(',');
   vector("design_projector", f->design_projector, (size_t)(f->nz + 1) * (f->nz + 1));
   putchar(',');
   vector("objective_roots", f->objective_roots, f->k);
   printf(",\"flags\":[");
   for (j = 0; j < f->k; j++)
      printf("%s%d", j ? "," : "", f->flags[j]);
   putchar(']');
   for (block = 0; block < 2; block++) {
      const THD_cca_transform *t = block ? &f->y : &f->x;
      printf(",\"%s\":{\"p\":%d,\"rank\":%d,\"retained\":%d,\"nsingular\":%d,", block ? "y" : "x", t->p,
             block ? f->rank_y : f->rank_x, t->retained, t->nsingular);
      vector("mean", t->mean, t->p);
      putchar(',');
      vector("beta", t->beta, (size_t)(f->nz + 1) * t->p);
      putchar(',');
      vector("singular", t->singular, t->nsingular);
      putchar(',');
      vector("pca", t->pca, (size_t)t->p * t->retained);
      putchar(',');
      vector("weight", block ? f->yweight : f->xweight, (size_t)t->p * f->k);
      putchar(',');
      vector("loading", block ? f->yloading : f->xloading, (size_t)t->p * f->k);
      putchar(',');
      vector("sd", block ? f->ysd : f->xsd, t->p);
      printf(",\"excluded\":[");
      for (j = 0; j < t->p; j++)
         printf("%s%d", j ? "," : "", t->excluded[j]);
      printf("]}");
   }
   putchar('}');
}
int main(void)
{
   int n, p, q, nz, px, py, nt, block, i, a, ok = 0;
   float *x = NULL, *y = NULL, *z = NULL, *tx = NULL, *ty = NULL, *tz = NULL;
   double *xs = NULL, *ys = NULL, *row = NULL, ax, ay;
   THD_cca_ridge *fit = NULL;
   char err[512] = "invalid adapter input";
   if (scanf("%d%d%d%d%d%d%d%lf%lf", &n, &p, &q, &nz, &px, &py, &nt, &ax, &ay) != 9 || n < 1 ||
       n > 512 || nt < 1 || nt > 512 || p < 1 || p > 512 || q < 1 || q > 512 || nz < 0 || nz > 512)
      goto cleanup;
   x = read_matrix(n, p);
   y = read_matrix(n, q);
   z = read_matrix(n, nz);
   tx = read_matrix(nt, p);
   ty = read_matrix(nt, q);
   tz = read_matrix(nt, nz);
   if (!x || !y || !tx || !ty || (nz && (!z || !tz)))
      goto cleanup;
   fit = THD_cca_ridge_fit(x, y, z, n, p, q, nz, px, py, ax, ay, THD_CCA_RANK_TOL, err, sizeof(err));
   if (!fit)
      goto cleanup;
   /* Caller buffers can be destroyed immediately after fitting. */
   memset(x, 0, (size_t)n * p * sizeof(float));
   memset(y, 0, (size_t)n * q * sizeof(float));
   if (z)
      memset(z, 0, (size_t)n * nz * sizeof(float));
   xs = calloc((size_t)nt * fit->k, sizeof(double));
   ys = calloc((size_t)nt * fit->k, sizeof(double));
   row = calloc(fit->k, sizeof(double));
   if (!xs || !ys || !row)
      goto cleanup;
   printf("{\"before\":");
   state(fit);
   for (block = 0; block < 2; block++) {
      const float *v = block ? ty : tx;
      double *score = block ? ys : xs;
      int width = block ? q : p;
      if (!THD_cca_ridge_project(fit, block, v, nt, width, tz, nz, score, err, sizeof(err)))
         goto cleanup;
      /* Reversed single-row requests after full-batch projection must be exact. */
      for (i = nt - 1; i >= 0; i--) {
         if (!THD_cca_ridge_project(fit, block, v + (size_t)i * width, 1, width,
                                    tz ? tz + (size_t)i * nz : NULL, nz, row, err, sizeof(err)))
            goto cleanup;
         for (a = 0; a < fit->k; a++)
            if (row[a] != score[(size_t)i * fit->k + a]) {
               snprintf(err, sizeof(err), "batch/row-order projection differs");
               goto cleanup;
            }
      }
   }
   printf(",\"after\":");
   state(fit);
   putchar(',');
   vector("xs", xs, (size_t)nt * fit->k);
   putchar(',');
   vector("ys", ys, (size_t)nt * fit->k);
   puts("}");
   ok = 1;
cleanup:
   if (!ok)
      fprintf(stderr, "M9a adapter: %s\n", err);
   free(x);
   free(y);
   free(z);
   free(tx);
   free(ty);
   free(tz);
   free(xs);
   free(ys);
   free(row);
   THD_cca_ridge_free(fit);
   return ok ? 0 : 2;
}
