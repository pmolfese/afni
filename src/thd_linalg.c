/* Dataset-independent thin SVD, extracted from thd_regression.c.
   The EISPACK algorithm and native-order arithmetic are preserved. */
#include "thd_linalg.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
/* EISPACK/f2c macros must follow the standard headers. */
#include "eispack.h"

static int svd_error(char *err, int nerr, const char *message)
{
   if (err && nerr > 0)
      snprintf(err, (size_t)nerr, "%s", message);
   return 0;
}
static void *svd_array(size_t n, size_t p)
{
   return p && n > SIZE_MAX / sizeof(double) / p
              ? NULL
              : calloc(n * p, sizeof(double));
}

/* Stable descending ordering preserves the backend order for exact ties.
   Fix signs by the largest-magnitude entry of V (first index breaks ties).
   This does not identify individual vectors inside a degenerate subspace. */
static void svd_canonicalize(THD_svd *s)
{
   int i, j, k, pivot, r = s->r;
   double tmp;
   for (k = 1; k < r; k++)
      for (j = k; j > 0 && s->s[j] > s->s[j - 1]; j--) {
         tmp = s->s[j]; s->s[j] = s->s[j - 1]; s->s[j - 1] = tmp;
         for (i = 0; i < s->n; i++) {
            tmp = s->u[(size_t)i * r + j];
            s->u[(size_t)i * r + j] = s->u[(size_t)i * r + j - 1];
            s->u[(size_t)i * r + j - 1] = tmp;
         }
         for (i = 0; i < s->p; i++) {
            tmp = s->v[(size_t)i * r + j];
            s->v[(size_t)i * r + j] = s->v[(size_t)i * r + j - 1];
            s->v[(size_t)i * r + j - 1] = tmp;
         }
      }
   for (k = 0; k < r; k++) {
      pivot = 0;
      for (i = 1; i < s->p; i++)
         if (fabs(s->v[(size_t)i * r + k]) >
             fabs(s->v[(size_t)pivot * r + k]))
            pivot = i;
      if (s->v[(size_t)pivot * r + k] < 0) {
         for (i = 0; i < s->n; i++)
            s->u[(size_t)i * r + k] = -s->u[(size_t)i * r + k];
         for (i = 0; i < s->p; i++)
            s->v[(size_t)i * r + k] = -s->v[(size_t)i * r + k];
      }
   }
}

void THD_svd_free(THD_svd *s)
{
   if (s) {
      free(s->u);
      free(s->s);
      free(s->v);
      free(s);
   }
}
/* Adapt compact row-major X to the existing column-major EISPACK interface.
   Factor the tall orientation (transpose wide X) to avoid a large p-by-p
   factor. Scale input first, then restore singular-value units and map U/V
   back to the original orientation. The rank cutoff is relative to smax.
   No global SVD option or existing AFNI implementation is changed here. */
THD_svd *THD_svd_prepare(const double *x, int n, int p,
                         double tol, int order, char *err, int nerr)
{
   THD_svd *s;
   double *a, *v, *work, scale = 0, smax = 0, res = 0, norm = 0;
   int i, j, k, r = n < p ? n : p, tall = n > p ? n : p, ok = 1;
   integer m = tall, nc = r, ld = tall, ldv = r, ierr = 0;
   logical yes = 1;
   if ((order != THD_SVD_NATIVE && order != THD_SVD_CANONICAL) ||
       !x || n < 1 || p < 1 || !isfinite(tol) || tol <= 0 || tol >= 1 ||
       (size_t)n > SIZE_MAX / sizeof(double) / (size_t)p) {
      svd_error(err, nerr,
                "invalid SVD design dimensions or relative rank tolerance");
      return NULL;
   }
   for (i = 0; i < n; i++)
      for (j = 0; j < p; j++) {
         double z = x[(size_t)i * p + j];
         if (!isfinite(z)) {
            svd_error(err, nerr, "nonfinite design value");
            return NULL;
         }
         scale = fmax(scale, fabs(z));
      }
   s = calloc(1, sizeof(*s));
   if (!s) {
      svd_error(err, nerr, "cannot allocate SVD");
      return NULL;
   }
   s->n = n;
   s->p = p;
   s->r = r;
   s->u = svd_array(n, r);
   s->v = svd_array(p, r);
   s->s = svd_array(r, 1);
   a = svd_array(tall, r);
   v = svd_array(r, r);
   work = svd_array(r, 1);
   if (!s->u || !s->v || !s->s || !a || !v || !work)
      ok = svd_error(err, nerr, "cannot allocate SVD factors");
   if (ok && scale > 0) {
      /* Factor the tall orientation, avoiding a p*p factor for wide designs. */
      for (i = 0; i < tall; i++)
         for (j = 0; j < r; j++)
            a[(size_t)j * tall + i] =
                (n >= p ? x[(size_t)i * p + j] : x[(size_t)j * p + i]) / scale;
      svd_(&m, &nc, &ld, a, s->s, &yes, &ld, a, &yes, &ldv, v, &ierr, work);
      if (ierr)
         ok = svd_error(err, nerr, "SVD did not converge");
      if (ok) {
         for (i = 0; i < n; i++)
            for (k = 0; k < r; k++)
               s->u[(size_t)i * r + k] =
                   n >= p ? a[(size_t)k * n + i] : v[(size_t)k * r + i];
         for (j = 0; j < p; j++)
            for (k = 0; k < r; k++)
               s->v[(size_t)j * r + k] =
                   n >= p ? v[(size_t)k * r + j] : a[(size_t)k * p + j];
         /* Check reconstruction before accepting this platform's SVD result. */
         for (i = 0; i < n; i++)
            for (j = 0; j < p; j++) {
               double z = 0, target = x[(size_t)i * p + j] / scale;
               for (k = 0; k < r; k++)
                  z += s->u[(size_t)i * r + k] * s->s[k] *
                       s->v[(size_t)j * r + k];
               res = hypot(res, z - target);
               norm = hypot(norm, target);
            }
         if (!isfinite(res) || res > 1e-8 * norm)
            ok = svd_error(err, nerr, "SVD reconstruction check failed");
         for (k = 0; k < r; k++) {
            s->s[k] *= scale;
            smax = fmax(smax, s->s[k]);
            if (!isfinite(s->s[k]) || s->s[k] < 0)
               ok = svd_error(err, nerr,
                              "SVD singular value exceeds double range");
         }
      }
   }
   free(a);
   free(v);
   free(work);
   if (!ok) {
      THD_svd_free(s);
      return NULL;
   }
   s->cutoff = tol * smax;
   for (k = 0; k < r; k++)
      s->rank += s->s[k] > s->cutoff;
   if (order == THD_SVD_CANONICAL) {
      /* Zero data have no preferred basis. Choose coordinate columns so the
         public thin factors remain orthonormal; legacy callers keep zeros. */
      if (scale == 0)
         for (k = 0; k < r; k++) {
            s->u[(size_t)k * r + k] = 1;
            s->v[(size_t)k * r + k] = 1;
         }
      svd_canonicalize(s);
   }
   return s;
}
