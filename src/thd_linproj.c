/* Nuisance projection extracted from MakeItSo thd_picard.c. */
#include "thd_linproj.h"
#include "thd_linalg.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Remove or recover the part of a response explained by nuisance columns.

   For Z = U S V^T, retained columns of U form an orthonormal basis for Z's
   span. Projection removes U U^T Y; coefficient recovery uses V S^+ U^T Y.
   A singular-value cutoff ignores directions too small to estimate reliably.
   This avoids directly forming or inverting Z^T Z and supports redundant Z.

   The plan owns the decomposition; each worker owns its temporary U^T Y.
   n = rows, k = nuisance columns, q = response columns. Arrays are row-major.
   No file reading, intercept insertion, centering or sample repair occurs. */

struct THD_linproj {
   int n, k;
   THD_svd *svd;
};
struct THD_linproj_workspace {
   const THD_linproj *plan;
   int maxq;
   double *rot, *norm;
};
/* Use caller-owned error storage; return false to propagate the failure. */
static int linproj_error(char *err, int nerr, const char *msg)
{
   if (err && nerr > 0)
      snprintf(err, (size_t)nerr, "%s", msg);
   return 0;
}
/* Safe for NULL/partial construction; workers must be destroyed first. */
void THD_linproj_free(THD_linproj *p)
{
   if (p) {
      THD_svd_free(p->svd);
      free(p);
   }
}
/* Own an SVD of exactly the supplied nuisance design. With k=0 there is
   nothing to remove, so projection is identity and nuisance recovery is empty.
   Redundant nuisance columns are retained in the output coefficient mapping. */
THD_linproj *THD_linproj_prepare(const double *z, int n, int k, double tol, char *err, int nerr)
{
   THD_linproj *p;
   if (n < 1 || k < 0 || !isfinite(tol) || tol <= 0 || tol >= 1 || (k && !z)) {
      linproj_error(err, nerr, "invalid nuisance design");
      return NULL;
   }
   p = calloc(1, sizeof(*p));
   if (!p) {
      linproj_error(err, nerr, "cannot allocate nuisance projection");
      return NULL;
   }
   p->n = n;
   p->k = k;
   if (k) {
      p->svd = THD_svd_prepare(z, n, k, tol, THD_SVD_NATIVE, err, nerr);
      if (!p->svd) {
         THD_linproj_free(p);
         return NULL;
      }
   }
   return p;
}
/* Count estimable nuisance directions, which may be fewer than columns. */
int THD_linproj_rank(const THD_linproj *p) { return !p ? -1 : p->svd ? p->svd->rank : 0; }
/* Release private scratch without freeing the borrowed decomposition. */
void THD_linproj_workspace_free(THD_linproj_workspace *w)
{
   if (w) {
      free(w->rot);
      free(w->norm);
      free(w);
   }
}
/* Allocate enough scratch for q responses. r is the number of singular
   directions stored; a no-nuisance plan needs only placeholder storage. */
THD_linproj_workspace *THD_linproj_workspace_alloc(const THD_linproj *p, int q, char *err, int nerr)
{
   THD_linproj_workspace *w;
   size_t r = p && p->svd ? (size_t)p->svd->r : 1;
   /* Validate the caller's response and coefficient extents as well as scratch;
      even an identity plan must not permit overflow in the projection copy. */
   size_t width = p ? (size_t)(p->n > p->k ? p->n : p->k) : 1;
   if (!p || q < 1 || (size_t)q > SIZE_MAX / sizeof(double) / r ||
       (size_t)q > SIZE_MAX / sizeof(double) / width) {
      linproj_error(err, nerr, "invalid projection workspace capacity");
      return NULL;
   }
   w = calloc(1, sizeof(*w));
   if (!w) {
      linproj_error(err, nerr, "cannot allocate projection workspace");
      return NULL;
   }
   w->plan = p;
   w->maxq = q;
   w->rot = calloc(r * q, sizeof(double));
   w->norm = calloc((size_t)q, sizeof(double));
   if (!w->rot || !w->norm) {
      THD_linproj_workspace_free(w);
      linproj_error(err, nerr, "cannot allocate projection buffers");
      return NULL;
   }
   return w;
}
/* Compute U^T Y: dot each retained basis direction with each response.
   Discarded directions get zero coordinates. Validate even when Z is absent
   so missing nuisance columns do not bypass the finite-data contract. */
static int linproj_rotate(THD_linproj_workspace *w, const double *y, int q, char *err, int nerr)
{
   const THD_svd *s;
   int i, k, o;
   if (!w || !y || q < 1 || q > w->maxq)
      return linproj_error(err, nerr, "invalid projection inputs");
   for (i = 0; i < w->plan->n; i++)
      for (o = 0; o < q; o++)
         if (!isfinite(y[(size_t)i * q + o]))
            return linproj_error(err, nerr, "nonfinite nuisance response");
   s = w->plan->svd;
   if (!s)
      return 1;
   for (k = 0; k < s->r; k++)
      for (o = 0; o < q; o++) {
         double v = 0;
         if (s->s[k] > s->cutoff)
            for (i = 0; i < s->n; i++)
               v += s->u[(size_t)i * s->r + k] * y[(size_t)i * q + o];
         if (!isfinite(v))
            return linproj_error(err, nerr, "nuisance projection exceeds double range");
         w->rot[(size_t)k * q + o] = v;
      }
   return 1;
}
/* Write the component orthogonal to Z into out; in-place out==y is allowed.
   The first subtraction removes the nuisance component. The second pass
   removes numerical residue caused by floating-point rounding in the first. */
int THD_linproj_project(THD_linproj_workspace *w, const double *y, int q, double *out, char *err,
                        int nerr)
{
   const THD_svd *s;
   int i, k, o, pass;
   if (!out || !linproj_rotate(w, y, q, err, nerr))
      return linproj_error(err, nerr, "invalid/nonfinite nuisance projection inputs");
   for (o = 0; o < q; o++) {
      double norm = 0;
      for (i = 0; i < w->plan->n; i++)
         norm = hypot(norm, y[(size_t)i * q + o]);
      w->norm[o] = norm;
      if (!isfinite(norm))
         return linproj_error(err, nerr, "projection response norm exceeds double range");
   }
   if (out != y)
      memcpy(out, y, sizeof(double) * (size_t)w->plan->n * q);
   s = w->plan->svd;
   if (!s)
      return 1;
   for (pass = 0; pass < 2; pass++) {
      if (pass && !linproj_rotate(w, out, q, err, nerr))
         return 0;
      for (i = 0; i < s->n; i++)
         for (o = 0; o < q; o++) {
            double v = 0;
            for (k = 0; k < s->r; k++)
               v += s->u[(size_t)i * s->r + k] * w->rot[(size_t)k * q + o];
            out[(size_t)i * q + o] -= v;
            if (!isfinite(out[(size_t)i * q + o]))
               return linproj_error(err, nerr, "projection result exceeds double range");
         }
   }
   /* A response entirely in Z's span should project to zero. Roundoff can
      leave a tiny vector that a later solver could amplify. Only zero values
      below a dimension-scaled machine-precision bound, not a model threshold.
    */
   for (o = 0; o < q; o++) {
      double norm = 0;
      for (i = 0; i < s->n; i++)
         norm = hypot(norm, out[(size_t)i * q + o]);
      if (norm <= 64 * DBL_EPSILON * (s->n > s->p ? s->n : s->p) * w->norm[o])
         for (i = 0; i < s->n; i++)
            out[(size_t)i * q + o] = 0;
   }
   return 1;
}
/* Recover minimum-norm coefficients G = V S^+ U^T Y. Divide only by
   retained singular values; zeroing the others avoids unstable division.
   gamma is a separate k-by-q output array, not the n-by-q response buffer. */
int THD_linproj_solve(THD_linproj_workspace *w, const double *y, int q, double *gamma, char *err,
                      int nerr)
{
   const THD_svd *s;
   int j, k, o;
   if (!linproj_rotate(w, y, q, err, nerr))
      return 0;
   s = w->plan->svd;
   if (!s)
      return 1;
   if (!gamma || gamma == y)
      return linproj_error(err, nerr, "nuisance recovery requires separate coefficient output");
   for (j = 0; j < s->p; j++)
      for (o = 0; o < q; o++) {
         double v = 0;
         for (k = 0; k < s->r; k++)
            if (s->s[k] > s->cutoff)
               v += s->v[(size_t)j * s->r + k] * (w->rot[(size_t)k * q + o] / s->s[k]);
         if (!isfinite(v))
            return linproj_error(err, nerr, "nuisance coefficients exceed double range");
         gamma[(size_t)j * q + o] = v;
      }
   return 1;
}
