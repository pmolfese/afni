/* Thin-SVD contracts, including deterministic allocation failure injection.
   Include the implementation to instrument only its allocations; the EISPACK
   backend is linked normally. With --dump, read n p tolerance order and n*p
   doubles from stdin and emit factors for the independent Python oracle. */
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int allocation_call, fail_call, live_allocations;
static void *test_calloc(size_t n, size_t size)
{
   void *p;
   if (++allocation_call == fail_call) return NULL;
   p = calloc(n, size);
   if (p) live_allocations++;
   return p;
}
static void test_free(void *p)
{
   if (p) live_allocations--;
   free(p);
}
#define calloc test_calloc
#define free test_free
#include "../../thd_linalg.c"
#undef calloc
#undef free

#define CHECK(c, msg) do { if (!(c)) { \
   fprintf(stderr, "FAIL line %d: %s\n", __LINE__, msg); return 1; \
} } while (0)

/* Check the public factors through reconstruction and orthogonality, not
   against a particular choice of vectors in a repeated singular subspace. */
static int factor_contract(const double *x, int n, int p, int rank)
{
   char err[256];
   THD_svd *s = THD_svd_prepare(x, n, p, 1e-10, THD_SVD_CANONICAL,
                                err, sizeof(err));
   int i, j, k, l, pivot;
   double scale = 0, residual = 0, norm = 0, z;
   CHECK(s, err);
   CHECK(s->n == n && s->p == p && s->rank == rank, "dimensions/rank");
   for (i = 0; i < n * p; i++) scale = fmax(scale, fabs(x[i]));
   if (!scale) scale = 1;
   for (i = 0; i < n; i++)
      for (j = 0; j < p; j++) {
         z = 0;
         for (k = 0; k < s->r; k++)
            z += s->u[i*s->r+k] * (s->s[k]/scale) * s->v[j*s->r+k];
         residual = hypot(residual, z - x[i*p+j]/scale);
         norm = hypot(norm, x[i*p+j]/scale);
      }
   CHECK(residual <= 1e-10 * fmax(norm, 1), "scaled reconstruction");
   for (k = 0; k < s->r; k++) {
      CHECK(isfinite(s->s[k]) && s->s[k] >= 0, "finite singular value");
      CHECK(!k || s->s[k-1] >= s->s[k], "descending singular values");
      pivot = 0;
      for (i = 1; i < p; i++)
         if (fabs(s->v[i*s->r+k]) > fabs(s->v[pivot*s->r+k])) pivot = i;
      CHECK(s->v[pivot*s->r+k] >= 0, "canonical paired sign");
      for (l = 0; l < s->r; l++) {
         z = 0;
         for (i = 0; i < n; i++) z += s->u[i*s->r+k]*s->u[i*s->r+l];
         CHECK(fabs(z - (k == l)) <= 1e-10, "U orthogonality");
         z = 0;
         for (i = 0; i < p; i++) z += s->v[i*s->r+k]*s->v[i*s->r+l];
         CHECK(fabs(z - (k == l)) <= 1e-10, "V orthogonality");
      }
   }
   THD_svd_free(s);
   CHECK(!live_allocations, "fit releases all buffers");
   return 0;
}

static int edge_contract(void)
{
   char err[256];
   double x[] = {1,2,3,4,5,6}, bad[] = {NAN}, huge[] = {DBL_MAX,DBL_MAX};
   double zero[6] = {0}, diag[] = {1,0,0,1e-10};
   THD_svd *s;
   int i;
   CHECK(!THD_svd_prepare(NULL,2,3,1e-10,1,err,sizeof(err)), "NULL input");
   CHECK(!THD_svd_prepare(x,0,3,1e-10,1,err,sizeof(err)), "zero dimension");
   CHECK(!THD_svd_prepare(x,-1,3,1e-10,1,err,sizeof(err)), "negative dimension");
   CHECK(!THD_svd_prepare(x,INT_MAX,INT_MAX,1e-10,1,err,sizeof(err)), "overflow size");
   CHECK(!THD_svd_prepare(x,2,3,0,1,err,sizeof(err)), "zero tolerance");
   CHECK(!THD_svd_prepare(x,2,3,1,1,err,sizeof(err)), "unit tolerance");
   CHECK(!THD_svd_prepare(x,2,3,NAN,1,err,sizeof(err)), "nonfinite tolerance");
   CHECK(!THD_svd_prepare(x,2,3,1e-10,9,err,sizeof(err)), "invalid order");
   CHECK(!THD_svd_prepare(bad,1,1,1e-10,1,err,sizeof(err)), "NaN input");
   bad[0] = INFINITY;
   CHECK(!THD_svd_prepare(bad,1,1,1e-10,1,err,sizeof(err)), "infinite input");
   CHECK(!THD_svd_prepare(huge,1,2,1e-10,1,err,sizeof(err)), "singular overflow");
   CHECK(!live_allocations, "failed fits release buffers");
   for (i = 1; i <= 7; i++) {
      fail_call = i; allocation_call = 0;
      s = THD_svd_prepare(x,2,3,1e-10,1,err,sizeof(err));
      CHECK(!s && !live_allocations, "injected allocation failure cleanup");
   }
   fail_call = 0;
   s = THD_svd_prepare(diag,2,2,1e-10,1,err,sizeof(err));
   CHECK(s && s->rank == 1, "rank uses strict relative cutoff");
   THD_svd_free(s);
   s = THD_svd_prepare(zero,2,3,1e-10,THD_SVD_NATIVE,err,sizeof(err));
   CHECK(s && !s->rank, "native zero rank");
   for (i = 0; i < 4; i++) CHECK(s->u[i] == 0, "legacy zero U preserved");
   for (i = 0; i < 6; i++) CHECK(s->v[i] == 0, "legacy zero V preserved");
   THD_svd_free(s);
   err[0] = 'x';
   CHECK(!THD_svd_prepare(NULL,1,1,.1,1,err,1) && !err[0], "terminated short error");
   CHECK(!THD_svd_prepare(NULL,1,1,.1,1,NULL,0), "optional error buffer");
   THD_svd_free(NULL);
   CHECK(!live_allocations, "all allocations released");
   return 0;
}

static int dump_factors(void)
{
   int n, p, order, i;
   size_t count, j;
   double tol, *x;
   char err[256];
   THD_svd *s;
   CHECK(scanf("%d%d%lf%d", &n, &p, &tol, &order) == 4 && n > 0 && p > 0,
         "expected n p tolerance order");
   CHECK((size_t)n <= SIZE_MAX / sizeof(double) / (size_t)p, "input size");
   count = (size_t)n*p;
   x = malloc(count*sizeof(double));
   CHECK(x, "input allocation");
   for (j = 0; j < count; j++) {
      if (scanf("%lf", x+j) != 1) { free(x); return 1; }
   }
   s = THD_svd_prepare(x,n,p,tol,order,err,sizeof(err));
   free(x);
   CHECK(s, err);
   printf("%d %d %d %d %.17g\n", n,p,s->r,s->rank,s->cutoff);
   for (i = 0; i < s->r; i++) printf("%.17g\n", s->s[i]);
   for (j = 0; j < (size_t)n*s->r; j++) printf("%.17g\n", s->u[j]);
   for (j = 0; j < (size_t)p*s->r; j++) printf("%.17g\n", s->v[j]);
   THD_svd_free(s);
   return 0;
}

int main(int argc, char **argv)
{
   double tall[] = {1,2,3,4,5,7}, wide[] = {1,3,5,2,4,7};
   double singular[] = {1,2,2,4,3,6}, tied[] = {2,0,0,2};
   double zero[6] = {0}, scalar[] = {-3}, scaled[6], saved[6];
   int i, failed = 0;
   if (argc == 2 && !strcmp(argv[1], "--dump")) return dump_factors();
   CHECK(argc == 1, "unknown argument");
   memcpy(saved,tall,sizeof(tall));
   failed += factor_contract(tall,3,2,2);
   CHECK(!memcmp(saved,tall,sizeof(tall)), "input is immutable");
   failed += factor_contract(wide,2,3,2);
   failed += factor_contract(singular,3,2,1);
   failed += factor_contract(tied,2,2,2);
   failed += factor_contract(zero,2,3,0);
   failed += factor_contract(scalar,1,1,1);
   for (i = 0; i < 6; i++) scaled[i] = tall[i]*1e-200;
   failed += factor_contract(scaled,3,2,2);
   for (i = 0; i < 6; i++) scaled[i] = tall[i]*1e200;
   failed += factor_contract(scaled,3,2,2);
   failed += edge_contract();
   if (failed) return 1;
   puts("PASS thin SVD reconstruction, rank, signs, scales, ownership and failures");
   return 0;
}
