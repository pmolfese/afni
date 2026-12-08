#include "thd_linproj.h"
#include <math.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Instrument local ownership; the shared SVD has its own allocation tests. */
static int alloc_call, fail_call, live;
static void *checked_calloc(size_t n, size_t size)
{
   void *p;
   if (++alloc_call == fail_call)
      return NULL;
   p = calloc(n, size);
   if (p)
      live++;
   return p;
}
static void checked_free(void *p)
{
   if (p)
      live--;
   free(p);
}
#define calloc checked_calloc
#define free checked_free
#include "../../thd_linproj.c"
#undef calloc
#undef free
#define CHECK(c, m)                                                                                     \
   do {                                                                                                 \
      if (!(c)) {                                                                                       \
         fprintf(stderr, "line %d: %s\n", __LINE__, m);                                                 \
         return 1;                                                                                      \
      }                                                                                                 \
   } while (0)
static int exercise(THD_linproj_workspace *w)
{
   double y[] = {1, 4, 3, 4, 5, 4}, out[6], gamma[4];
   char err[256];
   int i;
   CHECK(THD_linproj_project(w, y, 2, out, err, sizeof(err)), err);
   CHECK(fabs(out[0] + 2) < 1e-12 && fabs(out[2]) < 1e-12 && fabs(out[4] - 2) < 1e-12,
         "intercept span projection");
   for (i = 0; i < 3; i++)
      CHECK(out[2 * i + 1] == 0, "constant response projected to numerical zero");
   CHECK(THD_linproj_solve(w, y, 2, gamma, err, sizeof(err)), err);
   CHECK(fabs(gamma[0] - .6) < 1e-12 && fabs(gamma[2] - 1.2) < 1e-12,
         "redundant Z minimum-norm recovery");
   CHECK(THD_linproj_project(w, out, 2, out, err, sizeof(err)), err);
   CHECK(fabs(out[0] + 2) < 1e-12 && fabs(out[4] - 2) < 1e-12, "idempotent in-place projection");
   y[0] = NAN;
   CHECK(!THD_linproj_project(w, y, 2, out, err, sizeof(err)), "nonfinite response rejected");
   CHECK(!THD_linproj_project(w, out, 3, out, err, sizeof(err)), "capacity enforced");
   return 0;
}
/* Analytic wide-design minimum norm, supplied span without an intercept,
   active response stride, independent workspaces and relative rank cutoff. */
static int extended(void)
{
   double z[] = {1, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 0};
   double y[] = {2, 4, 3}, out[3], gamma[4], tiny[] = {1, 0, 0, 1e-12, 0, 0};
   char err[256];
   int i;
   THD_linproj *p = THD_linproj_prepare(z, 3, 4, 1e-10, err, sizeof(err));
   THD_linproj_workspace *a, *b;
   CHECK(p && THD_linproj_rank(p) == 2, err);
   a = THD_linproj_workspace_alloc(p, 4, err, sizeof(err));
   b = THD_linproj_workspace_alloc(p, 1, err, sizeof(err));
   CHECK(a && b, err);
   CHECK(THD_linproj_project(a, y, 1, out, err, sizeof(err)), err);
   CHECK(fabs(out[0]) < 1e-12 && fabs(out[1]) < 1e-12 && out[2] == 3,
         "wide span, no implicit intercept");
   CHECK(THD_linproj_solve(b, y, 1, gamma, err, sizeof(err)), err);
   CHECK(fabs(gamma[0] - 1) < 1e-12 && fabs(gamma[1] - 2) < 1e-12 && fabs(gamma[2] - 1) < 1e-12 &&
             fabs(gamma[3] - 2) < 1e-12,
         "wide minimum norm");
   CHECK(!THD_linproj_solve(a, y, 1, y, err, sizeof(err)), "solve rejects exact alias");
   CHECK(THD_linproj_project(b, y, 1, y, err, sizeof(err)), err);
   CHECK(!memcmp(out, y, sizeof(y)), "workspaces and in-place agree");
   THD_linproj_workspace_free(a);
   THD_linproj_workspace_free(b);
   THD_linproj_free(p);
   p = THD_linproj_prepare(tiny, 3, 2, 1e-10, err, sizeof(err));
   CHECK(p && THD_linproj_rank(p) == 1, "relative cutoff");
   THD_linproj_free(p);
   p = THD_linproj_prepare(tiny, 3, 2, 1e-14, err, sizeof(err));
   CHECK(p && THD_linproj_rank(p) == 2, "retained tiny direction");
   THD_linproj_free(p);
   tiny[0] = NAN;
   CHECK(!THD_linproj_prepare(tiny, 3, 2, 1e-10, err, sizeof(err)), "nonfinite design");
   CHECK(!THD_linproj_prepare(NULL, 0, 0, 1e-10, err, sizeof(err)), "empty rows");
   CHECK(THD_linproj_rank(NULL) == -1, "null rank");
   /* Plan allocation and all three workspace allocations fail cleanly. */
   for (i = 1; i <= 4; i++) {
      alloc_call = 0;
      fail_call = i;
      p = THD_linproj_prepare(z, 3, 4, 1e-10, err, sizeof(err));
      a = p ? THD_linproj_workspace_alloc(p, 2, err, sizeof(err)) : NULL;
      CHECK(!a, "injected local allocation failure accepted");
      THD_linproj_workspace_free(a);
      THD_linproj_free(p);
      CHECK(live == 0, "allocation failure leaked");
   }
   fail_call = 0;
   p = THD_linproj_prepare(NULL, INT_MAX, 0, 1e-10, err, sizeof(err));
   CHECK(p, err);
   CHECK(!THD_linproj_workspace_alloc(p, INT_MAX, err, sizeof(err)),
         "overflowing response extent rejected before allocation");
   THD_linproj_free(p);
   return 0;
}
int main(void)
{
   double z[] = {1, 2, 1, 2, 1, 2}, y[] = {1, 2, 4}, out[3];
   char err[256];
   int fail;
   THD_linproj *p = THD_linproj_prepare(z, 3, 2, 1e-10, err, sizeof(err));
   THD_linproj_workspace *w;
   CHECK(p, err);
   CHECK(THD_linproj_rank(p) == 1, "redundant nuisance rank");
   w = THD_linproj_workspace_alloc(p, 2, err, sizeof(err));
   if (!w) {
      THD_linproj_free(p);
      fprintf(stderr, "%s\n", err);
      return 1;
   }
   fail = exercise(w);
   THD_linproj_workspace_free(w);
   THD_linproj_free(p);
   p = THD_linproj_prepare(NULL, 3, 0, 1e-10, err, sizeof(err));
   CHECK(p, err);
   w = THD_linproj_workspace_alloc(p, 1, err, sizeof(err));
   if (!w) {
      THD_linproj_free(p);
      return 1;
   }
   if (!THD_linproj_project(w, y, 1, out, err, sizeof(err)) || out[0] != 1 || out[1] != 2 ||
       out[2] != 4 || !THD_linproj_solve(w, y, 1, NULL, err, sizeof(err)))
      fail = 1;
   THD_linproj_workspace_free(w);
   THD_linproj_free(p);
   CHECK(!THD_linproj_prepare(z, 3, 2, 0, err, sizeof(err)), "invalid rank tolerance rejected");
   CHECK(!extended(), "extended contracts");
   CHECK(live == 0, "local allocations released");
   if (!fail)
      puts("PASS nuisance rank, minimum-norm recovery, projection, and no implicit intercept");
   return fail;
}
