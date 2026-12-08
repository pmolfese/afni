/* M9a orchestration allocation and selected-refit failures, without production
   fault controls. Numerical/sampleset/fold allocations retain their own tests. */
#include "thd_cca_io.h"
#include <limits.h>
static int alloc_call, fail_call, live, fit_calls, fail_fit_at, fail_refit, fail_all;
static void *nested_test_calloc(size_t n, size_t size)
{
   void *p;
   if (++alloc_call == fail_call)
      return NULL;
   p = calloc(n, size);
   if (p)
      live++;
   return p;
}
static void nested_test_free(void *p)
{
   if (p)
      live--;
   free(p);
}
/* Only the orchestration call site is replaced; real ridge arithmetic remains
   linked. Outer n=36, inner n=24 in this explicit 48-row fixture. */
static THD_cca_ridge *nested_test_fit(const float *x, const float *y, const float *z, int n, int p,
                                      int q, int nz, int px, int py, double ax, double ay, double tol,
                                      char *err, int nerr)
{
   fit_calls++;
   if (fail_all || fit_calls == fail_fit_at || (fail_refit && n == 36)) {
      snprintf(err, nerr, "injected numerical fit failure");
      return NULL;
   }
   return THD_cca_ridge_fit(x, y, z, n, p, q, nz, px, py, ax, ay, tol, err, nerr);
}
#define calloc nested_test_calloc
#define free nested_test_free
#define THD_cca_ridge_fit nested_test_fit
#include "../../../thd_cca_io.c"
#undef calloc
#undef free
#undef THD_cca_ridge_fit
#define REQUIRE(c)                                                                                      \
   do {                                                                                                 \
      if (!(c)) {                                                                                       \
         fprintf(stderr, "FAIL %d: %s (%s), live=%d\n", __LINE__, #c, err, live);                       \
         return 1;                                                                                      \
      }                                                                                                 \
   } while (0)
int main(int argc, char **argv)
{
   THD_sampleset_columns columns = {"Subj", NULL, NULL, NULL, "ID"};
   THD_sampleset *ss;
   THD_datatable *dt;
   THD_cca_eval_spec s = {0};
   THD_cca_evaluation *binding;
   THD_cca_ridge_nested_spec ns = {0};
   THD_cca_ridge_inner_spec inner[4] = {{0}};
   THD_cca_ridge_nested *r, *failed;
   const char *levels[] = {"f0", "f1", "f2", "f3"}, *il[] = {"i0", "i1", "i2"};
   const char *xn[] = {"x0", "x1", "x2", "x3"}, *yn[] = {"y0", "y1", "y2"}, *zn[] = {"z0", "z1"};
   double grid[] = {.1, .2, 1, 1};
   float *x, *y;
   char err[512] = "";
   int i, j, f, calls, checks, base_live, result_live, n;
   if (argc != 2)
      return 2;
   dt = THD_read_datatable_file(argv[1]);
   ss = THD_sampleset_from_table(dt, &columns, err, sizeof(err));
   THD_free_datatable(dt);
   REQUIRE(ss);
   n = ss->nsample;
   REQUIRE(n == 48);
   x = calloc((size_t)n * 4, sizeof(float));
   y = calloc((size_t)n * 3, sizeof(float));
   REQUIRE(x && y);
   for (i = 0; i < n; i++) {
      for (j = 0; j < 4; j++)
         x[4 * i + j] = sin((i + 1) * (j + 1) * .3) + cos(i * (j + 2) * .7);
      for (j = 0; j < 3; j++)
         y[3 * i + j] = cos((i + 1) * (j + 2) * .4) + sin(i * (j + 1) * .8);
   }
   s.samples = ss;
   s.unit_column = "Unit";
   s.fold_column = "Fold";
   s.nlevels = 4;
   s.levels = levels;
   s.x = (THD_cca_labeled_matrix){n, 4, x, (const char *const *)ss->sample_label, xn};
   s.y = (THD_cca_labeled_matrix){n, 3, y, (const char *const *)ss->sample_label, yn};
   s.nz = 2;
   s.znames = zn;
   s.modes = 2;
   s.rank_tol = 1e-10;
   binding = cca_eval_snapshot(&s, err, sizeof(err));
   REQUIRE(binding);
   for (f = 0; f < 4; f++) {
      const char **ids = calloc(36, sizeof(char *)), **assign = calloc(36, sizeof(char *));
      const char *seen[36];
      int groups = 0;
      REQUIRE(ids && assign);
      for (i = 0; i < 36; i++) {
         int global = binding->plan->train[f][i];
         ids[i] = binding->sample[global];
         for (j = 0; j < groups; j++)
            if (!strcmp(seen[j], binding->unit[global]))
               break;
         if (j == groups)
            seen[groups++] = binding->unit[global];
         assign[i] = il[j % 3];
      }
      inner[f] = (THD_cca_ridge_inner_spec){levels[f], 36, 3, ids, assign, il};
   }
   ns.outer = s;
   ns.nparent = 4;
   ns.inner = inner;
   ns.ncandidate = 2;
   ns.grid = grid;
   base_live = live;
   alloc_call = 0;
   fit_calls = 0;
   r = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
   REQUIRE(r);
   calls = alloc_call;
   REQUIRE(fit_calls == 28);
   for (f = 0; f < 4; f++)
      REQUIRE(r->parent[f].selected >= 0 && !r->parent[f].outer.status);
   THD_cca_ridge_nested_free(r);
   REQUIRE(live == base_live);
   for (i = 1; i <= calls; i++) {
      alloc_call = 0;
      fail_call = i;
      failed = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
      REQUIRE(!failed);
      REQUIRE(live == base_live);
   }
   fail_call = 0;
   r = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
   REQUIRE(r);
   result_live = live;
   alloc_call = 0;
   fit_calls = 0;
   REQUIRE(THD_cca_ridge_nested_check(r, &ns, err, sizeof(err)));
   checks = alloc_call;
   REQUIRE(fit_calls == 0 && live == result_live);
   for (i = 1; i <= checks; i++) {
      alloc_call = 0;
      fail_call = i;
      REQUIRE(!THD_cca_ridge_nested_check(r, &ns, err, sizeof(err)));
      REQUIRE(live == result_live);
   }
   fail_call = 0;
   THD_cca_ridge_nested_free(r);
   REQUIRE(live == base_live);
   /* An inner failure makes only its candidate ineligible; coverage is not
      silently reduced. A selected outer refit failure never tries another pair. */
   fit_calls = 0;
   fail_fit_at = 1;
   r = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
   REQUIRE(r);
   REQUIRE(r->parent[0].trial[0].status == THD_CCA_EVAL_FIT_FAILED);
   REQUIRE(r->parent[0].selection_count[0] == 2 && isnan(r->parent[0].selection_mean[0]));
   REQUIRE(r->parent[0].selected == 1 && fit_calls == 28);
   THD_cca_ridge_nested_free(r);
   fail_fit_at = 0;
   fit_calls = 0;
   fail_refit = 1;
   r = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
   REQUIRE(r);
   REQUIRE(fit_calls == 28);
   for (f = 0; f < 4; f++) {
      REQUIRE(r->parent[f].selected >= 0 && r->parent[f].outer.status == THD_CCA_EVAL_FIT_FAILED);
      REQUIRE(!r->parent[f].outer.fit && r->parent[f].outer.error[0]);
   }
   REQUIRE(isnan(r->mean[0]) && r->count[0] == 0);
   THD_cca_ridge_nested_free(r);
   fail_refit = 0;
   fit_calls = 0;
   fail_all = 1;
   r = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
   REQUIRE(r);
   REQUIRE(fit_calls == 24);
   for (f = 0; f < 4; f++)
      REQUIRE(r->parent[f].selected == -1 && r->parent[f].outer.status == THD_CCA_RIDGE_NO_CANDIDATE);
   THD_cca_ridge_nested_free(r);
   fail_all = 0;
   REQUIRE(live == base_live);
   ns.ncandidate = 0;
   REQUIRE(!THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err)));
   ns.ncandidate = INT_MAX;
   REQUIRE(!THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err)));
   ns.ncandidate = 2;
   REQUIRE(!THD_cca_ridge_nested_check(NULL, &ns, err, sizeof(err)));
   THD_cca_ridge_nested_free(NULL);
   for (f = 0; f < 4; f++) {
      free((void *)inner[f].row_ids);
      free((void *)inner[f].assignment);
   }
   THD_cca_evaluation_free(binding);
   REQUIRE(live == 0);
   free(x);
   free(y);
   THD_sampleset_free(ss);
   printf("PASS M9a nested %d and binding-check %d local allocation failures; zero live allocations\n",
          calls, checks);
   puts("PASS retained inner/selected-refit/all-candidate failures; exact fit counts prove no fallback "
        "or fitting during provenance checks");
   return 0;
}
