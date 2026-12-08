/* Non-installed M9a adapter: actual dataset/table identity and production
   nested evaluation. Its text controls/JSON are test fixtures, not CLI formats. */
#include "thd_cca_io.h"
#include <limits.h>
static void integers(FILE *fp, const char *name, const int *v, int n)
{
   int i;
   fprintf(fp, "\"%s\":[", name);
   for (i = 0; i < n; i++)
      fprintf(fp, "%s%d", i ? "," : "", v[i]);
   fputc(']', fp);
}
static void doubles(FILE *fp, const char *name, const double *v, size_t n)
{
   fprintf(fp, "\"%s\":", name);
   THD_mva_json_doubles(fp, v, n);
}
static void labels(FILE *fp, const char *name, char **v, int n)
{
   int i;
   fprintf(fp, "\"%s\":[", name);
   for (i = 0; i < n; i++) {
      if (i)
         fputc(',', fp);
      THD_mva_json_string(fp, v[i]);
   }
   fputc(']', fp);
}
static void model(FILE *fp, const THD_cca_ridge *f)
{
   int block, j;
   if (!f) {
      fputs("null", fp);
      return;
   }
   fprintf(
       fp,
       "{\"n\":%d,\"p\":%d,\"q\":%d,\"k\":%d,\"nz\":%d,\"nuisance_rank\":%d,"
       "\"df\":%d,\"px\":%d,\"py\":%d,\"support_intersection\":%d,\"residual\":%d,\"rank_tol\":%.17g,"
       "\"model_n\":%d,\"model_df\":%d,",
       f->n, f->p, f->q, f->k, f->nz, f->nuisance_rank, f->df, f->px, f->py, f->support_intersection, 1,
       f->rank_tol, f->n, f->df);
   fprintf(fp,
           "\"alpha_x\":%.17g,\"alpha_y\":%.17g,\"tau_x\":%.17g,\"tau_y\":%.17g,"
           "\"lambda_x\":%.17g,\"lambda_y\":%.17g,\"identifiability_scale\":%.17g,",
           f->alpha_x, f->alpha_y, f->tau_x, f->tau_y, f->lambda_x, f->lambda_y,
           f->identifiability_scale);
   doubles(fp, "training_correlations", f->training_correlations, f->k);
   fputc(',', fp);
   doubles(fp, "xscore_sd", f->xscore_sd, f->k);
   fputc(',', fp);
   doubles(fp, "yscore_sd", f->yscore_sd, f->k);
   fputc(',', fp);
   doubles(fp, "zmean", f->zmean, f->nz);
   fputc(',', fp);
   doubles(fp, "zscale", f->zscale, f->nz);
   fputc(',', fp);
   doubles(fp, "design_projector", f->design_projector, (size_t)(f->nz + 1) * (f->nz + 1));
   fputc(',', fp);
   doubles(fp, "objective_roots", f->objective_roots, f->k);
   fprintf(fp, ",\"flags\":[");
   for (j = 0; j < f->k; j++)
      fprintf(fp, "%s%d", j ? "," : "", f->flags[j]);
   fputc(']', fp);
   for (block = 0; block < 2; block++) {
      const THD_cca_transform *t = block ? &f->y : &f->x;
      fprintf(fp, ",\"%s\":{\"p\":%d,\"rank\":%d,\"retained\":%d,\"nsingular\":%d,", block ? "y" : "x",
              t->p, block ? f->rank_y : f->rank_x, t->retained, t->nsingular);
      doubles(fp, "mean", t->mean, t->p);
      fputc(',', fp);
      doubles(fp, "beta", t->beta, (size_t)(f->nz + 1) * t->p);
      fputc(',', fp);
      doubles(fp, "singular", t->singular, t->nsingular);
      fputc(',', fp);
      doubles(fp, "pca", t->pca, (size_t)t->p * t->retained);
      fputc(',', fp);
      doubles(fp, "weight", block ? f->yweight : f->xweight, (size_t)t->p * f->k);
      fputc(',', fp);
      doubles(fp, "loading", block ? f->yloading : f->xloading, (size_t)t->p * f->k);
      fputc(',', fp);
      doubles(fp, "sd", block ? f->ysd : f->xsd, t->p);
      fprintf(fp, ",\"excluded\":[");
      for (j = 0; j < t->p; j++)
         fprintf(fp, "%s%d", j ? "," : "", t->excluded[j]);
      fprintf(fp, "]}");
   }
   fputc('}', fp);
}
static float *gather(const float *v, int p, const int *rows, int n)
{
   float *out = THD_mva_allocate((size_t)n * p, sizeof(float));
   int i;
   for (i = 0; i < n; i++)
      memcpy(out + (size_t)i * p, v + (size_t)rows[i] * p, (size_t)p * sizeof(float));
   return out;
}
static char **names(int n, const char *prefix)
{
   char **v = THD_mva_allocate(n, sizeof(char *));
   int j;
   for (j = 0; j < n; j++) {
      char s[40];
      snprintf(s, sizeof(s), "%s%d", prefix, j);
      v[j] = strdup(s);
   }
   return v;
}
/* Read explicit parent IDs/row IDs/assignments and an ordered candidate grid. */
static THD_cca_ridge_inner_spec *read_inner(const char *path, int *np, int *nc, double **grid)
{
   FILE *fp = fopen(path, "r");
   THD_cca_ridge_inner_spec *v;
   int f, i;
   char word[256];
   if (!fp || fscanf(fp, "%d%d", np, nc) != 2 || *np < 1 || *np > 128 || *nc < 1 || *nc > 128)
      ERROR_exit("bad test plan header");
   *grid = THD_mva_allocate((size_t)*nc * 2, sizeof(double));
   for (i = 0; i < *nc * 2; i++)
      if (fscanf(fp, "%lf", *grid + i) != 1)
         ERROR_exit("bad test grid");
   v = THD_mva_allocate(*np, sizeof(*v));
   for (f = 0; f < *np; f++) {
      char **ids, **assign, **levels;
      if (fscanf(fp, "%255s%d%d", word, &v[f].n, &v[f].nlevels) != 3 || v[f].n < 1 || v[f].n > 512 ||
          v[f].nlevels < 1 || v[f].nlevels > 128)
         ERROR_exit("bad test parent");
      v[f].parent = strdup(word);
      ids = THD_mva_allocate(v[f].n, sizeof(char *));
      assign = THD_mva_allocate(v[f].n, sizeof(char *));
      levels = THD_mva_allocate(v[f].nlevels, sizeof(char *));
      for (i = 0; i < v[f].nlevels; i++) {
         if (fscanf(fp, "%255s", word) != 1)
            ERROR_exit("bad inner level");
         levels[i] = strdup(word);
      }
      for (i = 0; i < v[f].n; i++) {
         if (fscanf(fp, "%255s", word) != 1)
            ERROR_exit("bad parent row");
         ids[i] = strdup(word);
         if (fscanf(fp, "%255s", word) != 1)
            ERROR_exit("bad inner assignment");
         assign[i] = strdup(word);
      }
      v[f].row_ids = (const char *const *)ids;
      v[f].assignment = (const char *const *)assign;
      v[f].levels = (const char *const *)levels;
   }
   fclose(fp);
   return v;
}
static void free_inner(THD_cca_ridge_inner_spec *v, int np)
{
   int f;
   for (f = 0; f < np; f++) {
      free((void *)v[f].parent);
      THD_sampleset_free_levels((char **)v[f].row_ids, v[f].n);
      THD_sampleset_free_levels((char **)v[f].assignment, v[f].n);
      THD_sampleset_free_levels((char **)v[f].levels, v[f].nlevels);
   }
   free(v);
}
/* Serialize all numerical evidence and exercise labeled projection after the
   caller inputs have been freed. The selected parent/candidate is explicit. */
static void trial(FILE *fp, const THD_cca_ridge_nested *r, int f, int c, int h, const char *action,
                  int *rejected)
{
   const THD_cca_evaluation *b = r->input;
   const THD_cca_ridge_parent *p = &r->parent[f];
   const THD_cca_ridge_trial *t = c < 0 ? &p->outer : &p->trial[(size_t)c * p->nlevels + h];
   const THD_foldplan *plan = c < 0 ? b->plan : p->plan;
   int which = c < 0 ? f : h, nt = plan->ntrain[which], ne = plan->ntest[which], i, block,
       k = t->fit ? t->fit->k : 0;
   int *train = THD_mva_allocate(nt, sizeof(int)), *test = THD_mva_allocate(ne, sizeof(int));
   char err[512];
   for (i = 0; i < nt; i++)
      train[i] = c < 0 ? plan->train[which][i] : b->plan->train[f][plan->train[which][i]];
   for (i = 0; i < ne; i++)
      test[i] = c < 0 ? plan->test[which][i] : b->plan->train[f][plan->test[which][i]];
   fprintf(fp, "{\"status\":%d,\"error\":", t->status);
   THD_mva_json_string(fp, t->error);
   fputc(',', fp);
   integers(fp, "train", train, nt);
   fputc(',', fp);
   integers(fp, "test", test, ne);
   fputc(',', fp);
   doubles(fp, "values", t->values, c < 0 ? b->modes : 1);
   fputc(',', fp);
   integers(fp, "flags", t->flags, c < 0 ? b->modes : 1);
   fputs(",\"model\":", fp);
   model(fp, t->fit);
   if (!t->status) {
      char **ids = THD_mva_allocate(ne, sizeof(char *));
      double *scores = THD_mva_allocate((size_t)ne * k, sizeof(double));
      float *z = b->nz ? gather(b->z, b->nz, test, ne) : NULL;
      THD_cca_labeled_matrix zv = {ne, b->nz, z, (const char *const *)ids,
                                   (const char *const *)b->znames};
      for (i = 0; i < ne; i++)
         ids[i] = b->sample[test[i]];
      for (block = 0; block < 2; block++) {
         int width = block ? b->q : b->p;
         float *x = gather(block ? b->y : b->x, width, test, ne);
         THD_cca_labeled_matrix v = {ne, width, x, (const char *const *)ids,
                                     (const char *const *)(block ? b->ynames : b->xnames)};
         if (!THD_cca_ridge_nested_project(r, f, c, h, block, &v, b->nz ? &zv : NULL, scores, err,
                                           sizeof(err)))
            ERROR_exit("bound project: %s", err);
         if (memcmp(scores, block ? t->ys : t->xs, (size_t)ne * k * sizeof(double)))
            ERROR_exit("bound scores differ");
         if (f == 0 && block == 0 &&
             ((c == -1 && !strncmp(action, "project-", 8)) ||
              (c == 0 && h == 0 && !strncmp(action, "inner-project-", 14)))) {
            const char *mode = action + (c < 0 ? 8 : 14);
            int ff = f, cc = c, hh = h;
            if (!strcmp(mode, "new-values")) {
               double *expected = THD_mva_allocate((size_t)ne * k, sizeof(double));
               x[0] += 7;
               if (!THD_cca_ridge_nested_project(r, f, c, h, block, &v, b->nz ? &zv : NULL, scores, err,
                                                 sizeof(err)) ||
                   !THD_cca_ridge_project(t->fit, block, x, ne, width, z, b->nz, expected, err,
                                          sizeof(err)))
                  ERROR_exit("new bound values failed");
               if (memcmp(scores, expected, (size_t)ne * k * sizeof(double)))
                  ERROR_exit("new value projection differs");
               free(expected);
            } else {
               if (!strcmp(mode, "row")) {
                  char *swap = ids[0];
                  ids[0] = ids[1];
                  ids[1] = swap;
               } else if (!strcmp(mode, "schema"))
                  v.names = (const char *const *)b->ynames;
               else if (!strcmp(mode, "zschema"))
                  zv.names = (const char *const *)b->xnames;
               else if (!strcmp(mode, "missing-z"))
                  zv.p = 0;
               else if (!strcmp(mode, "parent"))
                  ff = (f + 1) % b->plan->nfold;
               else if (!strcmp(mode, "candidate"))
                  cc = r->ncandidate;
               else if (!strcmp(mode, "fold"))
                  hh = p->nlevels;
               else
                  ERROR_exit("unknown projection mutation");
               if (THD_cca_ridge_nested_project(r, ff, cc, hh, block, &v, b->nz ? &zv : NULL, scores,
                                                err, sizeof(err)))
                  ERROR_exit("bad bound projection accepted");
               (*rejected)++;
               for (i = 0; i < ne; i++)
                  ids[i] = b->sample[test[i]];
               zv.names = (const char *const *)b->znames;
               zv.p = b->nz;
            }
         }
         free(x);
      }
      fputc(',', fp);
      doubles(fp, "xs", t->xs, (size_t)ne * k);
      fputc(',', fp);
      doubles(fp, "ys", t->ys, (size_t)ne * k);
      free(ids);
      free(scores);
      free(z);
   }
   fputs(",\"after\":", fp);
   model(fp, t->fit);
   fputc('}', fp);
   free(train);
   free(test);
}
int main(int argc, char **argv)
{
   THD_datatable *dt;
   THD_sampleset *ss;
   THD_sampleset_columns cols = {"Subj", NULL, NULL, NULL, "ID"};
   THD_3dim_dataset *maskset;
   byte *mask;
   intvec vox;
   THD_cca_eval_spec s = {0};
   THD_cca_ridge_nested_spec ns = {0};
   THD_cca_ridge_nested *r;
   THD_cca_ridge_inner_spec *inside;
   double *grid;
   int np, nc;
   char err[512], **xn, **yn, **zn = NULL, **xids, **yids;
   float *x, *y;
   int i, f, rejected = 0;
   FILE *fp;
   const char *action;
   if (argc < 14)
      ERROR_exit("table mask output q nz px py modes fixed nlevels action planfile levels...");
   s.y.p = atoi(argv[4]);
   s.nz = atoi(argv[5]);
   s.px = atoi(argv[6]);
   s.py = atoi(argv[7]);
   s.modes = atoi(argv[8]);
   s.fixed = atoi(argv[9]);
   s.nlevels = atoi(argv[10]);
   action = argv[11];
   if (s.y.p < 1 || s.y.p > 128 || s.nz < 0 || s.nz > 128 || s.nlevels < 2 || argc != 13 + s.nlevels)
      ERROR_exit("bad adapter dimensions");
   s.levels = (const char *const *)(argv + 13);
   s.rank_tol = THD_CCA_RANK_TOL;
   dt = THD_read_datatable_file(argv[1]);
   ss = THD_sampleset_from_table(dt, &cols, err, sizeof(err));
   THD_free_datatable(dt);
   if (!ss)
      ERROR_exit("%s", err);
   if (!strcmp(action, "reverse"))
      for (i = 0; i < ss->nsample / 2; i++) {
         int j = ss->nsample - 1 - i, tmp;
         char *c = ss->sample_label[i];
         ss->sample_label[i] = ss->sample_label[j];
         ss->sample_label[j] = c;
#define SWAP(field)                                                                                     \
   tmp = ss->field[i];                                                                                  \
   ss->field[i] = ss->field[j];                                                                         \
   ss->field[j] = tmp
         SWAP(table_row);
         SWAP(sample_dset);
         SWAP(sample_brick);
         SWAP(subject);
#undef SWAP
      }
   if (!strcmp(action, "duplicate-table-row"))
      ss->table_row[1] = ss->table_row[0];
   x = THD_mva_load_masked(ss, argv[2], &vox, &maskset, &mask);
   s.x.p = vox.nar;
   xn = names(s.x.p, "x");
   yn = names(s.y.p, "y");
   if (s.nz)
      zn = names(s.nz, "z");
   y = THD_sampleset_numeric_columns(ss, (const char *const *)yn, s.y.p, err, sizeof(err));
   if (!y)
      ERROR_exit("%s", err);
   xids = THD_mva_allocate(ss->nsample, sizeof(char *));
   yids = THD_mva_allocate(ss->nsample, sizeof(char *));
   for (i = 0; i < ss->nsample; i++)
      xids[i] = yids[i] = ss->sample_label[i];
   if (!strcmp(action, "misalign-x")) {
      char *t = xids[0];
      xids[0] = xids[1];
      xids[1] = t;
   }
   if (!strcmp(action, "misalign-y")) {
      char *t = yids[0];
      yids[0] = yids[1];
      yids[1] = t;
   }
   if (!strcmp(action, "duplicate-x-schema")) {
      free(xn[1]);
      xn[1] = strdup(xn[0]);
   }
   if (!strcmp(action, "empty-x-schema")) {
      free(xn[0]);
      xn[0] = strdup("");
   }
   if (!strcmp(action, "duplicate-y-schema")) {
      free(yn[1]);
      yn[1] = strdup(yn[0]);
   }
   if (!strcmp(action, "duplicate-z-schema") && s.nz > 1) {
      free(zn[1]);
      zn[1] = strdup(zn[0]);
   }
   if (!strcmp(action, "nonfinite-x"))
      x[0] = NAN;
   if (!strcmp(action, "nonfinite-y"))
      y[0] = NAN;
   if (!strcmp(action, "mismatched-affine"))
      ss->dset[0]->daxes->ijk_to_dicom_real.m[0][3] += 1;
   if (!strcmp(action, "mismatched-grid"))
      ss->dset[0]->daxes->nxx++;
   s.samples = ss;
   s.unit_column = "Unit";
   s.fold_column = "Fold";
   s.x.n = s.y.n = ss->nsample;
   s.x.values = x;
   s.y.values = y;
   s.x.names = (const char *const *)xn;
   s.y.names = (const char *const *)yn;
   s.x.row_ids = (const char *const *)xids;
   s.y.row_ids = (const char *const *)yids;
   s.znames = (const char *const *)zn;
   inside = read_inner(argv[12], &np, &nc, &grid);
   ns.outer = s;
   ns.nparent = np;
   ns.ncandidate = nc;
   ns.inner = inside;
   ns.grid = grid;
   if (!strcmp(action, "missing-parent"))
      ns.nparent--;
   if (!strcmp(action, "parent-order")) {
      THD_cca_ridge_inner_spec swap = inside[0];
      inside[0] = inside[1];
      inside[1] = swap;
   }
   if (!strcmp(action, "bad-grid-size"))
      ns.ncandidate = INT_MAX;
   r = THD_cca_ridge_nested_evaluate(&ns, err, sizeof(err));
   if (!r)
      ERROR_exit("%s", err);
   if (!THD_cca_ridge_nested_check(r, &ns, err, sizeof(err)))
      ERROR_exit("initial binding: %s", err);
   if (!strncmp(action, "check-", 6)) {
      if (!strcmp(action, "check-x"))
         x[0] += 1;
      else if (!strcmp(action, "check-y"))
         y[0] += 1;
      else if (!strcmp(action, "check-schema")) {
         char *v = xn[0];
         xn[0] = xn[1];
         xn[1] = v;
      } else if (!strcmp(action, "check-zschema")) {
         char *v = zn[0];
         zn[0] = zn[1];
         zn[1] = v;
      } else if (!strcmp(action, "check-levels")) {
         char *v = argv[13];
         argv[13] = argv[14];
         argv[14] = v;
      } else if (!strcmp(action, "check-source"))
         ss->sample_brick[0] = ss->sample_brick[1];
      else if (!strcmp(action, "check-table-row"))
         ss->table_row[0] = ss->table_row[1];
      else if (!strcmp(action, "check-subject"))
         ss->subject[0] = ss->subject[3];
      else if (!strcmp(action, "check-row-id")) {
         char *v = ss->sample_label[0];
         ss->sample_label[0] = ss->sample_label[1];
         ss->sample_label[1] = v;
      } else if (!strcmp(action, "check-px"))
         ns.outer.px++;
      else if (!strcmp(action, "check-modes"))
         ns.outer.modes++;
      else if (!strcmp(action, "check-tol"))
         ns.outer.rank_tol *= 2;
      else if (!strcmp(action, "check-grid-value"))
         grid[0] += .123;
      else if (!strcmp(action, "check-grid-order")) {
         double a = grid[0], b = grid[1];
         grid[0] = grid[2];
         grid[1] = grid[3];
         grid[2] = a;
         grid[3] = b;
      } else if (!strcmp(action, "check-parent")) {
         free((void *)inside[0].parent);
         inside[0].parent = strdup("wrong-parent");
      } else if (!strcmp(action, "check-parent-count"))
         ns.nparent--;
      else if (!strcmp(action, "check-parent-row")) {
         char **v = (char **)inside[0].row_ids, *swap = v[0];
         v[0] = v[1];
         v[1] = swap;
      } else if (!strcmp(action, "check-inner-order")) {
         char **v = (char **)inside[0].levels, *swap = v[0];
         v[0] = v[1];
         v[1] = swap;
      } else if (!strcmp(action, "check-inner-rename")) {
         char **v = (char **)inside[0].assignment, **levels = (char **)inside[0].levels;
         for (i = 0; i < inside[0].n; i++)
            if (!strcmp(v[i], levels[0])) {
               free(v[i]);
               v[i] = strdup("renamed");
            }
         free(levels[0]);
         levels[0] = strdup("renamed");
      } else if (!strcmp(action, "check-affine"))
         ss->dset[0]->daxes->ijk_to_dicom_real.m[0][3] += 1;
      else if (!strcmp(action, "check-grid"))
         ss->dset[0]->daxes->nxx++;
      else {
         const char *column = !strcmp(action, "check-unit")   ? "Unit"
                              : !strcmp(action, "check-fold") ? "Fold"
                                                              : "z0";
         int col = THD_datatable_column(ss->metadata, (char *)column);
         if (col < 0)
            ERROR_exit("unknown mutation");
         free(DT_CELL(ss->metadata, 0, col));
         DT_CELL(ss->metadata, 0, col) = strdup(!strcmp(column, "z0") ? "999" : "changed");
      }
      if (THD_cca_ridge_nested_check(r, &ns, err, sizeof(err)))
         ERROR_exit("changed provenance accepted");
      rejected++;
      if (!strcmp(action, "check-affine"))
         ss->dset[0]->daxes->ijk_to_dicom_real.m[0][3] -= 1;
      if (!strcmp(action, "check-grid"))
         ss->dset[0]->daxes->nxx--;
   }
   free_inner(inside, np);
   free(grid);
   free(x);
   free(y);
   free(xids);
   free(yids);
   THD_sampleset_free_levels(xn, s.x.p);
   THD_sampleset_free_levels(yn, s.y.p);
   if (zn)
      THD_sampleset_free_levels(zn, s.nz);
   THD_sampleset_free(ss);
   free(vox.ar);
   free(mask);
   DSET_delete(maskset);
   fp = THD_mva_new_text(argv[3]);
   {
      const THD_cca_evaluation *b = r->input;
      int c, h;
      fprintf(fp, "{\"protocol\":\"%s\",\"nfold\":%d,", r->protocol, b->plan->nfold);
      labels(fp, "sample", b->sample, b->n);
      fputc(',', fp);
      labels(fp, "subject", b->subject, b->n);
      fputc(',', fp);
      labels(fp, "source", b->source, b->n);
      fputc(',', fp);
      labels(fp, "unit", b->unit, b->n);
      fputc(',', fp);
      labels(fp, "assignment", b->assignment, b->n);
      fputc(',', fp);
      labels(fp, "levels", b->levels, b->nlevels);
      fputc(',', fp);
      labels(fp, "xnames", b->xnames, b->p);
      fputc(',', fp);
      labels(fp, "ynames", b->ynames, b->q);
      fputc(',', fp);
      labels(fp, "znames", b->znames, b->nz);
      fputc(',', fp);
      integers(fp, "table_row", b->table_row, b->n);
      fputc(',', fp);
      integers(fp, "brick", b->brick, b->n);
      fputc(',', fp);
      integers(fp, "shape", b->shape, 3 * b->n);
      fputc(',', fp);
      doubles(fp, "affine", b->affine, (size_t)12 * b->n);
      fputc(',', fp);
      doubles(fp, "grid", r->grid, (size_t)r->ncandidate * 2);
      fputc(',', fp);
      doubles(fp, "mean", r->mean, b->modes);
      fputc(',', fp);
      integers(fp, "count", r->count, b->modes);
      fputs(",\"parents\":[", fp);
      for (f = 0; f < b->plan->nfold; f++) {
         const THD_cca_ridge_parent *p = &r->parent[f];
         if (f)
            fputc(',', fp);
         fputs("{\"name\":", fp);
         THD_mva_json_string(fp, p->parent);
         fputc(',', fp);
         labels(fp, "row_ids", p->row_ids, p->n);
         fputc(',', fp);
         labels(fp, "assignment", p->assignment, p->n);
         fputc(',', fp);
         labels(fp, "levels", p->levels, p->nlevels);
         fputc(',', fp);
         integers(fp, "train_units", p->train_units, p->nlevels);
         fputc(',', fp);
         integers(fp, "test_units", p->test_units, p->nlevels);
         fputc(',', fp);
         doubles(fp, "selection_mean", p->selection_mean, r->ncandidate);
         fputc(',', fp);
         integers(fp, "selection_count", p->selection_count, r->ncandidate);
         fprintf(fp, ",\"selected\":%d,\"inner\":[", p->selected);
         for (c = 0; c < r->ncandidate; c++) {
            if (c)
               fputc(',', fp);
            fputc('[', fp);
            for (h = 0; h < p->nlevels; h++) {
               if (h)
                  fputc(',', fp);
               trial(fp, r, f, c, h, action, &rejected);
            }
            fputc(']', fp);
         }
         fputs("],\"outer\":", fp);
         trial(fp, r, f, -1, -1, action, &rejected);
         fputc('}', fp);
      }
   }
   fprintf(fp, "],\"rejected_checks\":%d}\n", rejected);
   THD_mva_close_text(fp, argv[3]);
   THD_cca_ridge_nested_free(r);
   return 0;
}
