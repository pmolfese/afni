/* Bounded M8d frontend preparation; no user-facing option parsing. */
#include "thd_cca_io.h"
#include "thd_permute.h"
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <float.h>

/* Sorting only a temporary pointer vector keeps voxel-feature validation
   O(p log p) while preserving the caller's feature ordering. */
static int cca_rows_compare_labels(const void *a, const void *b)
{
   return strcmp(*(const char *const *)a, *(const char *const *)b);
}

/* Copy a unique, nonempty label vector, preserving all identifier bytes. */
static char **cca_rows_labels(char **labels, int n)
{
   char **copy = THD_mva_allocate(n, sizeof(char *));
   char **sorted = THD_mva_allocate(n, sizeof(char *));
   int i;
   for (i = 0; i < n; i++) {
      if (!labels || !labels[i] || !*labels[i])
         ERROR_exit("CCA rows: empty/missing label");
      copy[i] = strdup(labels[i]);
      if (!copy[i])
         ERROR_exit("CCA rows: cannot copy label");
      sorted[i] = copy[i];
   }
   qsort(sorted,n,sizeof(char *),cca_rows_compare_labels);
   for (i = 1; i < n; i++)
      if (!strcmp(sorted[i-1],sorted[i]))
         ERROR_exit("CCA rows: duplicate label %s",sorted[i]);
   free(sorted);
   return copy;
}

/* Parse the original cell as double, avoiding the table's float numeric cache. */
static double cca_rows_number(const char *cell)
{
   char *end;
   double value;
   if (!cell || !*cell)
      ERROR_exit("CCA rows: empty cluster covariate");
   errno = 0;
   value = strtod(cell, &end);
   if (end == cell || errno == ERANGE || !isfinite(value))
      ERROR_exit("CCA rows: nonfinite/invalid cluster covariate");
   while (isspace((unsigned char)*end)) end++;
   if (*end)
      ERROR_exit("CCA rows: nonnumeric cluster covariate");
   return value;
}

/* Gather whole feature rows without modifying the caller's sample-order data. */
static float *cca_rows_gather(const THD_cca_rows *r, const float *input, int p)
{
   int i, j;
   float *out = THD_mva_allocate((size_t)r->n*p, sizeof(float));
   for (i = 0; i < r->n; i++)
      for (j = 0; j < p; j++) {
         float value = input[(size_t)r->row_of[i]*p+j];
         if (!isfinite(value))
            ERROR_exit("CCA rows: nonfinite feature input");
         out[(size_t)i*p+j] = value;
      }
   return out;
}

/* Snapshot identities and assemble both blocks and C in the SAME declared
   Cartesian order before constructing a selector or fitting any model. */
THD_cca_rows *THD_cca_rows_prepare(const THD_sampleset *ss,
   const char *cluster_column, const char *role_column,
   int g, char **clusters, int m, char **roles,
   const float *x, int p, char **xnames, const float *y, int q, char **ynames,
   int nc, char **cnames, const int *dropped, int ndropped,
   int px, int py, double tol)
{
   THD_cca_rows *r;
   THD_datatable *table;
   THD_sampleset_identity *identity;
   char *columns[2], err[512];
   int levels[2], i, j, k, col, previous;
   float *cx, *cy;
   if (!ss || !ss->metadata || !ss->table_row || !ss->sample_label ||
       !ss->sample_dset || !ss->sample_brick || !ss->subject || !ss->subject_label ||
       ss->nsubject < 1 || !cluster_column || !role_column ||
       g < 2 || m < 1 || g > INT_MAX/m || ss->nsample != g*m || !clusters || !roles ||
       !x || !y || p < 1 || q < 1 || nc < 0 || nc > g-2 ||
       (nc ? (!cnames || !cnames[0] || strcmp(cnames[0], "(Intercept)")) : cnames != NULL))
      ERROR_exit("CCA rows: invalid dimensions/schema");
   if ((size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)ss->nsample ||
       (size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)p ||
       (size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)q)
      ERROR_exit("CCA rows: arrays exceed 256 MiB budget");
   for (i = 0; i < ss->nsample; i++) {
      if (ss->table_row[i] < 0 || ss->table_row[i] >= ss->metadata->nrow)
         ERROR_exit("CCA rows: invalid metadata row");
      if (ss->subject[i] < 0 || ss->subject[i] >= ss->nsubject ||
          !ss->subject_label[ss->subject[i]] || !*ss->subject_label[ss->subject[i]])
         ERROR_exit("CCA rows: invalid subject identity");
      for (j = 0; j < i; j++)
         if (ss->table_row[j] == ss->table_row[i])
            ERROR_exit("CCA rows: repeated metadata row");
   }
   table = THD_datatable_select_rows(ss->metadata, ss->table_row, ss->nsample);
   if (!table)
      ERROR_exit("CCA rows: cannot select metadata rows");
   columns[0] = (char *)cluster_column; columns[1] = (char *)role_column;
   levels[0] = g; levels[1] = m;
   {
      char **orders[2] = {clusters, roles};
      r = THD_mva_allocate(1, sizeof(*r));
      r->index = THD_datatable_index_columns(table, 2, columns, levels, orders);
   }
   if (!r->index)
      ERROR_exit("CCA rows: cannot index cluster/role cells");
   r->n = ss->nsample; r->g = g; r->m = m; r->nc = nc;
   r->row_of = THD_mva_allocate(r->n, sizeof(int));
   r->canonical_of = THD_mva_allocate(r->n, sizeof(int));
   r->table_row = THD_mva_allocate(r->n, sizeof(int));
   r->brick = THD_mva_allocate(r->n, sizeof(int));
   r->source = THD_mva_allocate(r->n, sizeof(char *));
   r->subject = THD_mva_allocate(r->n, sizeof(char *));
   r->sample = cca_rows_labels(ss->sample_label, r->n);
   r->xnames = cca_rows_labels(xnames, p); r->ynames = cca_rows_labels(ynames, q);
   identity = THD_sampleset_build_identity(ss, err, sizeof(err));
   if (!identity) ERROR_exit("CCA rows: %s", err);
   for (i = 0; i < r->n; i++) {
      r->row_of[i] = r->index->row_of[i];
      r->canonical_of[r->row_of[i]] = i;
      r->table_row[i] = ss->table_row[i];
      r->brick[i] = ss->sample_brick[i];
      r->source[i] = strdup(identity->dataset_path[ss->sample_dset[i]]);
      r->subject[i] = strdup(ss->subject_label[ss->subject[i]]);
      if (!r->source[i] || !r->subject[i]) ERROR_exit("CCA rows: cannot copy source identity");
   }
   THD_sampleset_free_identity(identity);
   if (nc) {
      r->cnames = cca_rows_labels(cnames, nc);
      r->c = THD_mva_allocate((size_t)g*nc, sizeof(double));
      for (i = 0; i < g; i++) r->c[i*nc] = 1;
      for (j = 1; j < nc; j++) {
         col = THD_datatable_column(table, cnames[j]);
         if (col < 0) ERROR_exit("CCA rows: missing nuisance column %s", cnames[j]);
         for (previous = 1; previous < j; previous++)
            if (col == THD_datatable_column(table, cnames[previous]))
               ERROR_exit("CCA rows: repeated nuisance column");
         for (i = 0; i < g; i++) {
            r->c[i*nc+j] = cca_rows_number(DT_CELL(table,r->row_of[i*m],col));
            for (k = 1; k < m; k++)
               if (cca_rows_number(DT_CELL(table,r->row_of[i*m+k],col)) != r->c[i*nc+j])
                  ERROR_exit("CCA rows: nuisance %s varies within cluster %s", cnames[j], clusters[i]);
         }
      }
   }
   THD_free_datatable(table);
   cx = cca_rows_gather(r,x,p); cy = cca_rows_gather(r,y,q);
   r->fit = THD_cca_cluster_fit(cx,cy,r->c,g,m,p,q,nc,dropped,ndropped,px,py,tol,err,sizeof(err));
   free(cx); free(cy);
   if (!r->fit) ERROR_exit("CCA rows: %s", err);
   return r;
}

/* Free only owned snapshots; the source sample set is never retained. */
void THD_cca_rows_free(THD_cca_rows *r)
{
   if (!r) return;
   THD_sampleset_free_levels(r->sample,r->n);
   THD_sampleset_free_levels(r->source,r->n);
   THD_sampleset_free_levels(r->subject,r->n);
   THD_sampleset_free_levels(r->xnames,r->fit->model->p);
   THD_sampleset_free_levels(r->ynames,r->fit->model->q);
   THD_sampleset_free_levels(r->cnames,r->nc);
   THD_free_datatable_index(r->index);
   THD_cca_cluster_free(r->fit);
   free(r->row_of); free(r->canonical_of); free(r->table_row); free(r->brick);
   free(r->c); free(r->permutations.rows); free(r);
}

/* Scatter paired canonical training scores back into the original sample order. */
void THD_cca_rows_scores(const THD_cca_rows *r, double **xs, double **ys)
{
   int i, k = r->fit->model->k;
   char err[512];
   double *cx, *cy;
   if (!xs || !ys || xs == ys) ERROR_exit("CCA rows: invalid score outputs");
   cx = THD_mva_allocate((size_t)r->n*k, sizeof(double));
   cy = THD_mva_allocate((size_t)r->n*k, sizeof(double));
   *xs = THD_mva_allocate((size_t)r->n*k, sizeof(double));
   *ys = THD_mva_allocate((size_t)r->n*k, sizeof(double));
   if (!THD_cca_cluster_scores(r->fit,cx,cy,err,sizeof(err))) ERROR_exit("CCA rows: %s",err);
   for (i = 0; i < r->n; i++) {
      memcpy(*xs+(size_t)r->row_of[i]*k,cx+(size_t)i*k,k*sizeof(double));
      memcpy(*ys+(size_t)r->row_of[i]*k,cy+(size_t)i*k,k*sizeof(double));
   }
   free(cx); free(cy);
}

/* Use the same whole-block engine as the frozen calibration. Check peak
   materialized map/sign storage before invoking that shared generator. */
void THD_cca_rows_generate(THD_cca_rows *r, int draws, int seed, int exact)
{
   THD_mva_permutations *p = &r->permutations;
   int n = r->fit->effective_clusters*r->m, count, i;
   int *blocks;
   size_t bytes_per;
   PERM_scheme *scheme;
   PERM_set *set;
   if (p->rows || (exact != 0 && exact != 1) || seed < 0 || draws < 0 || draws == INT_MAX ||
       (exact ? (draws || seed) : !draws))
      ERROR_exit("CCA rows: invalid or repeated generation request");
   blocks = THD_mva_allocate(n,sizeof(int));
   for (i = 0; i < n; i++) blocks[i] = i/r->m;
   scheme = THD_perm_scheme_new(n);
   if (!scheme || !THD_perm_scheme_set_blocks(scheme,blocks))
      ERROR_exit("CCA rows: cannot construct whole-cluster scheme");
   free(blocks);
   scheme->exchange = PERM_EE; scheme->blockmode = PERM_WHOLE_BLOCK;
   scheme->exact = exact; scheme->nperm = draws+1; scheme->seed = seed;
   p->group_size = THD_perm_group_size(scheme);
   if (!p->group_size || (exact && (p->group_size < 0 || p->group_size > THD_MVA_PERM_MAX_EXACT)))
      ERROR_exit("CCA rows: exact group exceeds supported limit");
   count = draws+1;
   if (p->group_size > 0 && p->group_size <= THD_MVA_PERM_MAX_EXACT &&
       (exact || count >= p->group_size)) count = (int)p->group_size;
   bytes_per = (size_t)n*(2*sizeof(int)+sizeof(signed char));
   if ((size_t)n > THD_MVA_PERM_MEMORY/128 ||
       (size_t)count > (THD_MVA_PERM_MEMORY-(size_t)n*128)/bytes_per)
      ERROR_exit("CCA rows: mappings exceed 256 MiB budget");
   set = THD_perm_set_build(scheme);
   THD_perm_scheme_free(scheme);
   if (!set || set->nperm != count || (exact && !set->is_exact))
      ERROR_exit("CCA rows: generator failed/count mismatch");
   p->mode = THD_PLS_BEHAVIOR; p->draws = draws; p->seed = seed; p->exact_requested = exact;
   p->nperm = set->nperm; p->is_exact = set->is_exact;
   p->rows = THD_mva_allocate((size_t)n*p->nperm,sizeof(int));
   memcpy(p->rows,set->perm,(size_t)n*p->nperm*sizeof(int));
   THD_perm_set_free(set);
}

/* Small streaming tokens avoid allocating a file-sized serialization buffer. */
static void cca_rows_integer(FILE *fp, int verify, int value)
{
   char text[48]; snprintf(text,sizeof(text)," %d",value);
   THD_mva_permutation_piece(fp,verify,text);
}
static void cca_rows_double(FILE *fp, int verify, double value)
{
   char text[64]; snprintf(text,sizeof(text)," %.17g",value);
   THD_mva_permutation_piece(fp,verify,text);
}
static void cca_rows_label(FILE *fp, int verify, const char *value)
{
   THD_mva_permutation_piece(fp,verify," ");
   THD_mva_permutation_label(fp,verify,value);
}

/* One canonical versioned stream for save and strict replay. Original ordering
   is intentionally bound even though fitting is invariant to input row order.
   Raw C binds the declared model; normalized C/Q binds its actual coordinates. */
static void cca_rows_text(const THD_cca_rows *r, FILE *fp, int verify)
{
   const THD_cca_cluster *fit = r->fit;
   const THD_cca_model *model = fit->model;
   const THD_mva_permutations *p = &r->permutations;
   int i,j,n = fit->effective_clusters*r->m;
   char text[256];
   if (!fp || !p->rows) ERROR_exit("CCA rows: missing stream or generation");
   snprintf(text,sizeof(text),"3dCCA_CLUSTERS 1 %s %s %s %d %d\n",r->nc ? "theil" : "ordinary",
            THD_MVA_PERM_ENGINE,p->exact_requested ? "exact" : "auto",p->draws,p->seed);
   THD_mva_permutation_piece(fp,verify,text);
   snprintf(text,sizeof(text),"basis %s\ndimensions %d %d %d %d %d\n",
            r->nc ? "theil_cluster_spd_v1" : "original_rows_v1",r->n,r->g,r->m,r->nc,n);
   THD_mva_permutation_piece(fp,verify,text);
   snprintf(text,sizeof(text),"fit %d %d %d %d %d %d %d %d %d %.17g\n",
            model->p,model->q,model->pca_x,model->pca_y,model->rank_x,model->rank_y,
            model->rx,model->ry,model->df,model->rank_tol);
   THD_mva_permutation_piece(fp,verify,text);
   snprintf(text,sizeof(text),"sampling %s %d %lld\ndirection destination_to_source\nlabels percent_encoded_utf8\n",
            p->is_exact ? "exact" : "monte_carlo",p->nperm,p->group_size);
   THD_mva_permutation_piece(fp,verify,text);
   for (i=0;i<2;i++) {
      THD_mva_permutation_piece(fp,verify,i ? "roles" : "clusters");
      cca_rows_label(fp,verify,r->index->column[i]);
      for (j=0;j<r->index->nlevel[i];j++) cca_rows_label(fp,verify,r->index->level[i][j]);
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   for (i=0;i<3;i++) {
      int count = i==0 ? model->p : i==1 ? model->q : r->nc;
      char **names = i==0 ? r->xnames : i==1 ? r->ynames : r->cnames;
      THD_mva_permutation_piece(fp,verify,i==0 ? "x_features" : i==1 ? "y_features" : "c_columns");
      for(j=0;j<count;j++) cca_rows_label(fp,verify,names[j]);
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   for (i=0;i<r->n;i++) {
      int canonical = r->canonical_of[i];
      THD_mva_permutation_piece(fp,verify,"row");
      cca_rows_integer(fp,verify,i+1); cca_rows_integer(fp,verify,r->table_row[i]+1);
      cca_rows_integer(fp,verify,canonical+1);
      cca_rows_label(fp,verify,r->sample[i]);
      cca_rows_label(fp,verify,r->subject[i]);
      cca_rows_label(fp,verify,r->index->level[0][canonical/r->m]);
      cca_rows_label(fp,verify,r->index->level[1][canonical%r->m]);
      cca_rows_label(fp,verify,r->source[i]); cca_rows_integer(fp,verify,r->brick[i]);
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   if (r->nc) {
      for(i=0;i<r->g;i++) {
         THD_mva_permutation_piece(fp,verify,"design"); cca_rows_integer(fp,verify,i+1);
         for(j=0;j<r->nc;j++) cca_rows_double(fp,verify,r->c[i*r->nc+j]);
         for(j=0;j<r->nc;j++) cca_rows_double(fp,verify,fit->design[i*r->nc+j]);
         THD_mva_permutation_piece(fp,verify,"\n");
      }
      THD_mva_permutation_piece(fp,verify,"dropped");
      for(i=0;i<r->nc;i++) cca_rows_integer(fp,verify,fit->dropped[i]+1);
      THD_mva_permutation_piece(fp,verify,"\nretained");
      for(i=0;i<fit->effective_clusters;i++) cca_rows_integer(fp,verify,fit->retained[i]+1);
      THD_mva_permutation_piece(fp,verify,"\n");
      for(i=0;i<r->n;i++) {
         THD_mva_permutation_piece(fp,verify,"basis_row"); cca_rows_integer(fp,verify,i+1);
         for(j=0;j<n;j++) cca_rows_double(fp,verify,fit->partial->basis[(size_t)i*n+j]);
         THD_mva_permutation_piece(fp,verify,"\n");
      }
   }
   for(i=0;i<p->nperm;i++) {
      THD_mva_permutation_piece(fp,verify,"map"); cca_rows_integer(fp,verify,i+1);
      for(j=0;j<n;j++) cca_rows_integer(fp,verify,p->rows[(size_t)i*n+j]+1);
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   THD_mva_permutation_piece(fp,verify,"end\n");
   if (verify && (fgetc(fp)!=EOF || ferror(fp))) ERROR_exit("CCA rows: trailing/unreadable replay");
}

void THD_cca_rows_save(const THD_cca_rows *r, FILE *fp)
{
   cca_rows_text(r,fp,0);
}

/* Parse only bounded generation controls, then regenerate and compare every
   byte. There is no permissive metadata/map parser or fallback to old formats. */
void THD_cca_rows_load(THD_cca_rows *r, FILE *fp)
{
   char line[256],magic[32],version[32],axis[32],engine[32],kind[32],draws[32],seed[32],extra;
   int exact, b, s;
   if (!fp || !fgets(line,sizeof(line),fp) || !strchr(line,'\n') ||
       sscanf(line,"%31s %31s %31s %31s %31s %31s %31s %c",magic,version,axis,engine,kind,draws,seed,&extra)!=7 ||
       strcmp(magic,"3dCCA_CLUSTERS") || strcmp(version,"1") ||
       strcmp(axis,r->nc ? "theil" : "ordinary") || strcmp(engine,THD_MVA_PERM_ENGINE) ||
       (strcmp(kind,"auto") && strcmp(kind,"exact")))
      ERROR_exit("CCA rows: invalid/unsupported replay header");
   exact = !strcmp(kind,"exact");
   b = THD_mva_decimal_integer(draws,exact ? 0 : 1,"recorded draws");
   s = THD_mva_decimal_integer(seed,0,"recorded seed");
   if (fseek(fp,0,SEEK_SET)) ERROR_exit("CCA rows: replay stream is not seekable");
   THD_cca_rows_generate(r,b,s,exact);
   cca_rows_text(r,fp,1);
}
/* C2 input binding and grouped orchestration. Numerical transforms/metrics stay
   in thd_cca; source resolution and fold construction reuse shared AFNI APIs. */
static int cca_eval_error(char *err, int nerr, const char *message)
{
   if (err && nerr > 0) snprintf(err,(size_t)nerr,"C2: %s",message);
   return 0;
}
static void *cca_eval_array(size_t n, size_t width, size_t bytes)
{
   if (!n || !width || n > THD_CCA_TEST_LIMIT/bytes/width) return NULL;
   return calloc(n*width,bytes);
}
static char *cca_eval_text(const char *s)
{
   char *out;
   size_t n;
   if (!s || !*s) return NULL;
   n = strlen(s);
   if (n >= THD_CCA_TEST_LIMIT) return NULL;
   out = calloc(n+1,1);
   if (out) memcpy(out,s,n+1);
   return out;
}
static void cca_eval_labels_free(char **s, int n)
{
   int i;
   if (s) { for (i=0;i<n;i++) free(s[i]); free(s); }
}
/* Copy labels with optional uniqueness, sorting only scratch pointers. */
static char **cca_eval_labels(const char *const *labels, int n, int unique)
{
   char **out = NULL, **sorted = NULL;
   int i, ok = 0;
   if (!labels || n < 1) return NULL;
   out = cca_eval_array(n,1,sizeof(char *));
   sorted = cca_eval_array(n,1,sizeof(char *));
   if (!out || !sorted) goto cleanup;
   for (i=0;i<n;i++) {
      out[i] = cca_eval_text(labels[i]);
      if (!out[i]) goto cleanup;
      sorted[i] = out[i];
   }
   if (unique) {
      qsort(sorted,n,sizeof(char *),cca_rows_compare_labels);
      for (i=1;i<n;i++) if (!strcmp(sorted[i-1],sorted[i])) goto cleanup;
   }
   ok = 1;
cleanup:
   free(sorted);
   if (!ok) { cca_eval_labels_free(out,n); out = NULL; }
   return out;
}
void THD_cca_evaluation_free(THD_cca_evaluation *r)
{
   int f;
   if (!r) return;
   if (r->fold && r->plan) for (f=0;f<r->plan->nfold;f++) {
      THD_cca_train_free(r->fold[f].fit);
      free(r->fold[f].xs); free(r->fold[f].ys);
   }
   free(r->fold); THD_foldplan_free(r->plan);
   cca_eval_labels_free(r->sample,r->n); cca_eval_labels_free(r->subject,r->n);
   cca_eval_labels_free(r->source,r->n); cca_eval_labels_free(r->unit,r->n);
   cca_eval_labels_free(r->assignment,r->n); cca_eval_labels_free(r->levels,r->nlevels);
   cca_eval_labels_free(r->xnames,r->p); cca_eval_labels_free(r->ynames,r->q);
   cca_eval_labels_free(r->znames,r->nz);
   free(r->protocol); free(r->unit_column); free(r->fold_column); free(r->table_row); free(r->brick);
   free(r->shape); free(r->affine);
   free(r->x); free(r->y); free(r->z); free(r->values); free(r->flags);
   free(r->mean); free(r->count); free(r);
}

/* A labeled numeric block must be in the exact sample order, with no implicit
   sorting or dropped rows. Copy finite values so caller mutation is harmless. */
static float *cca_eval_matrix(const THD_cca_labeled_matrix *v, char **sample, int n)
{
   float *out;
   int i,j;
   if (!v || v->n != n || v->p < 1 || !v->values || !v->row_ids) return NULL;
   out = cca_eval_array(n,v->p,sizeof(float));
   if (!out) return NULL;
   for (i=0;i<n;i++) {
      if (!v->row_ids[i] || strcmp(v->row_ids[i],sample[i])) { free(out); return NULL; }
      for (j=0;j<v->p;j++) {
         float value = v->values[(size_t)i*v->p+j];
         if (!isfinite(value)) { free(out); return NULL; }
         out[(size_t)i*v->p+j] = value;
      }
   }
   return out;
}

typedef struct { const char *key; int row; } cca_eval_key;
static int cca_eval_key_order(const void *a, const void *b)
{
   const cca_eval_key *x=a,*y=b;
   int c=strcmp(x->key,y->key);
   return c ? c : (x->row > y->row)-(x->row < y->row);
}
/* Validate entire grouping units and known subject identities, without an
   O(n^2) pair scan. Unit representatives are original-row indices. */
static int cca_eval_groups(THD_cca_evaluation *r, const int *first, int *unit_id,
                           char *err, int nerr)
{
   cca_eval_key *keys = cca_eval_array(r->n,1,sizeof(*keys));
   int pass,i,j,ok=0;
   if (!keys) return cca_eval_error(err,nerr,"cannot allocate grouping scratch");
   for (pass=0;pass<2;pass++) {
      for (i=0;i<r->n;i++) { keys[i].key=pass?r->subject[i]:r->unit[i]; keys[i].row=i; }
      qsort(keys,r->n,sizeof(*keys),cca_eval_key_order);
      for (i=0;i<r->n;i++) {
         j=keys[i].row;
         if (!pass) unit_id[j]=j;
         if (i && !strcmp(keys[i-1].key,keys[i].key)) {
            int previous=keys[i-1].row;
            if ((!pass && strcmp(r->assignment[previous],r->assignment[j])) ||
                (pass && strcmp(r->unit[previous],r->unit[j]))) {
               cca_eval_error(err,nerr,pass?"subject identity crosses units":"unit split across folds");
               goto cleanup;
            }
            if (!pass) unit_id[j]=unit_id[previous];
         }
      }
   }
   for (i=0;i<r->n;i++)
      if (first[i]<0 || first[i]>=r->n || strcmp(r->unit[i],r->unit[first[i]])) {
         cca_eval_error(err,nerr,"resolved source selection crosses units"); goto cleanup;
      }
   ok=1;
cleanup:
   free(keys); return ok;
}

/* Prepare a complete owned binding, but no estimator. This shared path also
   validates a caller's proposed reuse without touching any existing model. */
static THD_cca_evaluation *cca_eval_snapshot(const THD_cca_eval_spec *s, char *err, int nerr)
{
   THD_cca_evaluation *r=NULL;
   THD_sampleset_identity *identity=NULL;
   const THD_sampleset *ss;
   int i,j,f,uc,fc,*assignment=NULL,*units=NULL,*seen=NULL,ok=0;
   if (!s || !(ss=s->samples) || !ss->metadata || ss->nsample<4 ||
       !ss->table_row || !ss->sample_label || !ss->subject || !ss->subject_label ||
       !ss->sample_brick || !ss->sample_dset || !s->unit_column || !s->fold_column ||
       s->x.n!=ss->nsample || s->y.n!=ss->nsample || s->x.p<1 || s->y.p<1 || s->nz<0 ||
       (s->nz ? !s->znames : s->znames!=NULL) || s->nlevels<2 || s->nlevels>ss->nsample ||
       (s->fixed!=0 && s->fixed!=1) || !s->levels || s->px<0 || s->py<0 || s->modes<1 ||
       !isfinite(s->rank_tol) || s->rank_tol<=0 || s->rank_tol>=1) {
      cca_eval_error(err,nerr,"invalid evaluation dimensions/schema/controls"); return NULL;
   }
   if ((size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(int)/2/(size_t)s->nlevels ||
       (size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)s->x.p ||
       (size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)s->y.p ||
       (s->nz && (size_t)ss->nsample > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)s->nz) ||
       (size_t)s->nlevels > THD_CCA_TEST_LIMIT/sizeof(double)/(size_t)s->modes) {
      cca_eval_error(err,nerr,"evaluation exceeds workspace budget"); return NULL;
   }
   uc=THD_datatable_column(ss->metadata,(char *)s->unit_column);
   fc=THD_datatable_column(ss->metadata,(char *)s->fold_column);
   if (uc<0 || fc<0) { cca_eval_error(err,nerr,"missing unit/fold column"); return NULL; }
   r=calloc(1,sizeof(*r)); if (!r) goto allocation_failure;
   r->n=ss->nsample; r->p=s->x.p; r->q=s->y.p; r->nz=s->nz;
   r->nlevels=s->nlevels; r->fixed=s->fixed; r->px=s->px; r->py=s->py;
   r->modes=s->modes; r->rank_tol=s->rank_tol;
   r->protocol=cca_eval_text(THD_CCA_EVAL_PROTOCOL);
   r->unit_column=cca_eval_text(s->unit_column); r->fold_column=cca_eval_text(s->fold_column);
   r->sample=cca_eval_labels((const char *const *)ss->sample_label,r->n,1);
   r->levels=cca_eval_labels(s->levels,r->nlevels,1);
   r->xnames=cca_eval_labels(s->x.names,r->p,1); r->ynames=cca_eval_labels(s->y.names,r->q,1);
   if (r->nz) r->znames=cca_eval_labels(s->znames,r->nz,1);
   if (!r->protocol || !r->unit_column || !r->fold_column || !r->sample || !r->levels ||
       !r->xnames || !r->ynames || (r->nz && !r->znames)) {
      cca_eval_error(err,nerr,"missing/duplicate label or label allocation failure"); goto cleanup;
   }
   if (r->fixed && (r->nlevels!=2 || strcmp(r->levels[0],"train") || strcmp(r->levels[1],"test"))) {
      cca_eval_error(err,nerr,"fixed split requires ordered train/test labels"); goto cleanup;
   }
   r->x=cca_eval_matrix(&s->x,r->sample,r->n); r->y=cca_eval_matrix(&s->y,r->sample,r->n);
   if (!r->x || !r->y) { cca_eval_error(err,nerr,"misaligned/nonfinite matrix or copy allocation failure"); goto cleanup; }
   r->unit=cca_eval_array(r->n,1,sizeof(char *)); r->assignment=cca_eval_array(r->n,1,sizeof(char *));
   r->subject=cca_eval_array(r->n,1,sizeof(char *)); r->source=cca_eval_array(r->n,1,sizeof(char *));
   r->table_row=cca_eval_array(r->n,1,sizeof(int)); r->brick=cca_eval_array(r->n,1,sizeof(int));
   r->shape=cca_eval_array(r->n,3,sizeof(int)); r->affine=cca_eval_array(r->n,12,sizeof(double));
   assignment=cca_eval_array(r->n,1,sizeof(int)); units=cca_eval_array(r->n,1,sizeof(int));
   seen=cca_eval_array(ss->metadata->nrow,1,sizeof(int));
   if (!r->unit || !r->assignment || !r->subject || !r->source || !r->table_row ||
       !r->brick || !r->shape || !r->affine || !assignment || !units || !seen) goto allocation_failure;
   identity=THD_sampleset_build_identity(ss,err,nerr); if (!identity) goto cleanup;
   for (i=0;i<r->n;i++) {
      int row=ss->table_row[i],subject=ss->subject[i];
      if (row<0 || row>=ss->metadata->nrow || seen[row] || subject<0 || subject>=ss->nsubject) {
         cca_eval_error(err,nerr,"invalid/repeated table row or subject"); goto cleanup;
      }
      seen[row]=1; r->table_row[i]=row; r->brick[i]=ss->sample_brick[i];
      {
         THD_3dim_dataset *ds=ss->dset[ss->sample_dset[i]];
         mat44 affine=DSET_CMAT(ds,1);
         int a,b;
         r->shape[3*i]=DSET_NX(ds); r->shape[3*i+1]=DSET_NY(ds); r->shape[3*i+2]=DSET_NZ(ds);
         for (a=0;a<3;a++) if (r->shape[3*i+a]<1 || (i && r->shape[3*i+a]!=r->shape[a])) {
            cca_eval_error(err,nerr,"source grid mismatch"); goto cleanup;
         }
         for (a=0;a<3;a++) for (b=0;b<4;b++) {
            if (!isfinite(affine.m[a][b])) { cca_eval_error(err,nerr,"nonfinite source affine"); goto cleanup; }
            r->affine[(size_t)i*12+4*a+b]=affine.m[a][b];
            if (i && fabs(r->affine[(size_t)i*12+4*a+b]-r->affine[4*a+b])>1e-4) {
               cca_eval_error(err,nerr,"source affine mismatch"); goto cleanup;
            }
         }
      }
      r->unit[i]=cca_eval_text(DT_CELL(ss->metadata,row,uc));
      r->assignment[i]=cca_eval_text(DT_CELL(ss->metadata,row,fc));
      r->subject[i]=cca_eval_text(ss->subject_label[subject]);
      r->source[i]=cca_eval_text(identity->dataset_path[ss->sample_dset[i]]);
      if (!r->unit[i] || !r->assignment[i] || !r->subject[i] || !r->source[i]) {
         cca_eval_error(err,nerr,"empty row identity/group/fold or allocation failure"); goto cleanup;
      }
      for (f=0;f<r->nlevels;f++) if (!strcmp(r->assignment[i],r->levels[f])) break;
      if (f==r->nlevels) { cca_eval_error(err,nerr,"unknown declared fold"); goto cleanup; }
      assignment[i]=f;
   }
   if (!cca_eval_groups(r,identity->first_sample,units,err,nerr)) goto cleanup;
   if (r->nz) {
      r->z=cca_eval_array(r->n,r->nz,sizeof(float)); if (!r->z) goto allocation_failure;
      for (j=0;j<r->nz;j++) {
         int col=THD_datatable_column(ss->metadata,r->znames[j]);
         if (col<0) { cca_eval_error(err,nerr,"missing nuisance schema column"); goto cleanup; }
         for (i=0;i<r->n;i++) {
            char *end; const char *cell=DT_CELL(ss->metadata,r->table_row[i],col);
            double v;
            if (!cell) { cca_eval_error(err,nerr,"missing nuisance value"); goto cleanup; }
            errno=0; v=strtod(cell,&end);
            if (end==cell || errno==ERANGE || !isfinite(v) || fabs(v)>FLT_MAX) {
               cca_eval_error(err,nerr,"invalid/nonfinite nuisance value"); goto cleanup;
            }
            while (isspace((unsigned char)*end)) end++;
            if (*end) { cca_eval_error(err,nerr,"nonnumeric nuisance value"); goto cleanup; }
            r->z[(size_t)i*r->nz+j]=(float)v;
         }
      }
   }
   r->plan=r->fixed ? THD_foldplan_fixed(ss,s->fold_column,"train","test",err,nerr) :
      THD_foldplan_from_assignments(r->n,r->nlevels,assignment,(const char *const *)r->levels,err,nerr);
   if (!r->plan) goto cleanup;
   r->fold=cca_eval_array(r->plan->nfold,1,sizeof(*r->fold)); if (!r->fold) goto allocation_failure;
   for (f=0;f<r->plan->nfold;f++) {
      for (i=0;i<r->n;i++) if (units[i]==i) {
         int test=r->fixed ? assignment[i]==1 : assignment[i]==f;
         if (test) r->fold[f].test_units++; else r->fold[f].train_units++;
      }
      if (r->fold[f].train_units<2 || r->fold[f].test_units<2) {
         cca_eval_error(err,nerr,"need at least two training and test units"); goto cleanup;
      }
   }
   ok=1; goto cleanup;
allocation_failure:
   cca_eval_error(err,nerr,"cannot allocate evaluation binding");
cleanup:
   THD_sampleset_free_identity(identity); free(assignment); free(units); free(seen);
   if (!ok) { THD_cca_evaluation_free(r); r=NULL; }
   return r;
}

/* Gather from the owned snapshot in original sample order. No test rows enter
   the fitted transform; all grouped construction occurs before this step. */
static float *cca_eval_gather(const float *x, int p, const int *rows, int n)
{
   float *out=cca_eval_array(n,p,sizeof(float));
   int i;
   if (out) for (i=0;i<n;i++) memcpy(out+(size_t)i*p,x+(size_t)rows[i]*p,(size_t)p*sizeof(float));
   return out;
}

THD_cca_evaluation *THD_cca_evaluate(const THD_cca_eval_spec *s, char *err, int nerr)
{
   THD_cca_evaluation *r=cca_eval_snapshot(s,err,nerr);
   int f,a;
   if (!r) return NULL;
   r->values=cca_eval_array(r->plan->nfold,r->modes,sizeof(double));
   r->flags=cca_eval_array(r->plan->nfold,r->modes,sizeof(int));
   r->mean=cca_eval_array(r->modes,1,sizeof(double)); r->count=cca_eval_array(r->modes,1,sizeof(int));
   if (!r->values || !r->flags || !r->mean || !r->count) goto allocation_failure;
   for (f=0;f<r->plan->nfold;f++) {
      THD_cca_eval_fold *fold=&r->fold[f];
      int nt=r->plan->ntrain[f],ne=r->plan->ntest[f];
      float *x=cca_eval_gather(r->x,r->p,r->plan->train[f],nt);
      float *y=cca_eval_gather(r->y,r->q,r->plan->train[f],nt);
      float *z=r->nz?cca_eval_gather(r->z,r->nz,r->plan->train[f],nt):NULL;
      if (!x || !y || (r->nz && !z)) { free(x);free(y);free(z);goto allocation_failure; }
      fold->fit=THD_cca_train_fit(x,y,z,nt,r->p,r->q,r->nz,r->px,r->py,r->rank_tol,fold->error,sizeof(fold->error));
      free(x);free(y);free(z);
      if (!fold->fit) fold->status=THD_CCA_EVAL_FIT_FAILED;
      else {
         int k=fold->fit->model->k;
         x=cca_eval_gather(r->x,r->p,r->plan->test[f],ne);
         y=cca_eval_gather(r->y,r->q,r->plan->test[f],ne);
         z=r->nz?cca_eval_gather(r->z,r->nz,r->plan->test[f],ne):NULL;
         fold->xs=cca_eval_array(ne,k,sizeof(double)); fold->ys=cca_eval_array(ne,k,sizeof(double));
         if (!x || !y || (r->nz && !z) || !fold->xs || !fold->ys) {
            free(x);free(y);free(z);goto allocation_failure;
         }
         if (!THD_cca_train_project(fold->fit,0,x,ne,r->p,z,r->nz,fold->xs,fold->error,sizeof(fold->error)) ||
             !THD_cca_train_project(fold->fit,1,y,ne,r->q,z,r->nz,fold->ys,fold->error,sizeof(fold->error)) ||
             !THD_cca_score_metrics(fold->fit,fold->xs,fold->ys,ne,fold->test_units,r->modes,
                r->values+(size_t)f*r->modes,r->flags+(size_t)f*r->modes,fold->error,sizeof(fold->error)))
            fold->status=THD_CCA_EVAL_PROJECT_FAILED;
         free(x);free(y);free(z);
      }
      if (fold->status) {
         free(fold->xs);free(fold->ys);fold->xs=fold->ys=NULL;
         for (a=0;a<r->modes;a++) {
            r->values[(size_t)f*r->modes+a]=NAN;
            r->flags[(size_t)f*r->modes+a]=THD_CCA_EVAL_FAILED;
         }
      }
   }
   if (!THD_cca_score_aggregate(r->values,r->plan->nfold,r->modes,r->mean,r->count,err,nerr)) {
      THD_cca_evaluation_free(r); return NULL;
   }
   return r;
allocation_failure:
   cca_eval_error(err,nerr,"cannot allocate grouped evaluation workspace");
   THD_cca_evaluation_free(r); return NULL;
}

static int cca_eval_same_labels(char **a,char **b,int n)
{
   int i;
   for (i=0;i<n;i++) if (strcmp(a[i],b[i])) return 0;
   return 1;
}
/* Exact snapshot equality, shared by C2 and M9a; no fitting or mutation. */
static int cca_eval_same_snapshot(const THD_cca_evaluation *r, const THD_cca_evaluation *t)
{
   int same;
   same=r->n==t->n && r->p==t->p && r->q==t->q && r->nz==t->nz && r->nlevels==t->nlevels &&
      r->fixed==t->fixed && r->px==t->px && r->py==t->py && r->modes==t->modes && r->rank_tol==t->rank_tol &&
      !strcmp(r->protocol,t->protocol) && !strcmp(r->unit_column,t->unit_column) && !strcmp(r->fold_column,t->fold_column);
   if (same) same=cca_eval_same_labels(r->sample,t->sample,r->n) &&
      cca_eval_same_labels(r->subject,t->subject,r->n) && cca_eval_same_labels(r->source,t->source,r->n) &&
      cca_eval_same_labels(r->unit,t->unit,r->n) && cca_eval_same_labels(r->assignment,t->assignment,r->n) &&
      cca_eval_same_labels(r->levels,t->levels,r->nlevels) && cca_eval_same_labels(r->xnames,t->xnames,r->p) &&
      cca_eval_same_labels(r->ynames,t->ynames,r->q) && cca_eval_same_labels(r->znames,t->znames,r->nz) &&
      !memcmp(r->table_row,t->table_row,(size_t)r->n*sizeof(int)) && !memcmp(r->brick,t->brick,(size_t)r->n*sizeof(int)) &&
      !memcmp(r->shape,t->shape,(size_t)r->n*3*sizeof(int)) && !memcmp(r->affine,t->affine,(size_t)r->n*12*sizeof(double)) &&
      !memcmp(r->x,t->x,(size_t)r->n*r->p*sizeof(float)) && !memcmp(r->y,t->y,(size_t)r->n*r->q*sizeof(float)) &&
      (!r->nz || !memcmp(r->z,t->z,(size_t)r->n*r->nz*sizeof(float)));
   return same;
}
/* Rebuild only the input binding, including finite values and resolved sources. */
int THD_cca_evaluation_check(const THD_cca_evaluation *r,const THD_cca_eval_spec *s,char *err,int nerr)
{
   THD_cca_evaluation *t;
   int same;
   if (!r) return cca_eval_error(err,nerr,"missing evaluation result");
   t=cca_eval_snapshot(s,err,nerr); if (!t) return 0;
   same=cca_eval_same_snapshot(r,t);
   THD_cca_evaluation_free(t);
   return same ? 1 : cca_eval_error(err,nerr,"evaluation provenance binding differs");
}

/* Validate actual row/schema labels before projecting new held-out values. */
int THD_cca_evaluation_project(const THD_cca_evaluation *r,int f,int block,
   const THD_cca_labeled_matrix *v,const THD_cca_labeled_matrix *z,double *scores,char *err,int nerr)
{
   int i,j,pass;
   if (!r || !r->plan || f<0 || f>=r->plan->nfold || !r->fold[f].fit ||
       (block!=0 && block!=1) || !v || !scores || (!!z != (r->nz>0)))
      return cca_eval_error(err,nerr,"invalid bound projection request");
   for (pass=0;pass<1+(r->nz>0);pass++) {
      const THD_cca_labeled_matrix *b=pass?z:v;
      int p=pass?r->nz:(block?r->q:r->p);
      char **names=pass?r->znames:(block?r->ynames:r->xnames);
      if (b->n!=r->plan->ntest[f] || b->p!=p || !b->values || !b->row_ids || !b->names)
         return cca_eval_error(err,nerr,"bound projection dimensions/schema differ");
      for (j=0;j<p;j++) if (!b->names[j] || strcmp(b->names[j],names[j]))
         return cca_eval_error(err,nerr,"bound projection schema order differs");
      for (i=0;i<b->n;i++) if (!b->row_ids[i] || strcmp(b->row_ids[i],r->sample[r->plan->test[f][i]]))
         return cca_eval_error(err,nerr,"bound projection row order differs");
   }
   return THD_cca_train_project(r->fold[f].fit,block,v->values,v->n,v->p,z?z->values:NULL,
                                r->nz,scores,err,nerr);
}

/* M9a nested grouped evaluation. Snapshot all metadata before fitting; each
   trial sees only its explicitly gathered training/validation rows. */
static int cca_ridge_error(char *err, int nerr, const char *message)
{
   if (err && nerr > 0)
      snprintf(err, (size_t)nerr, "M9a: %s", message);
   return 0;
}
static void cca_ridge_trial_clear(THD_cca_ridge_trial *t)
{
   THD_cca_ridge_free(t->fit);
   free(t->xs);
   free(t->ys);
   free(t->values);
   free(t->flags);
}
void THD_cca_ridge_nested_free(THD_cca_ridge_nested *r)
{
   int f;
   if (!r)
      return;
   if (r->parent && r->input)
      for (f = 0; f < r->input->plan->nfold; f++) {
         THD_cca_ridge_parent *p = &r->parent[f];
         size_t j;
         if (p->trial)
            for (j = 0; j < (size_t)r->ncandidate * p->nlevels; j++)
               cca_ridge_trial_clear(&p->trial[j]);
         free(p->trial);
         cca_ridge_trial_clear(&p->outer);
         free(p->parent);
         cca_eval_labels_free(p->row_ids, p->n);
         cca_eval_labels_free(p->assignment, p->n);
         cca_eval_labels_free(p->levels, p->nlevels);
         THD_foldplan_free(p->plan);
         free(p->train_units);
         free(p->test_units);
         free(p->selection_mean);
         free(p->selection_count);
      }
   free(r->parent);
   free(r->grid);
   free(r->protocol);
   free(r->values);
   free(r->flags);
   free(r->mean);
   free(r->count);
   THD_cca_evaluation_free(r->input);
   free(r);
}
/* Sort only a scratch copy: declared grid order is the scientific tie-break. */
static int cca_ridge_pair_order(const void *aa, const void *bb)
{
   const double *a = aa, *b = bb;
   if (a[0] != b[0])
      return a[0] > b[0] ? 1 : -1;
   return (a[1] > b[1]) - (a[1] < b[1]);
}
static int cca_ridge_grid(THD_cca_ridge_nested *r, const double *grid, char *err, int nerr)
{
   double *sorted = NULL;
   size_t i;
   int ok = 0;
   r->grid = cca_eval_array(r->ncandidate, 2, sizeof(double));
   sorted = cca_eval_array(r->ncandidate, 2, sizeof(double));
   if (!r->grid || !sorted) {
      cca_ridge_error(err, nerr, "cannot allocate candidate grid");
      goto cleanup;
   }
   for (i = 0; i < (size_t)r->ncandidate * 2; i++) {
      if (!isfinite(grid[i]) || grid[i] < 0) {
         cca_ridge_error(err, nerr, "invalid candidate penalty");
         goto cleanup;
      }
      r->grid[i] = sorted[i] = grid[i];
   }
   qsort(sorted, r->ncandidate, 2 * sizeof(double), cca_ridge_pair_order);
   for (i = 1; i < (size_t)r->ncandidate; i++)
      if (!cca_ridge_pair_order(sorted + 2 * (i - 1), sorted + 2 * i)) {
         cca_ridge_error(err, nerr, "duplicate candidate pair");
         goto cleanup;
      }
   ok = 1;
cleanup:
   free(sorted);
   return ok;
}
/* Inner identities inherit validated outer units/subjects/resolved sources.
   Keeping each unit intact therefore keeps every known dependency intact.
   Inner plans use local indices; exact parent row IDs bind their global map. */
static int cca_ridge_inner_bind(THD_cca_ridge_nested *r, int f, const THD_cca_ridge_inner_spec *s,
                                char *err, int nerr)
{
   THD_cca_evaluation *b = r->input;
   THD_cca_ridge_parent *p = &r->parent[f];
   int i, j, h, *assignment = NULL, *units = NULL, ok = 0;
   cca_eval_key *keys = NULL;
   p->n = s->n;
   p->nlevels = s->nlevels;
   p->selected = -1;
   p->parent = cca_eval_text(s->parent);
   p->row_ids = cca_eval_labels(s->row_ids, p->n, 1);
   p->assignment = cca_eval_labels(s->assignment, p->n, 0);
   p->levels = cca_eval_labels(s->levels, p->nlevels, 1);
   assignment = cca_eval_array(p->n, 1, sizeof(int));
   units = cca_eval_array(p->n, 1, sizeof(int));
   keys = cca_eval_array(p->n, 1, sizeof(*keys));
   if (!p->parent || !p->row_ids || !p->assignment || !p->levels || !assignment || !units || !keys) {
      cca_ridge_error(err, nerr, "invalid inner labels or binding allocation failure");
      goto cleanup;
   }
   for (i = 0; i < p->n; i++) {
      int global = b->plan->train[f][i];
      if (strcmp(p->row_ids[i], b->sample[global])) {
         cca_ridge_error(err, nerr, "inner row order differs from outer-training parent");
         goto cleanup;
      }
      for (h = 0; h < p->nlevels; h++)
         if (!strcmp(p->assignment[i], p->levels[h]))
            break;
      if (h == p->nlevels) {
         cca_ridge_error(err, nerr, "unknown inner fold assignment");
         goto cleanup;
      }
      assignment[i] = h;
      keys[i].row = i;
      keys[i].key = b->unit[global];
   }
   qsort(keys, p->n, sizeof(*keys), cca_eval_key_order);
   for (i = 0; i < p->n; i++) {
      j = keys[i].row;
      units[j] = j;
      if (i && !strcmp(keys[i - 1].key, keys[i].key)) {
         int previous = keys[i - 1].row;
         if (assignment[j] != assignment[previous]) {
            cca_ridge_error(err, nerr, "unit split across inner folds");
            goto cleanup;
         }
         units[j] = units[previous];
      }
   }
   p->plan = THD_foldplan_from_assignments(p->n, p->nlevels, assignment, (const char *const *)p->levels,
                                           err, nerr);
   if (!p->plan)
      goto cleanup;
   p->train_units = cca_eval_array(p->nlevels, 1, sizeof(int));
   p->test_units = cca_eval_array(p->nlevels, 1, sizeof(int));
   if (!p->train_units || !p->test_units) {
      cca_ridge_error(err, nerr, "cannot allocate inner unit counts");
      goto cleanup;
   }
   for (h = 0; h < p->nlevels; h++) {
      for (i = 0; i < p->n; i++)
         if (units[i] == i) {
            if (assignment[i] == h)
               p->test_units[h]++;
            else
               p->train_units[h]++;
         }
      if (p->train_units[h] < 2 || p->test_units[h] < 2) {
         cca_ridge_error(err, nerr, "need at least two inner training and test units");
         goto cleanup;
      }
   }
   ok = 1;
cleanup:
   free(assignment);
   free(units);
   free(keys);
   return ok;
}
/* Validate parent count/order and resource products before allocating any
   nested records. This path also serves provenance checking without fitting. */
static THD_cca_ridge_nested *cca_ridge_nested_snapshot(const THD_cca_ridge_nested_spec *s, char *err,
                                                       int nerr)
{
   THD_cca_ridge_nested *r = NULL;
   size_t index_budget = 0, trial_budget = 0;
   int f;
   if (!s || s->ncandidate < 1 || !s->grid || !s->inner || s->nparent < 1 ||
       (size_t)s->ncandidate > THD_CCA_TEST_LIMIT / (2 * sizeof(double))) {
      cca_ridge_error(err, nerr, "invalid nested grid/parent controls");
      return NULL;
   }
   r = calloc(1, sizeof(*r));
   if (!r)
      goto allocation_failure;
   r->input = cca_eval_snapshot(&s->outer, err, nerr);
   if (!r->input)
      goto failure;
   if (s->nparent != r->input->plan->nfold) {
      cca_ridge_error(err, nerr, "inner plans must exactly cover outer parents");
      goto failure;
   }
   r->ncandidate = s->ncandidate;
   r->protocol = cca_eval_text(THD_CCA_RIDGE_PROTOCOL);
   r->parent = cca_eval_array(s->nparent, 1, sizeof(*r->parent));
   if (!r->protocol || !r->parent)
      goto allocation_failure;
   if (!cca_ridge_grid(r, s->grid, err, nerr))
      goto failure;
   for (f = 0; f < s->nparent; f++) {
      const THD_cca_ridge_inner_spec *p = &s->inner[f];
      size_t indices, trials;
      if (!p->parent || strcmp(p->parent, r->input->plan->name[f]) ||
          p->n != r->input->plan->ntrain[f] || p->nlevels < 2 || p->nlevels > p->n || !p->row_ids ||
          !p->assignment || !p->levels) {
         cca_ridge_error(err, nerr, "invalid inner parent/order/dimensions");
         goto failure;
      }
      if ((size_t)p->n > THD_CCA_TEST_LIMIT / sizeof(int) / 2 / (size_t)p->nlevels ||
          (size_t)r->ncandidate >
              THD_CCA_TEST_LIMIT / sizeof(THD_cca_ridge_trial) / (size_t)p->nlevels) {
         cca_ridge_error(err, nerr, "nested plan/trial workspace budget exceeded");
         goto failure;
      }
      indices = (size_t)p->n * p->nlevels * 2 * sizeof(int);
      trials = (size_t)r->ncandidate * p->nlevels * sizeof(THD_cca_ridge_trial);
      if (indices > THD_CCA_TEST_LIMIT - index_budget || trials > THD_CCA_TEST_LIMIT - trial_budget) {
         cca_ridge_error(err, nerr, "total nested plan/trial budget exceeded");
         goto failure;
      }
      index_budget += indices;
      trial_budget += trials;
      if (!cca_ridge_inner_bind(r, f, p, err, nerr))
         goto failure;
   }
   return r;
allocation_failure:
   cca_ridge_error(err, nerr, "cannot allocate nested binding");
failure:
   THD_cca_ridge_nested_free(r);
   return NULL;
}
/* Initialize every outcome before fitting, so failures never masquerade as
   zero correlations. Numerical failures retain evidence; orchestration OOM
   aborts the whole result. A failed projection retains its training model. */
static int cca_ridge_trial_run(const THD_cca_evaluation *b, THD_cca_ridge_trial *t, const int *train,
                               int nt, const int *test, int ne, int units, const double *pair, int modes,
                               char *err, int nerr)
{
   float *x = NULL, *y = NULL, *z = NULL;
   int a, ok = 0;
   t->values = cca_eval_array(modes, 1, sizeof(double));
   t->flags = cca_eval_array(modes, 1, sizeof(int));
   if (!t->values || !t->flags)
      goto allocation_failure;
   for (a = 0; a < modes; a++) {
      t->values[a] = NAN;
      t->flags[a] = THD_CCA_EVAL_FAILED;
   }
   if (!pair) {
      t->status = THD_CCA_RIDGE_NO_CANDIDATE;
      snprintf(t->error, sizeof(t->error), "no eligible candidate");
      return 1;
   }
   x = cca_eval_gather(b->x, b->p, train, nt);
   y = cca_eval_gather(b->y, b->q, train, nt);
   if (b->nz)
      z = cca_eval_gather(b->z, b->nz, train, nt);
   if (!x || !y || (b->nz && !z))
      goto allocation_failure;
   t->fit = THD_cca_ridge_fit(x, y, z, nt, b->p, b->q, b->nz, b->px, b->py, pair[0], pair[1],
                              b->rank_tol, t->error, sizeof(t->error));
   free(x);
   free(y);
   free(z);
   x = y = z = NULL;
   if (!t->fit) {
      t->status = THD_CCA_EVAL_FIT_FAILED;
      return 1;
   }
   x = cca_eval_gather(b->x, b->p, test, ne);
   y = cca_eval_gather(b->y, b->q, test, ne);
   if (b->nz)
      z = cca_eval_gather(b->z, b->nz, test, ne);
   t->xs = cca_eval_array(ne, t->fit->k, sizeof(double));
   t->ys = cca_eval_array(ne, t->fit->k, sizeof(double));
   if (!x || !y || (b->nz && !z) || !t->xs || !t->ys)
      goto allocation_failure;
   if (!THD_cca_ridge_project(t->fit, 0, x, ne, b->p, z, b->nz, t->xs, t->error, sizeof(t->error)) ||
       !THD_cca_ridge_project(t->fit, 1, y, ne, b->q, z, b->nz, t->ys, t->error, sizeof(t->error)) ||
       !THD_cca_ridge_metrics(t->fit, t->xs, t->ys, ne, units, modes, t->values, t->flags, t->error,
                              sizeof(t->error))) {
      t->status = THD_CCA_EVAL_PROJECT_FAILED;
      free(t->xs);
      free(t->ys);
      t->xs = t->ys = NULL;
      for (a = 0; a < modes; a++) {
         t->values[a] = NAN;
         t->flags[a] = THD_CCA_EVAL_FAILED;
      }
   }
   ok = 1;
   goto cleanup;
allocation_failure:
   cca_ridge_error(err, nerr, "cannot allocate nested trial workspace");
cleanup:
   free(x);
   free(y);
   free(z);
   return ok;
}
THD_cca_ridge_nested *THD_cca_ridge_nested_evaluate(const THD_cca_ridge_nested_spec *s, char *err,
                                                    int nerr)
{
   THD_cca_ridge_nested *r = cca_ridge_nested_snapshot(s, err, nerr);
   THD_cca_evaluation *b;
   int f, c, h, i, *train = NULL, *test = NULL;
   double *selection = NULL;
   if (!r)
      return NULL;
   b = r->input;
   r->values = cca_eval_array(b->plan->nfold, b->modes, sizeof(double));
   r->flags = cca_eval_array(b->plan->nfold, b->modes, sizeof(int));
   r->mean = cca_eval_array(b->modes, 1, sizeof(double));
   r->count = cca_eval_array(b->modes, 1, sizeof(int));
   train = cca_eval_array(b->n, 1, sizeof(int));
   test = cca_eval_array(b->n, 1, sizeof(int));
   if (!r->values || !r->flags || !r->mean || !r->count || !train || !test)
      goto allocation_failure;
   for (f = 0; f < b->plan->nfold; f++) {
      THD_cca_ridge_parent *p = &r->parent[f];
      p->trial = cca_eval_array(r->ncandidate, p->nlevels, sizeof(*p->trial));
      p->selection_mean = cca_eval_array(r->ncandidate, 1, sizeof(double));
      p->selection_count = cca_eval_array(r->ncandidate, 1, sizeof(int));
      selection = cca_eval_array(r->ncandidate, p->nlevels, sizeof(double));
      if (!p->trial || !p->selection_mean || !p->selection_count || !selection)
         goto allocation_failure;
      for (c = 0; c < r->ncandidate; c++)
         for (h = 0; h < p->nlevels; h++) {
            THD_cca_ridge_trial *t = &p->trial[(size_t)c * p->nlevels + h];
            int nt = p->plan->ntrain[h], ne = p->plan->ntest[h];
            for (i = 0; i < nt; i++)
               train[i] = b->plan->train[f][p->plan->train[h][i]];
            for (i = 0; i < ne; i++)
               test[i] = b->plan->train[f][p->plan->test[h][i]];
            if (!cca_ridge_trial_run(b, t, train, nt, test, ne, p->test_units[h],
                                     r->grid + 2 * (size_t)c, 1, err, nerr))
               goto failure;
            selection[(size_t)c * p->nlevels + h] = t->values[0];
         }
      if (!THD_cca_ridge_select(selection, r->ncandidate, p->nlevels, p->selection_mean,
                                p->selection_count, &p->selected, err, nerr))
         goto failure;
      free(selection);
      selection = NULL;
      if (!cca_ridge_trial_run(b, &p->outer, b->plan->train[f], b->plan->ntrain[f], b->plan->test[f],
                               b->plan->ntest[f], b->fold[f].test_units,
                               p->selected < 0 ? NULL : r->grid + 2 * (size_t)p->selected, b->modes, err,
                               nerr))
         goto failure;
      memcpy(r->values + (size_t)f * b->modes, p->outer.values, (size_t)b->modes * sizeof(double));
      memcpy(r->flags + (size_t)f * b->modes, p->outer.flags, (size_t)b->modes * sizeof(int));
   }
   if (!THD_cca_score_aggregate(r->values, b->plan->nfold, b->modes, r->mean, r->count, err, nerr))
      goto failure;
   free(train);
   free(test);
   return r;
allocation_failure:
   cca_ridge_error(err, nerr, "cannot allocate nested evaluation workspace");
failure:
   free(train);
   free(test);
   free(selection);
   THD_cca_ridge_nested_free(r);
   return NULL;
}
int THD_cca_ridge_nested_check(const THD_cca_ridge_nested *r, const THD_cca_ridge_nested_spec *s,
                               char *err, int nerr)
{
   THD_cca_ridge_nested *t;
   int f, same;
   if (!r || !r->input)
      return cca_ridge_error(err, nerr, "missing nested result");
   t = cca_ridge_nested_snapshot(s, err, nerr);
   if (!t)
      return 0;
   same = r->ncandidate == t->ncandidate && !strcmp(r->protocol, t->protocol) &&
          cca_eval_same_snapshot(r->input, t->input);
   if (same)
      same = !memcmp(r->grid, t->grid, (size_t)r->ncandidate * 2 * sizeof(double));
   for (f = 0; same && f < r->input->plan->nfold; f++) {
      const THD_cca_ridge_parent *a = &r->parent[f], *b = &t->parent[f];
      same = a->n == b->n && a->nlevels == b->nlevels && !strcmp(a->parent, b->parent) &&
             cca_eval_same_labels(a->row_ids, b->row_ids, a->n) &&
             cca_eval_same_labels(a->assignment, b->assignment, a->n) &&
             cca_eval_same_labels(a->levels, b->levels, a->nlevels);
   }
   THD_cca_ridge_nested_free(t);
   return same ? 1 : cca_ridge_error(err, nerr, "nested provenance binding differs");
}
/* One row/schema validator serves inner validation and selected outer tests.
   The requested model is explicit; input labels cannot silently select it. */
int THD_cca_ridge_nested_project(const THD_cca_ridge_nested *r, int f, int c, int h, int block,
                                 const THD_cca_labeled_matrix *v, const THD_cca_labeled_matrix *z,
                                 double *scores, char *err, int nerr)
{
   const THD_cca_evaluation *b;
   const THD_cca_ridge *fit;
   const int *rows, *parent = NULL;
   int n, i, j, pass;
   if (!r || !(b = r->input) || !b->plan || f < 0 || f >= b->plan->nfold || !v || !scores ||
       (block != 0 && block != 1) || (!!z != (b->nz > 0)))
      return cca_ridge_error(err, nerr, "invalid nested bound projection request");
   if (c == -1 && h == -1) {
      fit = r->parent[f].outer.fit;
      rows = b->plan->test[f];
      n = b->plan->ntest[f];
   } else {
      const THD_cca_ridge_parent *p = &r->parent[f];
      if (c < 0 || c >= r->ncandidate || h < 0 || h >= p->nlevels)
         return cca_ridge_error(err, nerr, "invalid bound candidate/inner fold");
      fit = p->trial[(size_t)c * p->nlevels + h].fit;
      rows = p->plan->test[h];
      n = p->plan->ntest[h];
      parent = b->plan->train[f];
   }
   if (!fit)
      return cca_ridge_error(err, nerr, "requested trial has no fitted model");
   for (pass = 0; pass < 1 + (b->nz > 0); pass++) {
      const THD_cca_labeled_matrix *a = pass ? z : v;
      int p = pass ? b->nz : (block ? b->q : b->p);
      char **names = pass ? b->znames : (block ? b->ynames : b->xnames);
      if (a->n != n || a->p != p || !a->values || !a->row_ids || !a->names)
         return cca_ridge_error(err, nerr, "bound projection dimensions/schema differ");
      for (j = 0; j < p; j++)
         if (!a->names[j] || strcmp(a->names[j], names[j]))
            return cca_ridge_error(err, nerr, "bound projection schema order differs");
      for (i = 0; i < n; i++)
         if (!a->row_ids[i] || strcmp(a->row_ids[i], b->sample[parent ? parent[rows[i]] : rows[i]]))
            return cca_ridge_error(err, nerr, "bound projection row/parent order differs");
   }
   return THD_cca_ridge_project(fit, block, v->values, n, v->p, z ? z->values : NULL, b->nz, scores, err,
                                nerr);
}

/* Deterministic C2 JSON: flattened row-major arrays and zero-based row/voxel
   identities. Undefined metrics/loadings are null; flags retain their reason. */
static void cca_eval_json_integers(FILE *fp, const char *name, const int *v, int n)
{
   int i;
   fprintf(fp, "\"%s\":[", name);
   for (i = 0; i < n; i++)
      fprintf(fp, "%s%d", i ? "," : "", v[i]);
   fputc(']', fp);
}
static void cca_eval_json_doubles(FILE *fp, const char *name, const double *v, size_t n)
{
   fprintf(fp, "\"%s\":", name);
   THD_mva_json_doubles(fp, v, n);
}
static void cca_eval_json_labels(FILE *fp, const char *name, char **v, int n)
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
/* Record the complete frozen training transform, including undefined loadings. */
static void cca_eval_json_model(FILE *fp, const THD_cca_train *t)
{
   int b;
   const THD_cca_model *m;
   if (!t) {
      fputs("null", fp);
      return;
   }
   m = t->model;
   fprintf(fp,
           "{\"n\":%d,\"nz\":%d,\"df\":%d,\"nuisance_rank\":%d,\"k\":%d,\"forced\":%d,"
           "\"px\":%d,\"py\":%d,\"rank_tol\":%.17g,",
           t->n, t->nz, t->df, t->nuisance_rank, m->k, m->forced, m->pca_x, m->pca_y, m->rank_tol);
   fprintf(fp,
           "\"model_n\":%d,\"p\":%d,\"q\":%d,\"rx\":%d,\"ry\":%d,"
           "\"residual\":%d,\"model_df\":%d,",
           m->n, m->p, m->q, m->rx, m->ry, m->residual, m->df);
   cca_eval_json_doubles(fp, "rho", m->rho, m->k);
   fputc(',', fp);
   cca_eval_json_integers(fp, "flags", m->flags, m->k);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "zmean", t->zmean, t->nz);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "zscale", t->zscale, t->nz);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "design_projector", t->design_projector, (size_t)(t->nz + 1) * (t->nz + 1));
   for (b = 0; b < 2; b++) {
      const THD_cca_transform *v = b ? &t->y : &t->x;
      int j;
      fprintf(fp, ",\"%s\":{\"rank\":%d,\"retained\":%d,", b ? "y" : "x", b ? m->rank_y : m->rank_x,
              v->retained);
      fprintf(fp, "\"p\":%d,\"nsingular\":%d,", v->p, v->nsingular);
      cca_eval_json_doubles(fp, "mean", v->mean, v->p);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "beta", v->beta, (size_t)(t->nz + 1) * v->p);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "singular", v->singular, v->nsingular);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "pca", v->pca, (size_t)v->p * v->retained);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "weight", b ? m->yweight : m->xweight, (size_t)v->p * m->k);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "loading", b ? m->yloading : m->xloading, (size_t)v->p * m->k);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "sd", b ? m->ysd : m->xsd, v->p);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "residual_mean", b ? m->ymean : m->xmean, v->p);
      fputs(",\"excluded\":[", fp);
      for (j = 0; j < v->p; j++)
         fprintf(fp, "%s%d", j ? "," : "", v->excluded[j]);
      fputs("]}", fp);
   }
   fputc('}', fp);
}

/* Inputs are finite float32 values; print their exact double promotion so replay
   binds the actual analysis values, including image scaling and voxel selection. */
static void cca_eval_json_floats(FILE *fp, const char *name, const float *v, size_t n)
{
   size_t i;
   fprintf(fp, "\"%s\":[", name);
   for (i = 0; i < n; i++)
      fprintf(fp, "%s%.17g", i ? "," : "", (double)v[i]);
   fputc(']', fp);
}
int THD_cca_evaluation_write(const THD_cca_evaluation *r, FILE *fp, char *err, int nerr)
{
   int f;
   if (!r || !fp || !r->plan || !r->fold)
      return cca_eval_error(err, nerr, "invalid serialized evaluation");
   fprintf(fp, "{\"format\":\"3dCCA_EVALUATION\",\"version\":1,\"protocol\":");
   THD_mva_json_string(fp, r->protocol);
   fprintf(fp,
           ",\"n\":%d,\"p\":%d,\"q\":%d,\"nz\":%d,\"fixed\":%d,\"px\":%d,\"py\":%d,"
           "\"modes\":%d,\"rank_tol\":%.17g,\"nfold\":%d,\"unit_column\":",
           r->n, r->p, r->q, r->nz, r->fixed, r->px, r->py, r->modes, r->rank_tol, r->plan->nfold);
   THD_mva_json_string(fp, r->unit_column);
   fputs(",\"fold_column\":", fp);
   THD_mva_json_string(fp, r->fold_column);
   fputs(",\"metric\":\"signed_heldout_score_pearson\",\"aggregation\":\"equal_fold_complete_coverage\"",
         fp);
#define LABELS(field, n)                                                                                \
   fputc(',', fp);                                                                                      \
   cca_eval_json_labels(fp, #field, r->field, n)
#define INTS(field, n)                                                                                  \
   fputc(',', fp);                                                                                      \
   cca_eval_json_integers(fp, #field, r->field, n)
#define DOUBLES(field, n)                                                                               \
   fputc(',', fp);                                                                                      \
   cca_eval_json_doubles(fp, #field, r->field, n)
   LABELS(sample, r->n);
   LABELS(subject, r->n);
   LABELS(source, r->n);
   LABELS(unit, r->n);
   LABELS(assignment, r->n);
   LABELS(levels, r->nlevels);
   LABELS(xnames, r->p);
   LABELS(ynames, r->q);
   LABELS(znames, r->nz);
   INTS(table_row, r->n);
   INTS(brick, r->n);
   INTS(shape, 3 * r->n);
   DOUBLES(affine, (size_t)12 * r->n);
   fputc(',', fp);
   cca_eval_json_floats(fp, "x", r->x, (size_t)r->n * r->p);
   fputc(',', fp);
   cca_eval_json_floats(fp, "y", r->y, (size_t)r->n * r->q);
   fputc(',', fp);
   cca_eval_json_floats(fp, "z", r->z, (size_t)r->n * r->nz);
   DOUBLES(mean, r->modes);
   INTS(count, r->modes);
#undef LABELS
#undef INTS
#undef DOUBLES
   fputs(",\"folds\":[", fp);
   for (f = 0; f < r->plan->nfold; f++) {
      const THD_cca_eval_fold *v = &r->fold[f];
      int ne = r->plan->ntest[f];
      if (f)
         fputc(',', fp);
      fputs("{\"name\":", fp);
      THD_mva_json_string(fp, r->plan->name[f]);
      fprintf(fp, ",\"train_units\":%d,\"test_units\":%d,\"status\":%d,\"error\":", v->train_units,
              v->test_units, v->status);
      THD_mva_json_string(fp, v->error);
      fputc(',', fp);
      cca_eval_json_integers(fp, "train", r->plan->train[f], r->plan->ntrain[f]);
      fputc(',', fp);
      cca_eval_json_integers(fp, "test", r->plan->test[f], ne);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "values", r->values + (size_t)f * r->modes, r->modes);
      fputc(',', fp);
      cca_eval_json_integers(fp, "flags", r->flags + (size_t)f * r->modes, r->modes);
      fputs(",\"model\":", fp);
      cca_eval_json_model(fp, v->fit);
      if (!v->status) {
         fputc(',', fp);
         cca_eval_json_doubles(fp, "xs", v->xs, (size_t)ne * v->fit->model->k);
         fputc(',', fp);
         cca_eval_json_doubles(fp, "ys", v->ys, (size_t)ne * v->fit->model->k);
      } else
         fputs(",\"xs\":null,\"ys\":null", fp);
      fputc('}', fp);
   }
   fputs("]}\n", fp);
   return !ferror(fp) || cca_eval_error(err, nerr, "cannot write serialized evaluation");
}

/* Regenerate into a temporary stream, then compare bounded chunks through EOF.
   Never deserialize executable model state or allocate using untrusted sizes.
   Strict equality intentionally rejects even harmless cross-build roundoff. */
int THD_cca_evaluation_replay(const THD_cca_evaluation *r, FILE *fp, char *err, int nerr)
{
   FILE *expected;
   unsigned char a[8192], b[8192];
   size_t n, m;
   int ok = 0;
   if (!fp || !(expected = tmpfile()))
      return cca_eval_error(err, nerr, "cannot open replay or temporary verification stream");
   if (!THD_cca_evaluation_write(r, expected, err, nerr) || fflush(expected) ||
       fseek(expected, 0, SEEK_SET)) {
      fclose(expected);
      return cca_eval_error(err, nerr, "cannot generate replay verification stream");
   }
   do {
      n = fread(a, 1, sizeof(a), expected);
      m = fread(b, 1, sizeof(b), fp);
      if (n != m || memcmp(a, b, n))
         break;
      if (n < sizeof(a)) {
         ok = !ferror(expected) && !ferror(fp);
         break;
      }
   } while (1);
   if (fclose(expected))
      ok = 0;
   return ok || cca_eval_error(
                    err, nerr,
                    "evaluation replay mismatch: format, inputs, provenance or computed state changed");
}

/* Complete frozen ridge state, separate from classical C2 serialization. */
static void cca_ridge_json_model(FILE *fp, const THD_cca_ridge *f)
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
   cca_eval_json_doubles(fp, "training_correlations", f->training_correlations, f->k);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "xscore_sd", f->xscore_sd, f->k);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "yscore_sd", f->yscore_sd, f->k);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "zmean", f->zmean, f->nz);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "zscale", f->zscale, f->nz);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "design_projector", f->design_projector, (size_t)(f->nz + 1) * (f->nz + 1));
   fputc(',', fp);
   cca_eval_json_doubles(fp, "objective_roots", f->objective_roots, f->k);
   fprintf(fp, ",\"flags\":[");
   for (j = 0; j < f->k; j++)
      fprintf(fp, "%s%d", j ? "," : "", f->flags[j]);
   fputc(']', fp);
   for (block = 0; block < 2; block++) {
      const THD_cca_transform *t = block ? &f->y : &f->x;
      fprintf(fp, ",\"%s\":{\"p\":%d,\"rank\":%d,\"retained\":%d,\"nsingular\":%d,", block ? "y" : "x",
              t->p, block ? f->rank_y : f->rank_x, t->retained, t->nsingular);
      cca_eval_json_doubles(fp, "mean", t->mean, t->p);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "beta", t->beta, (size_t)(f->nz + 1) * t->p);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "singular", t->singular, t->nsingular);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "pca", t->pca, (size_t)t->p * t->retained);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "weight", block ? f->yweight : f->xweight, (size_t)t->p * f->k);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "loading", block ? f->yloading : f->xloading, (size_t)t->p * f->k);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "sd", block ? f->ysd : f->xsd, t->p);
      fprintf(fp, ",\"excluded\":[");
      for (j = 0; j < t->p; j++)
         fprintf(fp, "%s%d", j ? "," : "", t->excluded[j]);
      fprintf(fp, "]}");
   }
   fputc('}', fp);
}

/* Emit global row identities even for parent-local inner folds. */
static void cca_ridge_json_rows(FILE *fp, const char *name, const int *rows, int n, const int *parent)
{
   int i;
   fprintf(fp, "\"%s\":[", name);
   for (i = 0; i < n; i++)
      fprintf(fp, "%s%d", i ? "," : "", parent ? parent[rows[i]] : rows[i]);
   fputc(']', fp);
}
/* Failed projections retain the fitted model; failed scores are never exported. */
static void cca_ridge_json_trial(FILE *fp, const THD_cca_ridge_trial *t, const THD_foldplan *plan, int f,
                                 int modes, const int *parent)
{
   int ne = plan->ntest[f];
   fprintf(fp, "{\"status\":%d,\"error\":", t->status);
   THD_mva_json_string(fp, t->error);
   fputc(',', fp);
   cca_ridge_json_rows(fp, "train", plan->train[f], plan->ntrain[f], parent);
   fputc(',', fp);
   cca_ridge_json_rows(fp, "test", plan->test[f], ne, parent);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "values", t->values, modes);
   fputc(',', fp);
   cca_eval_json_integers(fp, "flags", t->flags, modes);
   fputs(",\"model\":", fp);
   cca_ridge_json_model(fp, t->fit);
   if (!t->status) {
      fputc(',', fp);
      cca_eval_json_doubles(fp, "xs", t->xs, (size_t)ne * t->fit->k);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "ys", t->ys, (size_t)ne * t->fit->k);
   } else
      fputs(",\"xs\":null,\"ys\":null", fp);
   fputc('}', fp);
}

/* Deterministic versioned nested evaluation, including inputs and every trial. */
int THD_cca_ridge_nested_write(const THD_cca_ridge_nested *v, FILE *fp, char *err, int nerr)
{
   int f, c, h;
   const THD_cca_evaluation *r = v ? v->input : NULL;
   if (!r || !fp || !r->plan || !v->parent)
      return cca_eval_error(err, nerr, "invalid serialized evaluation");
   fprintf(fp, "{\"format\":\"3dCCA_RIDGE_NESTED\",\"version\":1,\"protocol\":");
   THD_mva_json_string(fp, v->protocol);
   fprintf(fp,
           ",\"n\":%d,\"p\":%d,\"q\":%d,\"nz\":%d,\"fixed\":%d,\"px\":%d,\"py\":%d,"
           "\"modes\":%d,\"rank_tol\":%.17g,\"nfold\":%d,\"unit_column\":",
           r->n, r->p, r->q, r->nz, r->fixed, r->px, r->py, r->modes, r->rank_tol, r->plan->nfold);
   THD_mva_json_string(fp, r->unit_column);
   fputs(",\"fold_column\":", fp);
   THD_mva_json_string(fp, r->fold_column);
   fputs(",\"metric\":\"signed_heldout_score_pearson\",\"aggregation\":\"equal_fold_complete_coverage\"",
         fp);
#define LABELS(field, n)                                                                                \
   fputc(',', fp);                                                                                      \
   cca_eval_json_labels(fp, #field, r->field, n)
#define INTS(field, n)                                                                                  \
   fputc(',', fp);                                                                                      \
   cca_eval_json_integers(fp, #field, r->field, n)
#define DOUBLES(field, n)                                                                               \
   fputc(',', fp);                                                                                      \
   cca_eval_json_doubles(fp, #field, r->field, n)
   LABELS(sample, r->n);
   LABELS(subject, r->n);
   LABELS(source, r->n);
   LABELS(unit, r->n);
   LABELS(assignment, r->n);
   LABELS(levels, r->nlevels);
   LABELS(xnames, r->p);
   LABELS(ynames, r->q);
   LABELS(znames, r->nz);
   INTS(table_row, r->n);
   INTS(brick, r->n);
   INTS(shape, 3 * r->n);
   DOUBLES(affine, (size_t)12 * r->n);
   fputc(',', fp);
   cca_eval_json_floats(fp, "x", r->x, (size_t)r->n * r->p);
   fputc(',', fp);
   cca_eval_json_floats(fp, "y", r->y, (size_t)r->n * r->q);
   fputc(',', fp);
   cca_eval_json_floats(fp, "z", r->z, (size_t)r->n * r->nz);
#undef LABELS
#undef INTS
#undef DOUBLES
   fprintf(fp,
           ",\"selection\":\"signed_leading_mode_equal_inner_fold\",\"selection_tolerance\":%.17g,"
           "\"ncandidate\":%d,",
           THD_CCA_RIDGE_SELECTION_TOL, v->ncandidate);
   cca_eval_json_doubles(fp, "grid", v->grid, (size_t)2 * v->ncandidate);
   fputc(',', fp);
   cca_eval_json_doubles(fp, "mean", v->mean, r->modes);
   fputc(',', fp);
   cca_eval_json_integers(fp, "count", v->count, r->modes);
   fputs(",\"parents\":[", fp);
   for (f = 0; f < r->plan->nfold; f++) {
      const THD_cca_ridge_parent *p = &v->parent[f];
      if (f)
         fputc(',', fp);
      fputs("{\"name\":", fp);
      THD_mva_json_string(fp, p->parent);
      fputc(',', fp);
      cca_eval_json_labels(fp, "row_ids", p->row_ids, p->n);
      fputc(',', fp);
      cca_eval_json_labels(fp, "assignment", p->assignment, p->n);
      fputc(',', fp);
      cca_eval_json_labels(fp, "levels", p->levels, p->nlevels);
      fputc(',', fp);
      cca_eval_json_integers(fp, "train_units", p->train_units, p->nlevels);
      fputc(',', fp);
      cca_eval_json_integers(fp, "test_units", p->test_units, p->nlevels);
      fputc(',', fp);
      cca_eval_json_doubles(fp, "selection_mean", p->selection_mean, v->ncandidate);
      fputc(',', fp);
      cca_eval_json_integers(fp, "selection_count", p->selection_count, v->ncandidate);
      fprintf(fp, ",\"selected\":%d,\"outer_train_units\":%d,\"outer_test_units\":%d,\"inner\":[",
              p->selected, r->fold[f].train_units, r->fold[f].test_units);
      for (c = 0; c < v->ncandidate; c++) {
         if (c)
            fputc(',', fp);
         fputc('[', fp);
         for (h = 0; h < p->nlevels; h++) {
            if (h)
               fputc(',', fp);
            cca_ridge_json_trial(fp, &p->trial[(size_t)c * p->nlevels + h], p->plan, h, 1,
                                 r->plan->train[f]);
         }
         fputc(']', fp);
      }
      fputs("],\"outer\":", fp);
      cca_ridge_json_trial(fp, &p->outer, r->plan, f, r->modes, NULL);
      fputc('}', fp);
   }
   fputs("]}\n", fp);
   return !ferror(fp) || cca_eval_error(err, nerr, "cannot write serialized ridge evaluation");
}

/* Regenerate into a temporary stream, then compare bounded chunks through EOF.
   Never deserialize executable model state or allocate using untrusted sizes.
   Strict equality intentionally rejects even harmless cross-build roundoff. */
int THD_cca_ridge_nested_replay(const THD_cca_ridge_nested *r, FILE *fp, char *err, int nerr)
{
   FILE *expected;
   unsigned char a[8192], b[8192];
   size_t n, m;
   int ok = 0;
   if (!fp || !(expected = tmpfile()))
      return cca_eval_error(err, nerr, "cannot open replay or temporary verification stream");
   if (!THD_cca_ridge_nested_write(r, expected, err, nerr) || fflush(expected) ||
       fseek(expected, 0, SEEK_SET)) {
      fclose(expected);
      return cca_eval_error(err, nerr, "cannot generate replay verification stream");
   }
   do {
      n = fread(a, 1, sizeof(a), expected);
      m = fread(b, 1, sizeof(b), fp);
      if (n != m || memcmp(a, b, n))
         break;
      if (n < sizeof(a)) {
         ok = !ferror(expected) && !ferror(fp);
         break;
      }
   } while (1);
   if (fclose(expected))
      ok = 0;
   return ok ||
          cca_eval_error(
              err, nerr,
              "ridge evaluation replay mismatch: format, inputs, provenance or computed state changed");
}
