/* Developer calibration adapter: read one synthetic matrix/design from stdin,
   evaluate production generation/mapping/fitting/inference, emit counts/p-values.
   Optional --dump emits every explicit row mapping and both null statistics for
   independent oracle checks. No dataset I/O or alternative numerical estimator.
   Input: mode norm nsubject ngroup ncondition p q draws seed; group per subject;
   row-major float X then Y (behavior only). Rows are subject-major. */
#include "thd_pls.h"
#include "thd_cca.h"
#include "thd_permute.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* CCA adapter uses the production fitter/test and AFNI permutation generator.
   Input: n p q pca_x pca_y draws seed exact; X then Y; --cca-replay instead
   reads 'draws' identity-inclusive maps after Y. --cca-dump prints every map. */
static int cca_calibration(const char *option)
{
   int n, p, q, px, py, b, seed, exact, i, j, ok = 0, *blocks = NULL, *rows = NULL;
   float *x = NULL, *y = NULL, *z = NULL;
   THD_cca_partial *partial = NULL;
   THD_cca_cluster *cluster = NULL;
   double *cluster_design = NULL;
   int *dropped = NULL;
   int clustered = strstr(option, "cluster") != NULL, ng = 0, members = 0, nc = 0, ndropped = 0;
   int adjusted = strstr(option, "partial") != NULL, nz = 0, nm;
   int replay = strstr(option, "replay") != NULL;
   int dump = strstr(option, "dump") != NULL || replay;
   char err[512] = "invalid CCA calibration input";
   PERM_scheme *scheme = NULL;
   PERM_set *set = NULL;
   THD_cca_null *r = NULL;
   if (scanf("%d%d%d%d%d%d%d%d", &n, &p, &q, &px, &py, &b, &seed, &exact) != 8 || n < 2 ||
       n > 1000 || p < 1 || p > 1000 || q < 1 || q > 1000 || px < 0 || py < 0 || b < 1 ||
       b > 200000 || seed < 0 || (exact != 0 && exact != 1))
      goto cleanup;
   x = calloc((size_t)n * p, sizeof(float));
   y = calloc((size_t)n * q, sizeof(float));
   if (!x || !y)
      goto cleanup;
   for (i = 0; i < n * p; i++)
      if (scanf("%f", x + i) != 1)
         goto cleanup;
   for (i = 0; i < n * q; i++)
      if (scanf("%f", y + i) != 1)
         goto cleanup;
   nm = n;
   /* Developer-only cluster protocol: after X/Y, read G m nc ndropped,
      row-major double C (including intercept), then zero-based dropped clusters. */
   if (clustered) {
      if (scanf("%d%d%d%d", &ng, &members, &nc, &ndropped) != 4 || ng < 2 || ng > n ||
          members < 1 || members > n || ng * members != n || nc < 0 || nc > ng-2 ||
          (ndropped != 0 && ndropped != nc))
         goto cleanup;
      if (nc) {
         cluster_design = calloc((size_t)ng * nc, sizeof(double));
         if (!cluster_design)
            goto cleanup;
         for (i = 0; i < ng * nc; i++)
            if (scanf("%lf", cluster_design + i) != 1)
               goto cleanup;
      }
      if (ndropped) {
         dropped = calloc(ndropped, sizeof(int));
         if (!dropped)
            goto cleanup;
         for (i = 0; i < ndropped; i++)
            if (scanf("%d", dropped + i) != 1)
               goto cleanup;
      }
      cluster = THD_cca_cluster_fit(x, y, cluster_design, ng, members, p, q, nc,
                                    dropped, ndropped, px, py, THD_CCA_RANK_TOL, err, sizeof(err));
      if (!cluster)
         goto cleanup;
      partial = cluster->partial; /* borrowed only; cluster owns it */
      nm = cluster->effective_clusters * members;
   }
   if (adjusted) {
      if (scanf("%d", &nz) != 1 || nz < 1 || nz > 1000)
         goto cleanup;
      z = calloc((size_t)n * nz, sizeof(float));
      if (!z)
         goto cleanup;
      for (i = 0; i < n * nz; i++)
         if (scanf("%f", z + i) != 1)
            goto cleanup;
      partial =
          THD_cca_partial_fit(x, y, z, n, p, q, nz, px, py, THD_PLS_RANK_TOL, err, sizeof(err));
      if (!partial)
         goto cleanup;
      nm = partial->d;
   }
   if (replay) {
      rows = calloc((size_t)b * nm, sizeof(int));
      if (!rows)
         goto cleanup;
      for (i = 0; i < b * nm; i++)
         if (scanf("%d", rows + i) != 1)
            goto cleanup;
   } else {
      blocks = calloc(nm, sizeof(int));
      scheme = THD_perm_scheme_new(nm);
      if (blocks && clustered)
         for (i = 0; i < nm; i++)
            blocks[i] = i / members;
      if (!blocks || !scheme || !THD_perm_scheme_set_blocks(scheme, blocks))
         goto cleanup;
      scheme->exchange = PERM_EE;
      scheme->blockmode = clustered ? PERM_WHOLE_BLOCK : PERM_WITHIN_BLOCK;
      scheme->exact = exact;
      scheme->nperm = b + 1;
      scheme->seed = seed;
      if (exact && (THD_perm_group_size(scheme) < 1 || THD_perm_group_size(scheme) > 200000))
         goto cleanup;
      set = THD_perm_set_build(scheme);
      if (!set)
         goto cleanup;
      b = set->nperm;
      exact = set->is_exact;
   }
   r = clustered ? THD_cca_cluster_test(cluster, b, replay ? rows : set->perm, exact, err, sizeof(err))
       : adjusted
           ? THD_cca_partial_test(partial, b, replay ? rows : set->perm, exact, err, sizeof(err))
           : THD_cca_permutation_test(x, y, n, p, q, px, py, THD_PLS_RANK_TOL, b,
                                      replay ? rows : set->perm, exact, err, sizeof(err));
   if (!r)
      goto cleanup;
   printf("%d %d %d %d %d\n", r->k, r->nperm, r->is_exact, r->rx, r->ry);
   for (i = 0; i < r->k; i++)
      printf("%s%.17g", i ? " " : "", r->rho[i]);
   putchar('\n');
   for (i = 0; i < r->k; i++)
      printf("%s%d", i ? " " : "", r->mode_flags[i]);
   putchar('\n');
   for (i = 0; i < r->k; i++)
      printf("%s%d", i ? " " : "", r->test_flags[i]);
   putchar('\n');
   for (i = 0; i < r->k; i++)
      printf("%s%d", i ? " " : "", r->count[i]);
   putchar('\n');
   for (i = 0; i < r->k; i++)
      printf("%s%.17g", i ? " " : "", r->p[i]);
   putchar('\n');
   for (i = 0; i < r->k; i++)
      printf("%s%.17g", i ? " " : "", r->p_fwer[i]);
   putchar('\n');
   if (dump)
      for (i = 0; i < r->nperm; i++) {
         for (j = 0; j < r->k; j++)
            printf("%s%.17g", j ? " " : "", r->statistics[(size_t)i * r->k + j]);
         for (j = 0; j < nm; j++)
            printf(" %d", (replay ? rows : set->perm)[(size_t)i * nm + j]);
         putchar('\n');
      }
   if (dump && partial) {
      THD_cca_model *m = partial->model;
      double *xs = calloc((size_t)n * m->k, sizeof(double));
      double *ys = calloc((size_t)n * m->k, sizeof(double));
      const double *arrays[] = {partial->basis, partial->x,  partial->y, m->xweight, m->yweight,
                                m->xloading,    m->yloading, xs,         ys};
      int lengths[] = {n * nm,   nm * p,   nm * q,   p * m->k, q * m->k,
                       p * m->k, q * m->k, n * m->k, n * m->k};
      if (!xs || !ys || !THD_cca_partial_scores(partial, xs, ys, err, sizeof(err))) {
         free(xs);
         free(ys);
         goto cleanup;
      }
      printf("partial %d %d %d %d\n", n, nz, partial->nuisance_rank, nm);
      for (j = 0; j < 9; j++) {
         for (i = 0; i < lengths[j]; i++)
            printf("%s%.17g", i ? " " : "", arrays[j][i]);
         putchar('\n');
      }
      free(xs);
      free(ys);
   }
   if (dump && cluster) {
      printf("clusters %d %d %d %d\n", ng, members, nc, cluster->effective_clusters);
      for (i = 0; i < nc; i++)
         printf("%s%d", i ? " " : "", cluster->dropped[i]);
      putchar('\n');
   }
   ok = 1;
cleanup:
   if (!ok)
      fprintf(stderr, "CCA calibration driver: %s\n", err);
   if (cluster)
      THD_cca_cluster_free(cluster);
   else
      THD_cca_partial_free(partial);
   free(cluster_design);
   free(dropped);
   free(z);
   THD_cca_null_free(r);
   THD_perm_set_free(set);
   THD_perm_scheme_free(scheme);
   free(blocks);
   free(rows);
   free(x);
   free(y);
   return ok ? 0 : 1;
}
int main(int argc, char **argv)
{
   int mode,norm,ns,ng,nc,p,q,b,seed,n,i,j,ok=0;
   int *sub=NULL,*grp=NULL,*cond=NULL,*rows=NULL;
   float *x=NULL,*y=NULL;
   char err[512]="invalid calibration input";
   THD_pls_design *d=NULL; THD_pls_model *m=NULL; THD_pls_null *r=NULL;
   PERM_scheme *scheme=NULL; PERM_set *set=NULL;
   if (argc==2 && (!strcmp(argv[1],"--cca") || !strcmp(argv[1],"--cca-dump") ||
                   !strcmp(argv[1],"--cca-replay") || !strcmp(argv[1],"--cca-partial") ||
                   !strcmp(argv[1],"--cca-partial-dump") || !strcmp(argv[1],"--cca-partial-replay") ||
                   !strcmp(argv[1],"--cca-cluster") || !strcmp(argv[1],"--cca-cluster-dump") ||
                   !strcmp(argv[1],"--cca-cluster-replay"))) return cca_calibration(argv[1]);
   if (scanf("%d%d%d%d%d%d%d%d%d",&mode,&norm,&ns,&ng,&nc,&p,&q,&b,&seed)!=9 ||
       ns<2 || ns>1000 || ng<1 || ng>ns || nc<1 || nc>10 || p<1 || p>1000 ||
       q<1 || q>100 || b<1 || b>10000 || seed<0) goto cleanup;
   n=ns*nc;
   sub=calloc(n,sizeof(int)); grp=calloc(n,sizeof(int)); cond=calloc(n,sizeof(int));
   x=calloc((size_t)n*p,sizeof(float)); y=calloc((size_t)n*q,sizeof(float));
   rows=calloc((size_t)(b+1)*n,sizeof(int));
   if (!sub || !grp || !cond || !x || !y || !rows) goto cleanup;
   for (i=0;i<ns;i++) {
      int g;
      if (scanf("%d",&g)!=1) goto cleanup;
      for (j=0;j<nc;j++) { sub[i*nc+j]=i; grp[i*nc+j]=g; cond[i*nc+j]=j; }
   }
   for (i=0;i<n*p;i++) if (scanf("%f",x+i)!=1) goto cleanup;
   if (mode==THD_PLS_BEHAVIOR)
      for (i=0;i<n*q;i++) if (scanf("%f",y+i)!=1) goto cleanup;
   d=THD_pls_design_create(n,ns,ng,nc,sub,grp,cond,err,sizeof(err));
   if (!d) goto cleanup;
   m=mode==THD_PLS_TASK ? THD_pls_task_fit(d,x,p,THD_PLS_RANK_TOL,err,sizeof(err)) :
      THD_pls_behavior_fit(d,x,p,y,q,norm,THD_PLS_RANK_TOL,err,sizeof(err));
   if (!m) goto cleanup;
   scheme=THD_perm_scheme_new(mode==THD_PLS_TASK?n:ns);
   if (!scheme || !THD_perm_scheme_set_blocks(scheme,mode==THD_PLS_TASK?d->row_subject:d->subject_group)) goto cleanup;
   scheme->exchange=PERM_EE; scheme->blockmode=PERM_WITHIN_BLOCK;
   scheme->exact=0; scheme->nperm=b+1; scheme->seed=seed;
   set=THD_perm_set_build(scheme);
   /* Scenarios deliberately have groups larger than the Monte Carlo budget. */
   if (!set || set->is_exact || set->nperm!=b+1) goto cleanup;
   if (!THD_pls_permutation_rows(d,mode,set->nperm,set->perm,rows,err,sizeof(err))) goto cleanup;
   r=THD_pls_permutation_test(d,m,x,mode==THD_PLS_TASK?NULL:y,set->nperm,rows,0,err,sizeof(err));
   if (!r) goto cleanup;
   printf("%d %d %.17g %.17g\n",r->count[0],r->count[1],r->p[0],r->p[1]);
   if (argc==2 && !strcmp(argv[1],"--dump"))
      for (i=0;i<set->nperm;i++) {
         printf("%.17g %.17g",r->statistics[2*i],r->statistics[2*i+1]);
         for (j=0;j<n;j++) printf(" %d",rows[(size_t)i*n+j]);
         putchar('\n');
      }
   ok=1;
cleanup:
   if (!ok) fprintf(stderr,"calibration driver: %s\n",err);
   THD_pls_null_free(r); THD_pls_free(m); THD_pls_design_free(d);
   THD_perm_set_free(set); THD_perm_scheme_free(scheme);
   free(sub); free(grp); free(cond); free(rows); free(x); free(y);
   return ok?0:1;
}
