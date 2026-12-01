/* Developer calibration adapter: read one synthetic matrix/design from stdin,
   evaluate production generation/mapping/fitting/inference, emit counts/p-values.
   Optional --dump emits every explicit row mapping and both null statistics for
   independent oracle checks. No dataset I/O or alternative numerical estimator.
   Input: mode norm nsubject ngroup ncondition p q draws seed; group per subject;
   row-major float X then Y (behavior only). Rows are subject-major. */
#include "thd_pls.h"
#include "thd_permute.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
   int mode,norm,ns,ng,nc,p,q,b,seed,n,i,j,ok=0;
   int *sub=NULL,*grp=NULL,*cond=NULL,*rows=NULL;
   float *x=NULL,*y=NULL;
   char err[512]="invalid calibration input";
   THD_pls_design *d=NULL; THD_pls_model *m=NULL; THD_pls_null *r=NULL;
   PERM_scheme *scheme=NULL; PERM_set *set=NULL;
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
