/* Developer-only explicit-index bootstrap oracle adapter. Read mode,norm,
   nrow,nsubject,ngroup,ncondition,p,q,nboot,seed,generate; then row identities
   (subject,group,condition), X, Y for behavior, and source subjects if explicit.
   Output per draw: status, source rows, and (on success) cross matrix/spectrum.
   All dimensions are bounded here; production APIs own numerical validation. */
#include "thd_pls.h"
#include "thd_permute.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
   int mode,norm,n,ns,ng,nc,p,q,nb,seed,generate,i,j,status,ok=0;
   int *sub=NULL,*grp=NULL,*cond=NULL,*units=NULL,*rows=NULL;
   float *x=NULL,*y=NULL;
   THD_pls_design *d=NULL; THD_pls_model *m=NULL,*fit=NULL;
   THD_resample_set *set=NULL; THD_pls_bootstrap *summary=NULL;
   char err[512]="invalid bootstrap audit input";
   if (scanf("%d%d%d%d%d%d%d%d%d%d%d",&mode,&norm,&n,&ns,&ng,&nc,&p,&q,&nb,&seed,&generate)!=11 ||
       n<2 || n>10000 || ns<2 || ns>n || ng<1 || nc<1 || p<1 || p>1000 ||
       q<1 || q>100 || nb<1 || nb>10000 || (mode!=0 && mode!=1)) goto cleanup;
   sub=calloc(n,sizeof(int)); grp=calloc(n,sizeof(int)); cond=calloc(n,sizeof(int));
   x=calloc((size_t)n*p,sizeof(float)); y=calloc((size_t)n*q,sizeof(float));
   units=calloc((size_t)nb*ns,sizeof(int)); rows=calloc((size_t)nb*n,sizeof(int));
   if (!sub || !grp || !cond || !x || !y || !units || !rows) goto cleanup;
   for(i=0;i<n;i++) if(scanf("%d%d%d",sub+i,grp+i,cond+i)!=3) goto cleanup;
   for(i=0;i<n*p;i++) if(scanf("%f",x+i)!=1) goto cleanup;
   if(!mode) for(i=0;i<n*q;i++) if(scanf("%f",y+i)!=1) goto cleanup;
   d=THD_pls_design_create(n,ns,ng,nc,sub,grp,cond,err,sizeof(err)); if(!d) goto cleanup;
   m=mode ? THD_pls_task_fit(d,x,p,THD_PLS_RANK_TOL,err,sizeof(err)) :
      THD_pls_behavior_fit(d,x,p,y,q,norm,THD_PLS_RANK_TOL,err,sizeof(err));
   if(!m) goto cleanup;
   if(generate) {
      set=THD_resample_set_build_stratified(ns,nb,seed,d->subject_group);
      if(!set) goto cleanup;
      for(i=0;i<nb*ns;i++) units[i]=set->index[i];
   } else for(i=0;i<nb*ns;i++) if(scanf("%d",units+i)!=1) goto cleanup;
   if(!THD_pls_bootstrap_rows(d,nb,units,rows,err,sizeof(err))) goto cleanup;
   if(getenv("PLS_AUDIT_NESTED")) {
      int ni,*inner=NULL; size_t count,ix;
      if(scanf("%d",&ni)!=1 || ni<2 || ni>10000 ||
         (size_t)nb*ns>256u*1024u*1024u/sizeof(int)/(size_t)ni) goto cleanup;
      count=(size_t)nb*ni*ns; inner=calloc(count,sizeof(int));
      if(!inner) goto cleanup;
      for(ix=0;ix<count;ix++) if(scanf("%d",inner+ix)!=1) { free(inner); goto cleanup; }
      summary=THD_pls_bootstrap_run_nested(d,m,x,mode?NULL:y,nb,units,ni,inner,
         THD_PLS_ALIGN_GAP_TOL,THD_PLS_ALIGN_MATCH_TOL,err,sizeof(err));
      free(inner); if(!summary) goto cleanup;
      printf("%d %d %d\n",summary->k,summary->u_rows,summary->ninner);
      for(i=0;i<summary->k;i++) printf("%s%d",i?" ":"",summary->u_flags[i]);
      putchar('\n');
      for(i=0;i<summary->k;i++) printf("%s%d",i?" ":"",summary->tail_unresolved[i]);
      putchar('\n');
      for(i=0;i<summary->k;i++) printf("%s%.17g",i?" ":"",summary->calibrated_level[i]);
      putchar('\n');
      for(i=0;i<summary->k;i++) printf("%s%.17g",i?" ":"",summary->u_cosine[i]);
      putchar('\n');
      for(i=0;i<summary->u_rows*summary->k;i++) printf("%s%.17g",i?" ":"",summary->u_low[i]);
      putchar('\n');
      for(i=0;i<summary->u_rows*summary->k;i++) printf("%s%.17g",i?" ":"",summary->u_high[i]);
      putchar('\n');
      for(i=0;i<summary->u_rows*summary->k;i++) printf("%s%d",i?" ":"",summary->u_valid[i]);
      putchar('\n');
      for(i=0;i<nb*4;i++) printf("%s%d",i?" ":"",summary->inner_status[i]);
      putchar('\n');
      for(i=0;i<nb*summary->k;i++) printf("%s%d",i?" ":"",summary->inner_flags[i]);
      putchar('\n');
      for(i=0;i<nb*summary->k;i++) printf("%s%d",i?" ":"",summary->inner_count[i]);
      putchar('\n');
      ok=1; goto cleanup;
   }
   if(getenv("PLS_AUDIT_SUMMARY")) {
      size_t ix,total;
      const char *interval=getenv("PLS_AUDIT_INTERVAL");
      int cone=interval && !strcmp(interval,"cone");
      if(interval && !cone && strcmp(interval,"percentile")) goto cleanup;
      summary=THD_pls_bootstrap_run_interval(d,m,x,mode?NULL:y,nb,units,
         THD_PLS_ALIGN_GAP_TOL,THD_PLS_ALIGN_MATCH_TOL,
         cone?THD_PLS_INTERVAL_CONE:THD_PLS_INTERVAL_PERCENTILE,err,sizeof(err));
      if(!summary) goto cleanup;
      if(getenv("PLS_AUDIT_COVERAGE")) {
         printf("%d %d %d %d\n",m->svd->rank,m->svd->r,m->svd->n,m->p);
         for(i=0;i<m->svd->r;i++)printf("%s%.17g",i?" ":"",m->svd->s[i]); putchar('\n');
         for(i=0;i<m->svd->n*m->svd->r;i++)printf("%s%.17g",i?" ":"",m->svd->u[i]);putchar('\n');
         for(i=0;i<m->p*m->svd->r;i++)printf("%s%.17g",i?" ":"",m->svd->v[i]);putchar('\n');
         total=(size_t)summary->u_rows*summary->k;
         for(ix=0;ix<total;ix++)printf("%s%.17g",ix?" ":"",summary->u_low[ix]);putchar('\n');
         for(ix=0;ix<total;ix++)printf("%s%.17g",ix?" ":"",summary->u_high[ix]);putchar('\n');
         for(ix=0;ix<total;ix++)printf("%s%d",ix?" ":"",summary->u_valid[ix]);putchar('\n');
         for(i=0;i<summary->k;i++)printf("%s%d",i?" ":"",summary->mode_flags[i]);putchar('\n');
         for(i=0;i<4;i++)printf("%s%d",i?" ":"",summary->refit_count[i]);putchar('\n');
         if(cone) {
            for(i=0;i<summary->k;i++) printf("%s%.17g",i?" ":"",summary->u_cosine[i]);
            putchar('\n');
         }
         ok=1;goto cleanup;
      }
      printf("%d %d %d %d %.17g %.17g\n",summary->nboot,summary->p,summary->k,
         summary->subspace_count,summary->subspace_u,summary->subspace_v);
      for(i=0;i<nb;i++) printf("%s%d",i?" ":"",summary->status[i]);
      putchar('\n');
      for(i=0;i<summary->k;i++) printf("%s%d",i?" ":"",summary->mode_count[i]);
      putchar('\n');
      for(i=0;i<summary->k;i++) printf("%s%d",i?" ":"",summary->mode_flags[i]);
      putchar('\n');
      total=(size_t)summary->p*summary->k;
      for(ix=0;ix<total;ix++) printf("%s%.17g",ix?" ":"",summary->mean[ix]);
      putchar('\n');
      for(ix=0;ix<total;ix++) printf("%s%.17g",ix?" ":"",summary->se[ix]);
      putchar('\n');
      for(ix=0;ix<total;ix++) printf("%s%.17g",ix?" ":"",summary->bsr[ix]);
      putchar('\n');
      for(ix=0;ix<total;ix++) printf("%s%d",ix?" ":"",summary->valid[ix]);
      putchar('\n');
      total=(size_t)summary->u_rows*summary->k;
      for(ix=0;ix<total;ix++) printf("%s%.17g",ix?" ":"",summary->u_low[ix]);
      putchar('\n');
      for(ix=0;ix<total;ix++) printf("%s%.17g",ix?" ":"",summary->u_high[ix]);
      putchar('\n');
      for(ix=0;ix<total;ix++) printf("%s%d",ix?" ":"",summary->u_valid[ix]);
      putchar('\n');
      if(cone) {
         for(i=0;i<summary->k;i++) printf("%s%.17g",i?" ":"",summary->u_cosine[i]);
         putchar('\n');
      }
      ok=1; goto cleanup;
   }
   /* Evaluate in reverse order too: immutable explicit mappings must not
      depend on evaluation scheduling. The Python audit compares both runs. */
   for(i=0;i<nb;i++) {
      int draw=getenv("PLS_AUDIT_REVERSE") ? nb-1-i : i;
      status=THD_pls_bootstrap_fit(d,m,x,mode?NULL:y,units+(size_t)draw*ns,&fit,err,sizeof(err));
      if(status==THD_PLS_BOOT_ERROR) goto cleanup;
      printf("%d %d\n",draw,status);
      for(j=0;j<n;j++) printf("%s%d",j?" ":"",rows[(size_t)draw*n+j]);
      putchar('\n');
      if(fit) {
         for(j=0;j<fit->svd->n*fit->p;j++) printf("%s%.17g",j?" ":"",fit->cross[j]);
         putchar('\n');
         for(j=0;j<fit->svd->r;j++) printf("%s%.17g",j?" ":"",fit->svd->s[j]);
         putchar('\n');
         THD_pls_free(fit); fit=NULL;
      }
   }
   ok=1;
cleanup:
   if(!ok) fprintf(stderr,"bootstrap audit: %s\n",err);
   THD_pls_bootstrap_free(summary); THD_pls_free(fit); THD_pls_free(m); THD_pls_design_free(d); THD_resample_set_free(set);
   free(sub); free(grp); free(cond); free(x); free(y); free(units); free(rows);
   return ok?0:1;
}
