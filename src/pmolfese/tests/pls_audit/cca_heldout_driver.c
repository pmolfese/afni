/* Non-installed C2 numeric adapter. stdin: n,p,q,nz,px,py,nt then row-major
   training X,Y,Z and new X,Y,Z. Test controls only; no 3dCCA CLI changes. */
#include "thd_cca.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static float *read_matrix(int n, int p)
{
   float *x;
   int i;
   if (!p) return NULL;
   x = calloc((size_t)n*p, sizeof(float));
   if (!x) return NULL;
   for (i = 0; i < n*p; i++)
      if (scanf("%f", x+i) != 1) { free(x); return NULL; }
   return x;
}
static void vector(const char *name, const double *x, size_t n)
{
   size_t i;
   printf("\"%s\":[",name);
   for (i = 0; i < n; i++) {
      if (i) putchar(',');
      if (isfinite(x[i])) printf("%.17g",x[i]); else fputs("null",stdout);
   }
   putchar(']');
}
/* Emit every numerical model/transform field so Python can check exact frozen
   state before/after projection, not just a subset of canonical correlations. */
static void state(const THD_cca_train *f)
{
   int block, j;
   const THD_cca_model *m = f->model;
   printf("{\"n\":%d,\"p\":%d,\"q\":%d,\"k\":%d,\"nz\":%d,\"nuisance_rank\":%d,"
          "\"df\":%d,\"px\":%d,\"py\":%d,\"forced\":%d,\"residual\":%d,\"rank_tol\":%.17g,"
          "\"model_n\":%d,\"model_df\":%d,",
          f->n,m->p,m->q,m->k,f->nz,f->nuisance_rank,f->df,m->pca_x,m->pca_y,m->forced,m->residual,m->rank_tol,
          m->n,m->df);
   vector("zmean",f->zmean,f->nz); putchar(',');
   vector("zscale",f->zscale,f->nz); putchar(',');
   vector("design_projector",f->design_projector,(size_t)(f->nz+1)*(f->nz+1)); putchar(',');
   vector("rho",m->rho,m->k);
   printf(",\"flags\":[");
   for (j=0;j<m->k;j++) printf("%s%d",j?",":"",m->flags[j]);
   putchar(']');
   for (block=0;block<2;block++) {
      const THD_cca_transform *t=block?&f->y:&f->x;
      printf(",\"%s\":{\"p\":%d,\"rank\":%d,\"retained\":%d,\"nsingular\":%d,",
             block?"y":"x",t->p,block?m->rank_y:m->rank_x,t->retained,t->nsingular);
      vector("mean",t->mean,t->p); putchar(',');
      vector("beta",t->beta,(size_t)(f->nz+1)*t->p); putchar(',');
      vector("singular",t->singular,t->nsingular); putchar(',');
      vector("pca",t->pca,(size_t)t->p*t->retained); putchar(',');
      vector("weight",block?m->yweight:m->xweight,(size_t)t->p*m->k); putchar(',');
      vector("loading",block?m->yloading:m->xloading,(size_t)t->p*m->k); putchar(',');
      vector("residual_mean",block?m->ymean:m->xmean,t->p); putchar(',');
      vector("sd",block?m->ysd:m->xsd,t->p);
      printf(",\"excluded\":[");
      for (j=0;j<t->p;j++) printf("%s%d",j?",":"",t->excluded[j]);
      printf("]}");
   }
   putchar('}');
}
int main(void)
{
   int n,p,q,nz,px,py,nt,block,i,a,ok=0;
   float *x=NULL,*y=NULL,*z=NULL,*tx=NULL,*ty=NULL,*tz=NULL;
   double *xs=NULL,*ys=NULL,*row=NULL;
   THD_cca_train *fit=NULL;
   char err[512]="invalid adapter input";
   if (scanf("%d%d%d%d%d%d%d",&n,&p,&q,&nz,&px,&py,&nt)!=7 ||
       n<1 || n>512 || nt<1 || nt>512 || p<1 || p>512 || q<1 || q>512 || nz<0 || nz>512)
      goto cleanup;
   x=read_matrix(n,p);y=read_matrix(n,q);z=read_matrix(n,nz);
   tx=read_matrix(nt,p);ty=read_matrix(nt,q);tz=read_matrix(nt,nz);
   if (!x || !y || !tx || !ty || (nz && (!z || !tz))) goto cleanup;
   fit=THD_cca_train_fit(x,y,z,n,p,q,nz,px,py,THD_CCA_RANK_TOL,err,sizeof(err));
   if (!fit) goto cleanup;
   /* Caller buffers can be destroyed immediately after fitting. */
   memset(x,0,(size_t)n*p*sizeof(float)); memset(y,0,(size_t)n*q*sizeof(float));
   if (z) memset(z,0,(size_t)n*nz*sizeof(float));
   xs=calloc((size_t)nt*fit->model->k,sizeof(double));
   ys=calloc((size_t)nt*fit->model->k,sizeof(double));
   row=calloc(fit->model->k,sizeof(double));
   if (!xs || !ys || !row) goto cleanup;
   printf("{\"before\":");state(fit);
   for (block=0;block<2;block++) {
      const float *v=block?ty:tx;
      double *score=block?ys:xs;
      int width=block?q:p;
      if (!THD_cca_train_project(fit,block,v,nt,width,tz,nz,score,err,sizeof(err))) goto cleanup;
      /* Reversed single-row requests after full-batch projection must be exact. */
      for (i=nt-1;i>=0;i--) {
         if (!THD_cca_train_project(fit,block,v+(size_t)i*width,1,width,
                                   tz?tz+(size_t)i*nz:NULL,nz,row,err,sizeof(err))) goto cleanup;
         for (a=0;a<fit->model->k;a++)
            if (row[a]!=score[(size_t)i*fit->model->k+a]) {
               snprintf(err,sizeof(err),"batch/row-order projection differs");goto cleanup;
            }
      }
   }
   printf(",\"after\":");state(fit);putchar(',');
   vector("xs",xs,(size_t)nt*fit->model->k);putchar(',');
   vector("ys",ys,(size_t)nt*fit->model->k);puts("}");
   ok=1;
cleanup:
   if (!ok) fprintf(stderr,"C2 adapter: %s\n",err);
   free(x);free(y);free(z);free(tx);free(ty);free(tz);
   free(xs);free(ys);free(row);THD_cca_train_free(fit);
   return ok?0:2;
}
