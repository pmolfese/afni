/* Dataset-independent behavioral/task PLSC fitting and inference.
   Independent reference: pmolfese/tests/pls_audit/oracle.py.
   CCA lives in thd_cca; PLS regression lives in thd_regression. */
#include "thd_pls.h"
#include <limits.h>
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int pls_error(char *err, int nerr, const char *fmt, ...)
{
   va_list ap;
   if (err && nerr > 0) {
      va_start(ap, fmt); vsnprintf(err, (size_t)nerr, fmt, ap); va_end(ap);
   }
   return 0;
}

static void *pls_array(size_t n, size_t p, size_t size)
{
   if (!n || !p || n > SIZE_MAX/size/p) return NULL;
   return calloc(n*p, size);
}

void THD_pls_design_free(THD_pls_design *d)
{
   if (!d) return;
   free(d->row_cell); free(d->count); free(d->offset); free(d->rows);
   free(d->row_subject); free(d->subject_group); free(d->subject_rows); free(d);
}

/* Build a complete subject-condition index before cell aggregation, so repeated
   observations cannot silently replace missing subjects or conditions. */
THD_pls_design *THD_pls_design_create(int n, int ns, int ng, int nc,
   const int *subject, const int *group, const int *condition, char *err, int nerr)
{
   THD_pls_design *d = NULL;
   int *sg = NULL, *first = NULL, *seen = NULL, *size = NULL, *next = NULL;
   int i, s, c, cell, ok = 0;
   if (n < 2 || ns < 2 || ng < 1 || nc < 1 || !subject || !group || !condition ||
       ns > n || ng > ns || nc > n || ng > INT_MAX/nc || ns > INT_MAX/nc) {
      pls_error(err,nerr,"invalid PLS design dimensions or identity arrays"); return NULL;
   }
   d = calloc(1,sizeof(*d));
   if (!d) { pls_error(err,nerr,"cannot allocate PLS design"); return NULL; }
   d->nrow=n; d->nsubject=ns; d->ngroup=ng; d->ncondition=nc; d->ncell=ng*nc;
   sg=pls_array(ns,1,sizeof(int)); first=pls_array(ns,1,sizeof(int));
   seen=pls_array(ns,nc,sizeof(int)); size=pls_array(ng,1,sizeof(int));
   next=pls_array(d->ncell,1,sizeof(int));
   d->row_cell=pls_array(n,1,sizeof(int)); d->count=pls_array(d->ncell,1,sizeof(int));
   d->offset=pls_array((size_t)d->ncell+1,1,sizeof(int)); d->rows=pls_array(n,1,sizeof(int));
   d->row_subject=pls_array(n,1,sizeof(int));
   d->subject_group=pls_array(ns,1,sizeof(int));
   d->subject_rows=pls_array(ns,nc,sizeof(int));
   if (!sg || !first || !seen || !size || !next || !d->row_cell || !d->count ||
       !d->offset || !d->rows || !d->row_subject || !d->subject_group ||
       !d->subject_rows) { pls_error(err,nerr,"cannot allocate PLS design indices"); goto cleanup; }
   for (s=0;s<ns;s++) { sg[s]=-1; first[s]=-1; }
   for (i=0;i<n;i++) {
      s=subject[i]; c=condition[i];
      if (s<0 || s>=ns || group[i]<0 || group[i]>=ng || c<0 || c>=nc) {
         pls_error(err,nerr,"invalid identity code at input row %d",i+1); goto cleanup;
      }
      if (sg[s]<0) { sg[s]=group[i]; first[s]=i; size[group[i]]++; }
      if (sg[s]!=group[i]) {
         pls_error(err,nerr,"subject at input row %d changes group at row %d",first[s]+1,i+1); goto cleanup;
      }
      if (seen[(size_t)s*nc+c]) {
         pls_error(err,nerr,"duplicate subject/condition at input rows %d and %d",
                   seen[(size_t)s*nc+c],i+1); goto cleanup;
      }
      seen[(size_t)s*nc+c]=i+1;
      cell=group[i]*nc+c; d->row_cell[i]=cell; d->count[cell]++;
   }
   for (s=0;s<ns;s++) {
      if (first[s]<0) { pls_error(err,nerr,"unused subject code %d",s+1); goto cleanup; }
      for (c=0;c<nc;c++) if (!seen[(size_t)s*nc+c]) {
         pls_error(err,nerr,"subject at input row %d is missing condition code %d",first[s]+1,c+1); goto cleanup;
      }
   }
   for (i=0;i<ng;i++) if (size[i]<2) {
      pls_error(err,nerr,"group code %d has fewer than two independent subjects",i+1); goto cleanup;
   }
   for (cell=0;cell<d->ncell;cell++) {
      d->offset[cell+1]=d->offset[cell]+d->count[cell]; next[cell]=d->offset[cell];
   }
   for (i=0;i<n;i++) d->rows[next[d->row_cell[i]]++]=i;
   for (i=0;i<n;i++) d->row_subject[i]=subject[i];
   for (s=0;s<ns;s++) d->subject_group[s]=sg[s];
   for (i=0;i<n;i++) d->subject_rows[i]=seen[i]-1;
   ok=1;
cleanup:
   free(sg); free(first); free(seen); free(size); free(next);
   if (!ok) { THD_pls_design_free(d); d=NULL; }
   return d;
}

/* A subject profile's condition lookup addresses original table rows, rather
   than assuming adjacent repeated observations or sorted input. */
int THD_pls_permutation_rows(const THD_pls_design *d, int mode, int np,
   const int *units, int *rows, char *err, int nerr)
{
   int nu,ip,i,src,*seen,ok=0;
   if (!d || (mode!=THD_PLS_BEHAVIOR && mode!=THD_PLS_TASK) || np<1 ||
       !units || !rows || units==rows || (mode==THD_PLS_TASK && d->ncondition<2))
      return pls_error(err,nerr,"invalid permutation dimensions, mode or buffers");
   nu=mode==THD_PLS_BEHAVIOR ? d->nsubject : d->nrow;
   if ((size_t)np>SIZE_MAX/sizeof(int)/(size_t)d->nrow)
      return pls_error(err,nerr,"permutation matrix size overflow");
   seen=pls_array(nu,1,sizeof(int));
   if (!seen) return pls_error(err,nerr,"cannot allocate permutation validation");
   for (ip=0;ip<np;ip++) {
      for (i=0;i<nu;i++) seen[i]=0;
      for (i=0;i<nu;i++) {
         src=units[(size_t)ip*nu+i];
         if (src<0 || src>=nu || seen[src]) {
            pls_error(err,nerr,"permutation %d: invalid/repeated source at unit %d",ip+1,i+1); goto cleanup;
         }
         seen[src]=1;
         if ((!ip && src!=i) ||
             (mode==THD_PLS_BEHAVIOR && d->subject_group[src]!=d->subject_group[i]) ||
             (mode==THD_PLS_TASK && d->row_subject[src]!=d->row_subject[i])) {
            pls_error(err,nerr,"permutation %d: identity or exchangeability violation at unit %d",ip+1,i+1); goto cleanup;
         }
      }
      for (i=0;i<d->nrow;i++) {
         if (mode==THD_PLS_TASK) src=units[(size_t)ip*nu+i];
         else {
            int s=units[(size_t)ip*nu+d->row_subject[i]];
            src=d->subject_rows[(size_t)s*d->ncondition+d->row_cell[i]%d->ncondition];
         }
         rows[(size_t)ip*d->nrow+i]=src;
      }
   }
   ok=1;
cleanup:
   free(seen); return ok;
}

void THD_pls_free(THD_pls_model *m)
{
   if (!m) return;
   free(m->feature); free(m->xmean); free(m->xscale); free(m->ymean);
   free(m->yscale); free(m->cross); free(m->fraction); free(m->cell_mean);
   THD_svd_free(m->svd); free(m);
}

/* Finite validation happens before even constant columns can be excluded. */
static int pls_finite(const float *x, int n, int p, const char *name, char *err, int nerr)
{
   int i,j;
   if (!x || n<1 || p<1 || (size_t)n>SIZE_MAX/sizeof(float)/(size_t)p)
      return pls_error(err,nerr,"invalid %s matrix dimensions",name);
   for (i=0;i<n;i++) for (j=0;j<p;j++) if (!isfinite(x[(size_t)i*p+j]))
      return pls_error(err,nerr,"%s row %d column %d is not finite",name,i+1,j+1);
   return 1;
}

static int pls_constant(const float *x, int p, int j, const THD_pls_design *d, int c)
{
   int a=d->offset[c], b=d->offset[c+1], i;
   float first=x[(size_t)d->rows[a]*p+j];
   for (i=a+1;i<b;i++) if (x[(size_t)d->rows[i]*p+j]!=first) return 0;
   return 1;
}

/* Two-pass mean/sample SD, with a scaled norm to avoid squaring large values.
   Float input range and double accumulation keep the sum representable. */
static void pls_transform(const float *x, int p, int j, const THD_pls_design *d,
   int c, int normalization, double *mean, double *scale)
{
   int a=d->offset[c], b=d->offset[c+1], i;
   double sum=0, norm=0;
   for (i=a;i<b;i++) sum+=x[(size_t)d->rows[i]*p+j];
   *mean=sum/(b-a); *scale=1;
   if (normalization==THD_PLS_CORRELATION) {
      for (i=a;i<b;i++) norm=hypot(norm,x[(size_t)d->rows[i]*p+j]-*mean);
      *scale=norm/sqrt((double)(b-a-1));
   }
}

/* Common SVD/norm-fraction reporting; scale by the leading value before
   squaring to avoid overflow. A true zero matrix has undefined fractions. */
static int pls_decompose(THD_pls_model *m, int rows, char *err, int nerr)
{
   int k;
   double sum=0;
   m->svd=THD_svd_prepare(m->cross,rows,m->p,m->rank_tol,THD_SVD_CANONICAL,err,nerr);
   if (!m->svd) return 0;
   m->fraction=pls_array(m->svd->r,1,sizeof(double));
   if (!m->fraction) return pls_error(err,nerr,"cannot allocate PLS fractions");
   for (k=0;k<m->svd->r;k++) {
      double ratio=m->svd->s[0]>0 ? m->svd->s[k]/m->svd->s[0] : NAN;
      m->fraction[k]=ratio*ratio; sum+=m->fraction[k];
   }
   for (k=0;k<m->svd->r;k++) m->fraction[k]/=sum;
   return 1;
}

THD_pls_model *THD_pls_behavior_fit(const THD_pls_design *d, const float *x,
   int p, const float *y, int q, int normalization, double tol, char *err, int nerr)
{
   THD_pls_model *m=NULL;
   double *xz=NULL, *yz=NULL;
   int c,j,k,i,keep,ok=0;
   if (!d || d->nrow<2 || d->ncell<1 || q<1 || d->ncell>INT_MAX/q ||
       !isfinite(tol) || tol<=0 || tol>=1 ||
       (normalization!=THD_PLS_CORRELATION && normalization!=THD_PLS_COVARIANCE)) {
      pls_error(err,nerr,"invalid PLS fit configuration"); return NULL;
   }
   if (!pls_finite(x,d->nrow,p,"X",err,nerr) || !pls_finite(y,d->nrow,q,"Y",err,nerr)) return NULL;
   m=calloc(1,sizeof(*m));
   if (!m) { pls_error(err,nerr,"cannot allocate PLS model"); return NULL; }
   m->nrow=d->nrow; m->ninput=p; m->q=q; m->ncell=d->ncell; m->normalization=normalization;
   m->mode=THD_PLS_BEHAVIOR; m->ncondition=d->ncondition; m->rank_tol=tol;
   m->feature=pls_array(p,1,sizeof(int));
   if (!m->feature) { pls_error(err,nerr,"cannot allocate feature indices"); goto cleanup; }
   for (j=0;j<p;j++) {
      keep=1;
      for (c=0;c<d->ncell;c++) if (pls_constant(x,p,j,d,c)) { keep=0; break; }
      if (keep) m->feature[m->p++]=j;
   }
   if (!m->p) { pls_error(err,nerr,"no brain features vary in all required cells"); goto cleanup; }
   for (c=0;c<d->ncell;c++) for (k=0;k<q;k++) if (pls_constant(y,q,k,d,c)) {
      pls_error(err,nerr,"Y column %d is constant in cell %d",k+1,c+1); goto cleanup;
   }
   m->xmean=pls_array(d->ncell,m->p,sizeof(double)); m->xscale=pls_array(d->ncell,m->p,sizeof(double));
   m->ymean=pls_array(d->ncell,q,sizeof(double)); m->yscale=pls_array(d->ncell,q,sizeof(double));
   m->cross=pls_array((size_t)d->ncell*q,m->p,sizeof(double));
   xz=pls_array(m->p,1,sizeof(double)); yz=pls_array(q,1,sizeof(double));
   if (!m->xmean || !m->xscale || !m->ymean || !m->yscale || !m->cross || !xz || !yz) {
      pls_error(err,nerr,"cannot allocate PLS transforms/cross-block matrix"); goto cleanup;
   }
   for (c=0;c<d->ncell;c++) {
      for (j=0;j<m->p;j++) pls_transform(x,p,m->feature[j],d,c,normalization,
                                          &m->xmean[(size_t)c*m->p+j],&m->xscale[(size_t)c*m->p+j]);
      for (k=0;k<q;k++) pls_transform(y,q,k,d,c,normalization,
                                     &m->ymean[(size_t)c*q+k],&m->yscale[(size_t)c*q+k]);
      for (i=d->offset[c];i<d->offset[c+1];i++) {
         int row=d->rows[i];
         for (j=0;j<m->p;j++) xz[j]=(x[(size_t)row*p+m->feature[j]]-m->xmean[(size_t)c*m->p+j])/m->xscale[(size_t)c*m->p+j];
         for (k=0;k<q;k++) yz[k]=(y[(size_t)row*q+k]-m->ymean[(size_t)c*q+k])/m->yscale[(size_t)c*q+k];
         for (k=0;k<q;k++) for (j=0;j<m->p;j++)
            m->cross[((size_t)c*q+k)*m->p+j]+=yz[k]*xz[j];
      }
      for (k=0;k<q;k++) for (j=0;j<m->p;j++) m->cross[((size_t)c*q+k)*m->p+j]/=(d->count[c]-1);
   }
   if (!pls_decompose(m,d->ncell*q,err,nerr)) goto cleanup;
   ok=1;
cleanup:
   free(xz); free(yz);
   if (!ok) { THD_pls_free(m); m=NULL; }
   return m;
}

THD_pls_model *THD_pls_task_fit(const THD_pls_design *d, const float *x,
   int p, double tol, char *err, int nerr)
{
   THD_pls_model *m;
   int c,j,i,g;
   double base,delta,scale;
   if (!d || d->ncondition<2 || d->ncell<2 || !isfinite(tol) || tol<=0 || tol>=1) {
      pls_error(err,nerr,"task PLS requires at least two conditions and a rank tolerance in (0,1)");
      return NULL;
   }
   if (!pls_finite(x,d->nrow,p,"X",err,nerr)) return NULL;
   m=calloc(1,sizeof(*m));
   if (!m) { pls_error(err,nerr,"cannot allocate task model"); return NULL; }
   m->mode=THD_PLS_TASK; m->nrow=d->nrow; m->ninput=m->p=p;
   m->ncell=d->ncell; m->ncondition=d->ncondition; m->rank_tol=tol;
   m->normalization=THD_PLS_COVARIANCE;
   m->feature=pls_array(p,1,sizeof(int));
   m->cell_mean=pls_array(d->ncell,p,sizeof(double));
   m->xmean=pls_array(d->ncell,p,sizeof(double));
   m->xscale=pls_array(d->ncell,p,sizeof(double));
   m->cross=pls_array(d->ncell,p,sizeof(double));
   if (!m->feature || !m->cell_mean || !m->xmean || !m->xscale || !m->cross) {
      pls_error(err,nerr,"cannot allocate task means/transforms"); goto fail;
   }
   for (j=0;j<p;j++) m->feature[j]=j;
   for (c=0;c<d->ncell;c++) for (j=0;j<p;j++)
      pls_transform(x,p,j,d,c,THD_PLS_COVARIANCE,&m->cell_mean[(size_t)c*p+j],&scale);
   for (g=0;g<d->ngroup;g++) for (j=0;j<p;j++) {
      c=g*d->ncondition;
      base=m->cell_mean[(size_t)c*p+j]; delta=0;
      /* Center differences from the first cell, making identical cell means
         exactly zero even when their common mean is not exactly representable. */
      for (i=0;i<d->ncondition;i++) delta+=m->cell_mean[(size_t)(c+i)*p+j]-base;
      delta/=d->ncondition;
      for (i=0;i<d->ncondition;i++) {
         size_t index=(size_t)(c+i)*p+j;
         m->xmean[index]=base+delta; m->xscale[index]=1;
         m->cross[index]=(m->cell_mean[index]-base)-delta;
      }
   }
   if (!pls_decompose(m,d->ncell,err,nerr)) goto fail;
   return m;
fail:
   THD_pls_free(m); return NULL;
}

int THD_pls_project(const THD_pls_model *m, const float *x, const float *y,
   int n, const int *cell, double *xs, double *ys, char *err, int nerr)
{
   int i,j,k,c,rank,r;
   double *xz, *yz, a,b;
   if (!m || !m->svd || !cell || n<1)
      return pls_error(err,nerr,"invalid PLS projection arguments");
   if (m->mode==THD_PLS_TASK && (y || ys))
      return pls_error(err,nerr,"task projection has no Y scores");
   rank=m->svd->rank; r=m->svd->r;
   if (rank && ((y==NULL)!=(ys==NULL)))
      return pls_error(err,nerr,"projection Y and its output must be supplied together");
   if (rank && (!xs || (size_t)n>SIZE_MAX/sizeof(double)/(size_t)rank))
      return pls_error(err,nerr,"invalid PLS score output");
   if (!pls_finite(x,n,m->ninput,"projection X",err,nerr) ||
       (y && !pls_finite(y,n,m->q,"projection Y",err,nerr))) return 0;
   for (i=0;i<n;i++) if (cell[i]<0 || cell[i]>=m->ncell)
      return pls_error(err,nerr,"unknown fitted cell at projection row %d",i+1);
   if (!rank) return 1;
   xz=pls_array(m->p,1,sizeof(double)); yz=y ? pls_array(m->q,1,sizeof(double)) : NULL;
   if (!xz || (y && !yz)) { free(xz); free(yz); return pls_error(err,nerr,"cannot allocate projection scratch"); }
   for (i=0;i<n;i++) {
      c=cell[i];
      for (j=0;j<m->p;j++) xz[j]=(x[(size_t)i*m->ninput+m->feature[j]]-m->xmean[(size_t)c*m->p+j])/m->xscale[(size_t)c*m->p+j];
      if (y) for (j=0;j<m->q;j++) yz[j]=(y[(size_t)i*m->q+j]-m->ymean[(size_t)c*m->q+j])/m->yscale[(size_t)c*m->q+j];
      for (k=0;k<rank;k++) {
         a=0; b=0;
         for (j=0;j<m->p;j++) a+=xz[j]*m->svd->v[(size_t)j*r+k];
         if (y) for (j=0;j<m->q;j++) b+=yz[j]*m->svd->u[((size_t)c*m->q+j)*r+k];
         if (!isfinite(a) || !isfinite(b)) {
            free(xz); free(yz); return pls_error(err,nerr,"nonfinite score at projection row %d",i+1);
         }
         xs[(size_t)i*rank+k]=a; if (y) ys[(size_t)i*rank+k]=b;
      }
   }
   free(xz); free(yz); return 1;
}

void THD_pls_contrasts_free(THD_pls_contrasts *c)
{
   if (!c) return;
   free(c->coefficient); free(c->pattern); free(c->norm); free(c);
}

THD_pls_contrasts *THD_pls_contrast_fit(const THD_pls_model *m,
   const double *coefficient, int k, char *err, int nerr)
{
   THD_pls_contrasts *ct=NULL;
   THD_svd *check=NULL;
   int i,j,l,g;
   double largest,norm,sum,value;
   if (!m || m->mode!=THD_PLS_TASK || !m->svd || !coefficient || k<1 ||
       k>m->ncell-m->ncell/m->ncondition) {
      pls_error(err,nerr,"contrasts require a task model and no more than groups*(conditions-1) columns");
      return NULL;
   }
   ct=calloc(1,sizeof(*ct));
   if (!ct) { pls_error(err,nerr,"cannot allocate task contrasts"); return NULL; }
   ct->p=m->p; ct->ncell=m->ncell; ct->k=k;
   ct->coefficient=pls_array(m->ncell,k,sizeof(double));
   ct->pattern=pls_array(m->p,k,sizeof(double)); ct->norm=pls_array(k,1,sizeof(double));
   if (!ct->coefficient || !ct->pattern || !ct->norm) {
      pls_error(err,nerr,"cannot allocate contrast coefficients/patterns"); goto fail;
   }
   for (l=0;l<k;l++) {
      largest=0; norm=0;
      for (i=0;i<m->ncell;i++) {
         value=coefficient[(size_t)i*k+l];
         if (!isfinite(value)) { pls_error(err,nerr,"contrast %d cell %d is not finite",l+1,i+1); goto fail; }
         largest=fmax(largest,fabs(value));
      }
      if (!largest) { pls_error(err,nerr,"contrast %d is zero",l+1); goto fail; }
      for (i=0;i<m->ncell;i++) norm=hypot(norm,coefficient[(size_t)i*k+l]/largest);
      for (i=0;i<m->ncell;i++) ct->coefficient[(size_t)i*k+l]=(coefficient[(size_t)i*k+l]/largest)/norm;
      for (g=0;g<m->ncell/m->ncondition;g++) {
         sum=0;
         for (i=0;i<m->ncondition;i++) sum+=ct->coefficient[(size_t)(g*m->ncondition+i)*k+l];
         if (fabs(sum)>1e-12) {
            pls_error(err,nerr,"contrast %d must sum to zero within group %d",l+1,g+1); goto fail;
         }
      }
   }
   check=THD_svd_prepare(ct->coefficient,m->ncell,k,m->rank_tol,THD_SVD_CANONICAL,err,nerr);
   if (!check) goto fail;
   if (check->rank!=k) { pls_error(err,nerr,"dependent contrasts at rank tolerance %.9g",m->rank_tol); goto fail; }
   THD_svd_free(check); check=NULL;
   for (j=0;j<m->p;j++) for (l=0;l<k;l++) {
      sum=0;
      for (i=0;i<m->ncell;i++) sum+=m->cross[(size_t)i*m->p+j]*ct->coefficient[(size_t)i*k+l];
      ct->pattern[(size_t)j*k+l]=sum; ct->norm[l]=hypot(ct->norm[l],sum);
   }
   return ct;
fail:
   THD_svd_free(check); THD_pls_contrasts_free(ct); return NULL;
}

int THD_pls_contrast_project(const THD_pls_model *m, const THD_pls_contrasts *ct,
   const float *x, int n, const int *cell, double *scores, char *err, int nerr)
{
   int i,j,k,c;
   double sum;
   if (!m || m->mode!=THD_PLS_TASK || !ct || ct->p!=m->p || ct->ncell!=m->ncell ||
       ct->k<1 || n<1 || !cell || !scores || (size_t)n>SIZE_MAX/sizeof(double)/(size_t)ct->k)
      return pls_error(err,nerr,"invalid task contrast projection arguments");
   if (!pls_finite(x,n,m->ninput,"contrast projection X",err,nerr)) return 0;
   for (i=0;i<n;i++) {
      c=cell[i];
      if (c<0 || c>=m->ncell) return pls_error(err,nerr,"unknown fitted cell at contrast projection row %d",i+1);
      for (k=0;k<ct->k;k++) {
         sum=0;
         for (j=0;j<m->p;j++) sum+=(x[(size_t)i*m->ninput+m->feature[j]]-m->xmean[(size_t)c*m->p+j])*ct->pattern[(size_t)j*ct->k+k];
         if (!isfinite(sum)) return pls_error(err,nerr,"nonfinite contrast score at row %d",i+1);
         scores[(size_t)i*ct->k+k]=sum;
      }
   }
   return 1;
}

/* Compact the training design without reading excluded outcomes/features.
   Rebuilding subject IDs preserves group/condition axes across fold models. */
THD_pls_model *THD_pls_subject_fit(const THD_pls_design *d,
   int mode, int normalization, const float *x, int p, const float *y, int q,
   double rank_tol, const unsigned char *selected, char *err, int nerr)
{
   int i,j,n=0,ns=0,*ids=NULL,*sub=NULL,*grp=NULL,*cond=NULL;
   float *sx=NULL,*sy=NULL;
   THD_pls_design *subset=NULL;
   THD_pls_model *fit=NULL;
   if (!d || !x || p<1 || !selected ||
       (mode!=THD_PLS_BEHAVIOR && mode!=THD_PLS_TASK) ||
       (mode==THD_PLS_BEHAVIOR && (!y || q<1)) ||
       (mode==THD_PLS_TASK && (y || q))) {
      pls_error(err,nerr,"invalid subject-subset fit arguments"); return NULL;
   }
   ids=pls_array(d->nsubject,1,sizeof(int));
   if (!ids) { pls_error(err,nerr,"cannot allocate subject-subset IDs"); return NULL; }
   for (i=0;i<d->nsubject;i++) {
      if (selected[i]>1) { pls_error(err,nerr,"subject selection must contain 0/1"); goto cleanup; }
      ids[i]=selected[i]?ns++:-1;
   }
   n=ns*d->ncondition; /* bounded by the original validated design's nrow */
   if (ns<2) { pls_error(err,nerr,"subject subset has fewer than two subjects"); goto cleanup; }
   sub=pls_array(n,1,sizeof(int)); grp=pls_array(n,1,sizeof(int)); cond=pls_array(n,1,sizeof(int));
   sx=pls_array(n,p,sizeof(float)); if (y) sy=pls_array(n,q,sizeof(float));
   if (!sub || !grp || !cond || !sx || (y && !sy)) {
      pls_error(err,nerr,"cannot allocate subject-subset matrices"); goto cleanup;
   }
   for (i=n=0;i<d->nrow;i++) if (selected[d->row_subject[i]]) {
      sub[n]=ids[d->row_subject[i]];
      grp[n]=d->row_cell[i]/d->ncondition; cond[n]=d->row_cell[i]%d->ncondition;
      for (j=0;j<p;j++) sx[(size_t)n*p+j]=x[(size_t)i*p+j];
      if (y) for (j=0;j<q;j++) sy[(size_t)n*q+j]=y[(size_t)i*q+j];
      n++;
   }
   subset=THD_pls_design_create(n,ns,d->ngroup,d->ncondition,sub,grp,cond,err,nerr);
   if (subset) fit=mode==THD_PLS_TASK ? THD_pls_task_fit(subset,sx,p,rank_tol,err,nerr) :
      THD_pls_behavior_fit(subset,sx,p,sy,q,normalization,rank_tol,err,nerr);
cleanup:
   THD_pls_design_free(subset); free(ids); free(sub); free(grp); free(cond); free(sx); free(sy);
   return fit;
}

/* Repeated sources are draw slots, not duplicate observations in the original
   design. The condition lookup preserves interleaved input rows. */
int THD_pls_bootstrap_rows(const THD_pls_design *d, int nb,
   const int *subjects, int *rows, char *err, int nerr)
{
   int ib,s,i,src;
   if (!d || nb<1 || !subjects || !rows || subjects==rows ||
       (size_t)nb>SIZE_MAX/sizeof(int)/(size_t)d->nrow)
      return pls_error(err,nerr,"invalid bootstrap dimensions or buffers");
   for (ib=0;ib<nb;ib++) for (s=0;s<d->nsubject;s++) {
      src=subjects[(size_t)ib*d->nsubject+s];
      if (src<0 || src>=d->nsubject || d->subject_group[src]!=d->subject_group[s])
         return pls_error(err,nerr,"bootstrap %d: invalid/cross-group source at subject %d",ib+1,s+1);
   }
   for (ib=0;ib<nb;ib++) for (i=0;i<d->nrow;i++) {
      src=subjects[(size_t)ib*d->nsubject+d->row_subject[i]];
      rows[(size_t)ib*d->nrow+i]=d->subject_rows[(size_t)src*d->ncondition+d->row_cell[i]%d->ncondition];
   }
   return 1;
}

/* Reuse the ordinary fit definitions, but reject resample-induced constant
   retained features before the fitter can change the map dimensions. */
static int pls_bootstrap_fit(const THD_pls_design *d, const THD_pls_model *m,
   const float *x, const float *y, const int *source, THD_pls_model **out,
   int keep_rank_loss, char *err, int nerr)
{
   int *rows=NULL,task,i,j,c,status=THD_PLS_BOOT_ERROR;
   float *bx=NULL,*by=NULL;
   THD_pls_model *fit=NULL;
   if (out) *out=NULL;
   if (!out || !d || !m || !m->svd || m->svd->rank<(keep_rank_loss?0:1) || !source ||
       m->nrow!=d->nrow || m->ncell!=d->ncell || m->ncondition!=d->ncondition ||
       (m->mode!=THD_PLS_BEHAVIOR && m->mode!=THD_PLS_TASK)) {
      pls_error(err,nerr,"invalid bootstrap reference/configuration"); return status;
   }
   task=m->mode==THD_PLS_TASK;
   if ((task && y) || !pls_finite(x,d->nrow,m->ninput,"X",err,nerr) ||
       (!task && !pls_finite(y,d->nrow,m->q,"Y",err,nerr))) {
      if (task && y) pls_error(err,nerr,"task bootstrap does not accept Y");
      return status;
   }
   rows=pls_array(d->nrow,1,sizeof(int));
   bx=pls_array(d->nrow,m->ninput,sizeof(float));
   if (!task) by=pls_array(d->nrow,m->q,sizeof(float));
   if (!rows || !bx || (!task && !by)) {
      pls_error(err,nerr,"cannot allocate bootstrap buffers"); goto cleanup;
   }
   if (!THD_pls_bootstrap_rows(d,1,source,rows,err,nerr)) goto cleanup;
   for (i=0;i<d->nrow;i++) {
      for (j=0;j<m->ninput;j++) bx[(size_t)i*m->ninput+j]=x[(size_t)rows[i]*m->ninput+j];
      if (!task) for (j=0;j<m->q;j++) by[(size_t)i*m->q+j]=y[(size_t)rows[i]*m->q+j];
   }
   if (!task) {
      for (c=0;c<d->ncell;c++) {
         for (j=0;j<m->p;j++) if (pls_constant(bx,m->ninput,m->feature[j],d,c)) {
            pls_error(err,nerr,"bootstrap retained X column %d is constant in cell %d",m->feature[j]+1,c+1);
            status=THD_PLS_BOOT_CONSTANT_X; goto cleanup;
         }
         for (j=0;j<m->q;j++) if (pls_constant(by,m->q,j,d,c)) {
            pls_error(err,nerr,"bootstrap Y column %d is constant in cell %d",j+1,c+1);
            status=THD_PLS_BOOT_CONSTANT_Y; goto cleanup;
         }
      }
   }
   fit=task ? THD_pls_task_fit(d,bx,m->ninput,m->rank_tol,err,nerr) :
      THD_pls_behavior_fit(d,bx,m->ninput,by,m->q,m->normalization,m->rank_tol,err,nerr);
   if (!fit) goto cleanup;
   if (fit->p!=m->p) { pls_error(err,nerr,"bootstrap feature set changed"); goto cleanup; }
   for (j=0;j<m->p;j++) if (fit->feature[j]!=m->feature[j]) {
      pls_error(err,nerr,"bootstrap feature mapping changed"); goto cleanup;
   }
   if (fit->svd->rank<m->svd->rank) {
      pls_error(err,nerr,"bootstrap rank %d is below reference rank %d",fit->svd->rank,m->svd->rank);
      status=THD_PLS_BOOT_RANK_LOSS;
      if (keep_rank_loss) { *out=fit; fit=NULL; }
      goto cleanup;
   }
   *out=fit; fit=NULL; status=THD_PLS_BOOT_OK;
cleanup:
   THD_pls_free(fit); free(rows); free(bx); free(by);
   return status;
}

/* Public refit contract requires positive parent rank and returns no model
   on rank loss. The nested runner privately retains that model to audit all
   inner refits even after an outer failure; its intervals remain invalid. */
int THD_pls_bootstrap_fit(const THD_pls_design *d, const THD_pls_model *m,
   const float *x, const float *y, const int *source, THD_pls_model **out,
   char *err, int nerr)
{
   return pls_bootstrap_fit(d,m,x,y,source,out,0,err,nerr);
}

/* Rectangular minimum-cost assignment by shortest augmenting paths. Potentials
   u/v keep reduced costs nonnegative on the alternating tree; each augmentation
   assigns one more reference row. Ascending indices break exact ties. Forbid
   one edge to measure the best competing assignment, not just a row-local tie.
   score contains signed joint cosines; minimize -abs(score). forbid=-1 means
   no exclusion, >=0 forbids that edge, and -2-column forbids a draw column. */
static int pls_assignment(const double *score, int k, int l, int forbid,
   int *assignment, double *total)
{
   double *u=NULL,*v=NULL,*dist=NULL;
   int *owner=NULL,*way=NULL,*used=NULL,i,j,ok=0;
   u=pls_array((size_t)k+1,1,sizeof(double));
   v=pls_array((size_t)l+1,1,sizeof(double));
   dist=pls_array((size_t)l+1,1,sizeof(double));
   owner=pls_array((size_t)l+1,1,sizeof(int));
   way=pls_array((size_t)l+1,1,sizeof(int));
   used=pls_array((size_t)l+1,1,sizeof(int));
   if (!u || !v || !dist || !owner || !way || !used) goto cleanup;
   for (i=1;i<=k;i++) {
      int col=0;
      owner[0]=i;
      for (j=0;j<=l;j++) { dist[j]=INFINITY; used[j]=0; }
      do {
         int row=owner[col],next=0;
         double delta=INFINITY;
         used[col]=1;
         for (j=1;j<=l;j++) if (!used[j]) {
            size_t edge=(size_t)(row-1)*l+j-1;
            int excluded=(forbid>=0 && edge==(size_t)forbid) ||
                         (forbid<=-2 && j-1==-(forbid+2));
            double cost=excluded?k+1.:-fabs(score[edge]);
            double reduced=cost-u[row]-v[j];
            if (reduced<dist[j]) { dist[j]=reduced; way[j]=col; }
            if (dist[j]<delta) { delta=dist[j]; next=j; }
         }
         for (j=0;j<=l;j++) {
            if (used[j]) { u[owner[j]]+=delta; v[j]-=delta; }
            else dist[j]-=delta;
         }
         col=next;
      } while (owner[col]);
      do {
         int prev=way[col]; owner[col]=owner[prev]; col=prev;
      } while (col);
   }
   for (j=1;j<=l;j++) if (owner[j]) assignment[owner[j]-1]=j-1;
   *total=0;
   for (i=0;i<k;i++) {
      size_t edge=(size_t)i*l+assignment[i];
      if ((forbid>=0 && edge==(size_t)forbid) ||
          (forbid<=-2 && assignment[i]==-(forbid+2))) { *total=-INFINITY; break; }
      *total+=fabs(score[edge]);
   }
   ok=1;
cleanup:
   free(u); free(v); free(dist); free(owner); free(way); free(used);
   return ok;
}

/* Check finite thin factors and spectrum before matching; factor orthonormality
   and coordinate identity are guaranteed by the fit API and caller contract. */
static int pls_alignment_model(const THD_pls_model *m)
{
   const THD_svd *s;
   int i,j;
   if (!m || !(s=m->svd) || s->rank<1 || s->rank>s->r || s->r<1 ||
       s->p!=m->p || s->n<1 || s->p<1 || s->r>s->n || s->r>s->p ||
       !s->s || !s->u || !s->v || !m->feature) return 0;
   for (j=0;j<s->r;j++) {
      if (!isfinite(s->s[j]) || s->s[j]<0 || (j && s->s[j]>s->s[j-1])) return 0;
      for (i=0;i<s->n;i++) if (!isfinite(s->u[(size_t)i*s->r+j])) return 0;
      for (i=0;i<s->p;i++) if (!isfinite(s->v[(size_t)i*s->r+j])) return 0;
   }
   return s->s[0]>0;
}

static double pls_column_dot(const double *a, int stride_a, int ia,
   const double *b, int stride_b, int ib, int n)
{
   double sum=0;
   int i;
   for (i=0;i<n;i++) sum+=a[(size_t)i*stride_a+ia]*b[(size_t)i*stride_b+ib];
   return sum;
}

void THD_pls_alignment_free(THD_pls_alignment *a)
{
   if (!a) return;
   free(a->source); free(a->sign); free(a->flags); free(a->similarity); free(a->margin); free(a);
}

/* Test an individual LV against the FULL thin spectrum, including modes that
   were discarded by the rank cutoff. A boundary tie is still a degeneracy. */
int THD_pls_singular_gap(const THD_svd *svd, int component, int other,
                        double tolerance)
{
   return component != other &&
          fabs(svd->s[component] - svd->s[other]) <= tolerance * svd->s[0];
}

/* Mark each retained reference LV whose direction is not individually unique. */
void THD_pls_reference_flags(const THD_svd *svd, double tolerance, int *flags)
{
   int component, other;
   for (component = 0; component < svd->rank; component++) {
      flags[component] = 0;
      for (other = 0; other < svd->r; other++)
         if (THD_pls_singular_gap(svd, component, other, tolerance))
            flags[component] = THD_PLS_ALIGN_REFERENCE_GAP;
   }
}

/* Correlate projected X/Y scores within one held-out cell using centered
   online moments. Never pool independently oriented LVs across folds. */
double THD_pls_score_correlation(const THD_pls_design *d, int n,
   const int *rows, int k, const double *xs, const double *ys,
   int cell, int component, int *count)
{
   int row;
   double mean_x = 0, mean_y = 0, xx = 0, yy = 0, xy = 0;
   *count = 0;
   for (row = 0; row < n; row++) if (d->row_cell[rows[row]] == cell) {
      double x = xs[(size_t)row * k + component];
      double y = ys[(size_t)row * k + component];
      double dx = x - mean_x, dy = y - mean_y;
      (*count)++;
      mean_x += dx / (*count);
      mean_y += dy / (*count);
      xx += dx * (x - mean_x);
      yy += dy * (y - mean_y);
      xy += dx * (y - mean_y);
   }
   return *count >= 2 && xx > 0 && yy > 0 ?
      fmax(-1., fmin(1., xy / sqrt(xx) / sqrt(yy))) : NAN;
}

/* Apply a prespecified task contrast to held-out cell means within one group.
   Every condition must have a test row, even when its contrast weight is zero. */
double THD_pls_score_contrast(const THD_pls_design *d,
   const THD_pls_contrasts *contrast, int n, const int *rows, int k,
   const double *xs, int group, int column, int component, int *complete)
{
   int cell, row;
   double effect = 0;
   *complete = 1;
   for (cell = group * d->ncondition; cell < (group + 1) * d->ncondition; cell++) {
      double mean = 0;
      int count = 0;
      for (row = 0; row < n; row++) if (d->row_cell[rows[row]] == cell) {
         count++;
         mean += (xs[(size_t)row * k + component] - mean) / count;
      }
      if (!count) *complete = 0;
      effect += contrast->coefficient[(size_t)cell * contrast->k + column] * mean;
   }
   return effect;
}

/* Compare matched directions in their original coordinates. Missing features
   contribute zero; there is no intersection-based renormalization/refitting. */
void THD_pls_aligned_cosines(const THD_pls_model *reference,
   const THD_pls_model *draw, const THD_pls_alignment *match,
   int component, double *u_cosine, double *v_cosine)
{
   int row, left, right, source;
   *u_cosine = *v_cosine = NAN;
   if (!match || match->flags[component]) return;
   source = match->source[component];
   *u_cosine = *v_cosine = 0;
   for (row = 0; row < reference->svd->n; row++)
      *u_cosine += reference->svd->u[(size_t)row * reference->svd->r + component] *
                   draw->svd->u[(size_t)row * draw->svd->r + source] * match->sign[component];
   /* Merge the sorted original-feature indices without allocating a padded V. */
   for (left = right = 0; left < reference->p && right < draw->p;) {
      if (reference->feature[left] < draw->feature[right]) left++;
      else if (reference->feature[left] > draw->feature[right]) right++;
      else {
         *v_cosine += reference->svd->v[(size_t)left * reference->svd->r + component] *
                      draw->svd->v[(size_t)right * draw->svd->r + source] * match->sign[component];
         left++;
         right++;
      }
   }
}

THD_pls_alignment *THD_pls_align(const THD_pls_model *m,
   const THD_pls_model *draw, double gap_tol, double match_tol, char *err, int nerr)
{
   THD_pls_alignment *a=NULL;
   const THD_svd *ref,*fit;
   double *score=NULL,best,alternative;
   int *other=NULL,*selected=NULL,k,l,i,j,ok=0;
   if (!pls_alignment_model(m) || !pls_alignment_model(draw) ||
       !isfinite(gap_tol) || gap_tol<0 || gap_tol>=1 ||
       !isfinite(match_tol) || match_tol<0 || match_tol>=1 ||
       m->mode!=draw->mode || m->normalization!=draw->normalization ||
       m->ninput!=draw->ninput || m->q!=draw->q || m->ncell!=draw->ncell ||
       m->ncondition!=draw->ncondition || m->p!=draw->p ||
       m->svd->n!=draw->svd->n || m->svd->rank>draw->svd->rank) {
      pls_error(err,nerr,"invalid/incompatible alignment models or tolerances"); return NULL;
   }
   for (i=0;i<m->p;i++) if (m->feature[i]!=draw->feature[i]) {
      pls_error(err,nerr,"alignment feature coordinates differ"); return NULL;
   }
   ref=m->svd; fit=draw->svd; k=ref->rank; l=fit->rank;
   /* Edge IDs used by the assignment exclusion must fit in int. */
   if (l==INT_MAX || k>INT_MAX/l) { pls_error(err,nerr,"alignment dimension overflow"); return NULL; }
   a=calloc(1,sizeof(*a)); score=pls_array(k,l,sizeof(double));
   other=pls_array(k,1,sizeof(int)); selected=pls_array(fit->r,1,sizeof(int));
   if (a) {
      a->k=k; a->source=pls_array(k,1,sizeof(int)); a->sign=pls_array(k,1,sizeof(int));
      a->flags=pls_array(k,1,sizeof(int)); a->similarity=pls_array(k,1,sizeof(double));
      a->margin=pls_array(k,1,sizeof(double));
   }
   if (!a || !score || !other || !selected || !a->source || !a->sign ||
       !a->flags || !a->similarity || !a->margin) goto allocation;
   for (i=0;i<k;i++) for (j=0;j<l;j++) {
      score[(size_t)i*l+j]=.5*(pls_column_dot(ref->u,ref->r,i,fit->u,fit->r,j,ref->n)+
                                     pls_column_dot(ref->v,ref->r,i,fit->v,fit->r,j,ref->p));
      if (!isfinite(score[(size_t)i*l+j])) {
         pls_error(err,nerr,"nonfinite alignment similarity"); goto cleanup;
      }
   }
   if (!pls_assignment(score,k,l,-1,a->source,&best)) goto allocation;
   a->subspace_valid=1;
   for (i=0;i<k;i++) selected[a->source[i]]=1;
   for (i=0;i<k;i++) {
      int column=a->source[i];
      double joint=score[(size_t)i*l+column];
      a->sign[i]=joint<0?-1:1; a->similarity[i]=fabs(joint);
      if (!pls_assignment(score,k,l,i*l+column,other,&alternative)) goto allocation;
      a->margin[i]=fmax(0,best-alternative);
      if (a->similarity[i]<=match_tol || a->margin[i]<=match_tol)
         a->flags[i]|=THD_PLS_ALIGN_AMBIGUOUS;
      for (j=0;j<ref->r;j++) if (THD_pls_singular_gap(ref,i,j,gap_tol)) {
         a->flags[i]|=THD_PLS_ALIGN_REFERENCE_GAP;
         if (j>=k) a->subspace_valid=0;
      }
      for (j=0;j<fit->r;j++) if (THD_pls_singular_gap(fit,column,j,gap_tol)) {
         a->flags[i]|=THD_PLS_ALIGN_DRAW_GAP;
         if (!selected[j]) a->subspace_valid=0;
      }
   }
   /* Edge ambiguity may only exchange modes within the same subspace. To
      detect ANY equally good selected-space alternative, forbid each selected
      column entirely; checking one tied alternative per edge is insufficient. */
   if (k<l) for (i=0;i<k;i++) {
      if (!pls_assignment(score,k,l,-2-a->source[i],other,&alternative)) goto allocation;
      if (best-alternative<=match_tol) a->subspace_valid=0;
   }
   a->subspace_u=a->subspace_v=NAN;
   if (a->subspace_valid) {
      double su=0,sv=0;
      for (i=0;i<k;i++) for (j=0;j<k;j++) {
         double du=pls_column_dot(ref->u,ref->r,i,fit->u,fit->r,a->source[j],ref->n);
         double dv=pls_column_dot(ref->v,ref->r,i,fit->v,fit->r,a->source[j],ref->p);
         su+=du*du; sv+=dv*dv;
      }
      a->subspace_u=fmin(1.,su/k); a->subspace_v=fmin(1.,sv/k);
   }
   ok=1; goto cleanup;
allocation:
   pls_error(err,nerr,"cannot allocate alignment workspace");
cleanup:
   free(score); free(other); free(selected);
   if (!ok) { THD_pls_alignment_free(a); a=NULL; }
   return a;
}

/* Pad only factor coordinates, borrowing all other model state. The ordinary
   alignment routine still checks spectra and flags individual degeneracies. */
THD_pls_alignment *THD_pls_align_features(const THD_pls_model *reference,
   const THD_pls_model *draw, double gap_tol, double match_tol, char *err, int nerr)
{
   THD_pls_model models[2]; THD_svd factors[2];
   const THD_pls_model *input[2]={reference,draw};
   THD_pls_alignment *result=NULL;
   double *v[2]={NULL,NULL}; int *features=NULL,b,i,j;
   if (!pls_alignment_model(reference) || !pls_alignment_model(draw) ||
       reference->ninput<1 || reference->ninput!=draw->ninput) {
      pls_error(err,nerr,"invalid split-half feature coordinates"); return NULL;
   }
   features=pls_array(reference->ninput,1,sizeof(int));
   if (!features) { pls_error(err,nerr,"cannot allocate split-half feature axis"); return NULL; }
   for (i=0;i<reference->ninput;i++) features[i]=i;
   for (b=0;b<2;b++) {
      const THD_pls_model *m=input[b];
      models[b]=*m; factors[b]=*m->svd;
      v[b]=pls_array(m->ninput,m->svd->r,sizeof(double));
      if (!v[b]) { pls_error(err,nerr,"cannot allocate split-half factor coordinates"); goto cleanup; }
      for (i=0;i<m->p;i++) {
         if (m->feature[i]<0 || m->feature[i]>=m->ninput || (i && m->feature[i]<=m->feature[i-1])) {
            pls_error(err,nerr,"invalid split-half feature mapping"); goto cleanup;
         }
         for (j=0;j<m->svd->r;j++) v[b][(size_t)m->feature[i]*m->svd->r+j]=m->svd->v[(size_t)i*m->svd->r+j];
      }
      models[b].p=m->ninput; models[b].feature=features; models[b].svd=&factors[b];
      factors[b].p=m->ninput; factors[b].v=v[b];
   }
   result=THD_pls_align(&models[0],&models[1],gap_tol,match_tol,err,nerr);
cleanup:
   free(v[0]); free(v[1]); free(features); return result;
}

void THD_pls_bootstrap_free(THD_pls_bootstrap *r)
{
   if (!r) return;
   free(r->status); free(r->mode_count); free(r->mode_flags);
   free(r->mean); free(r->se); free(r->bsr); free(r->valid);
   free(r->u_low); free(r->u_high); free(r->u_valid); free(r->u_cosine);
   free(r->u_flags); free(r->tail_unresolved); free(r->inner_flags);
   free(r->inner_count); free(r->inner_status); free(r->calibrated_level); free(r);
}

/* Finite aligned unit saliences only; never sort unfilled/degenerate draws. */
static int pls_double_compare(const void *a, const void *b)
{
   double x=*(const double *)a,y=*(const double *)b;
   return (x>y)-(x<y);
}

/* Pointwise percentile convention (linear/type 7): interpolate between
   adjacent order statistics at zero-based index (n-1)*probability. Sorted
   samples are finite, n>=2, and probability is in [0,1]. */
static double pls_percentile(const double *sorted, int n, double probability)
{
   double h=(n-1)*probability;
   int lo=(int)h;
   if (lo>=n-1) return sorted[n-1];
   return sorted[lo]+(h-lo)*(sorted[lo+1]-sorted[lo]);
}

/* Match both factors once per draw. Stream V moments and retain only the
   smaller U block for exact empirical percentiles; finalize both sides using
   the same strict mode-validity decision. */
THD_pls_bootstrap *THD_pls_bootstrap_run(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int nb,
   const int *subjects, double gap_tol, double match_tol, char *err, int nerr)
{
   return THD_pls_bootstrap_run_interval(d,m,x,y,nb,subjects,gap_tol,match_tol,
      THD_PLS_INTERVAL_PERCENTILE,err,nerr);
}

/* Squared chord of jointly signed unit U columns. Clamping only removes
   unit-vector roundoff outside [0,4]; calibration levels are never clipped. */
static double pls_u_distance(const THD_pls_model *ref, int column,
   const THD_pls_model *fit, int source, int sign)
{
   int i; double value=0;
   for (i=0;i<ref->svd->n;i++) {
      double delta=sign*fit->svd->u[(size_t)i*fit->svd->r+source]-
         ref->svd->u[(size_t)i*ref->svd->r+column];
      value+=delta*delta;
   }
   return fmax(0.,fmin(4.,value));
}

/* Exact inverse of a finite, sorted type-7 radius distribution. Equality
   chooses the first tied order statistic; outside support returns infinity. */
static double pls_required_level(const double *sorted, int n, double error)
{
   int lo=0,hi=n;
   while (lo<hi) {
      int mid=lo+(hi-lo)/2;
      if (sorted[mid]<error) lo=mid+1; else hi=mid;
   }
   if (!lo) return 0;
   if (lo==n) return INFINITY;
   return (lo-1+(error-sorted[lo-1])/(sorted[lo]-sorted[lo-1]))/(n-1);
}

/* Evaluate every inner refit for one outer parent. Parent data retain the
   original destination identities, including duplicated subject positions.
   Local flags/counts are mapped through the outer assignment to observed
   modes. A failed outer parent has no usable assignment: all mapped flags=8,
   but inner status counts still record all fits. Scratch is owned locally. */
static int pls_nested_parent(const THD_pls_design *d, const THD_pls_model *m,
   const float *x, const float *y, const int *outer, const THD_pls_model *parent,
   const THD_pls_alignment *assignment, int ni, const int *inner,
   double gap_tol, double match_tol, const double *errors, double *levels,
   int *flags, int *counts, int *statuses, char *err, int nerr)
{
   int i,j,t,k=m->svd->rank,pr=parent?parent->svd->rank:0,ok=0;
   int *rows=NULL;
   float *px=NULL,*py=NULL;
   double *samples=NULL;
   THD_pls_model fallback=*m,*fit=NULL;
   THD_svd zero=*m->svd;
   THD_pls_alignment *a=NULL;
   char detail[512]="";
   zero.rank=0; fallback.svd=&zero;
   if (!parent) parent=&fallback;
   rows=pls_array(d->nrow,1,sizeof(int));
   px=pls_array(d->nrow,m->ninput,sizeof(float));
   if (y) py=pls_array(d->nrow,m->q,sizeof(float));
   samples=pls_array(ni,k,sizeof(double));
   if (!rows || !px || (y && !py) || !samples) {
      pls_error(err,nerr,"cannot allocate nested parent scratch"); goto cleanup;
   }
   if (!THD_pls_bootstrap_rows(d,1,outer,rows,err,nerr)) goto cleanup;
   for (i=0;i<d->nrow;i++) {
      memcpy(px+(size_t)i*m->ninput,x+(size_t)rows[i]*m->ninput,(size_t)m->ninput*sizeof(float));
      if (y) memcpy(py+(size_t)i*m->q,y+(size_t)rows[i]*m->q,(size_t)m->q*sizeof(float));
   }
   for (j=0;j<k;j++) { levels[j]=INFINITY; if (!assignment) flags[j]=THD_PLS_ALIGN_REFIT_FAILED; }
   for (t=0;t<ni;t++) {
      int status=pls_bootstrap_fit(d,parent,px,py,inner+(size_t)t*d->nsubject,
         &fit,1,detail,sizeof(detail));
      if (status==THD_PLS_BOOT_ERROR) {
         pls_error(err,nerr,"inner draw %d: %s",t+1,detail); goto cleanup;
      }
      statuses[status]++;
      if (assignment) {
         if (status || !pr) {
            for (j=0;j<k;j++) flags[j]|=THD_PLS_ALIGN_REFIT_FAILED;
         } else {
            a=THD_pls_align(parent,fit,gap_tol,match_tol,detail,sizeof(detail));
            if (!a) { pls_error(err,nerr,"inner draw %d: %s",t+1,detail); goto cleanup; }
            for (j=0;j<k;j++) {
               int source=assignment->source[j];
               flags[j]|=a->flags[source];
               if (!a->flags[source]) counts[j]++;
               samples[(size_t)j*ni+t]=pls_u_distance(parent,source,fit,a->source[source],a->sign[source]);
            }
         }
      }
      THD_pls_alignment_free(a); a=NULL; THD_pls_free(fit); fit=NULL;
   }
   for (j=0;j<k;j++) if (assignment && !flags[j] && counts[j]==ni) {
      qsort(samples+(size_t)j*ni,ni,sizeof(double),pls_double_compare);
      levels[j]=pls_required_level(samples+(size_t)j*ni,ni,errors[j]);
   }
   ok=1;
cleanup:
   THD_pls_alignment_free(a); THD_pls_free(fit);
   free(rows); free(px); free(py); free(samples); return ok;
}

/* Shared outer streaming engine. Nested scalar diagnostics are separate from
   outer V moments, so an unavailable calibrated region never changes a BSR. */
static THD_pls_bootstrap *pls_bootstrap_run(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int nb,
   const int *subjects, double gap_tol, double match_tol, int interval_method,
   int ni, const int *inner, char *err, int nerr);

THD_pls_bootstrap *THD_pls_bootstrap_run_nested(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int nb,
   const int *outer, int ni, const int *inner, double gap_tol, double match_tol,
   char *err, int nerr)
{
   return pls_bootstrap_run(d,m,x,y,nb,outer,gap_tol,match_tol,
      THD_PLS_INTERVAL_NESTED,ni,inner,err,nerr);
}

THD_pls_bootstrap *THD_pls_bootstrap_run_interval(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int nb,
   const int *subjects, double gap_tol, double match_tol, int interval_method,
   char *err, int nerr)
{
   if (interval_method==THD_PLS_INTERVAL_NESTED) {
      pls_error(err,nerr,"nested calibration requires explicit inner mappings"); return NULL;
   }
   return pls_bootstrap_run(d,m,x,y,nb,subjects,gap_tol,match_tol,interval_method,0,NULL,err,nerr);
}

/* Same refits/moments for either U interval method. Cone samples are scalar
   angular errors, retaining neither large V maps nor whole U vectors. */
static THD_pls_bootstrap *pls_bootstrap_run(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int nb,
   const int *subjects, double gap_tol, double match_tol, int interval_method,
   int ni, const int *inner, char *err, int nerr)
{
   THD_pls_bootstrap *r=NULL;
   THD_pls_model *fit=NULL;
   THD_pls_alignment *a=NULL;
   double *u_samples=NULL,*levels=NULL,*outer_error=NULL,*parent_levels=NULL;
   const size_t u_budget=256u*1024u*1024u; /* bytes, excluding returned summaries */
   int ib=0,i,j,k,sample_rows,cone,nested=interval_method==THD_PLS_INTERVAL_NESTED,ok=0; char detail[512]="";
   if (!d || !pls_alignment_model(m) || !subjects || nb<2 ||
       (size_t)nb>SIZE_MAX/sizeof(int)/(size_t)d->nsubject ||
       !isfinite(gap_tol) || gap_tol<0 || gap_tol>=1 ||
       !isfinite(match_tol) || match_tol<0 || match_tol>=1 ||
       (interval_method!=THD_PLS_INTERVAL_PERCENTILE && interval_method!=THD_PLS_INTERVAL_CONE && !nested) ||
       (nested && (ni<2 || !inner || (size_t)nb>SIZE_MAX/sizeof(int)/(size_t)ni/(size_t)d->nsubject))) {
      pls_error(err,nerr,"invalid bootstrap summary configuration"); return NULL;
   }
   k=m->svd->rank;
   cone=interval_method!=THD_PLS_INTERVAL_PERCENTILE;
   sample_rows=cone?1:m->svd->n;
   if ((size_t)nb>u_budget/sizeof(double)/(size_t)sample_rows/(size_t)k) {
      pls_error(err,nerr,"bootstrap U samples exceed 256 MiB budget; request fewer draws"); return NULL;
   }
   if (nested) {
      /* Count scalar samples, parent scratch and nested diagnostics before
         allocating them. Subtract bounded terms to avoid product/sum overflow.
         Existing returned U/V summary arrays are outside this sample budget. */
      size_t per_mode=3*sizeof(double)+2*sizeof(int),per_draw,remaining;
      if ((size_t)k>u_budget/per_mode) {
         pls_error(err,nerr,"nested scalar samples/diagnostics exceed 256 MiB budget"); return NULL;
      }
      remaining=u_budget-per_mode*(size_t)k;
      per_draw=(2*sizeof(double)+2*sizeof(int))*(size_t)k+5*sizeof(int);
      if ((size_t)nb>remaining/per_draw) {
         pls_error(err,nerr,"nested scalar samples/diagnostics exceed 256 MiB budget"); return NULL;
      }
      remaining-=(size_t)nb*per_draw;
      if ((size_t)ni>remaining/sizeof(double)/(size_t)k) {
         pls_error(err,nerr,"nested scalar samples/diagnostics exceed 256 MiB budget"); return NULL;
      }
   }
   r=calloc(1,sizeof(*r));
   if (r) {
      r->nboot=nb; r->p=m->p; r->k=k; r->u_rows=m->svd->n;
      r->interval_method=interval_method;
      r->status=pls_array(nb,1,sizeof(int)); r->mode_count=pls_array(k,1,sizeof(int));
      r->mode_flags=pls_array(k,1,sizeof(int));
      r->mean=pls_array(m->p,k,sizeof(double)); r->se=pls_array(m->p,k,sizeof(double));
      r->bsr=pls_array(m->p,k,sizeof(double)); r->valid=pls_array(m->p,k,sizeof(unsigned char));
      r->u_low=pls_array(r->u_rows,k,sizeof(double));
      r->u_high=pls_array(r->u_rows,k,sizeof(double));
      r->u_valid=pls_array(r->u_rows,k,sizeof(unsigned char));
      if (cone) r->u_cosine=pls_array(k,1,sizeof(double));
      u_samples=pls_array((size_t)sample_rows*k,nb,sizeof(double));
      if (nested) {
         r->ninner=ni; r->u_flags=pls_array(k,1,sizeof(int));
         r->tail_unresolved=pls_array(k,1,sizeof(int));
         r->calibrated_level=pls_array(k,1,sizeof(double));
         r->inner_flags=pls_array(nb,k,sizeof(int));
         r->inner_count=pls_array(nb,k,sizeof(int));
         r->inner_status=pls_array(nb,4,sizeof(int));
         levels=pls_array(nb,k,sizeof(double));
         outer_error=pls_array(k,1,sizeof(double)); parent_levels=pls_array(k,1,sizeof(double));
      }
   }
   if (!r || !r->status || !r->mode_count || !r->mode_flags || !r->mean ||
       !r->se || !r->bsr || !r->valid || !r->u_low || !r->u_high || !r->u_valid || !u_samples ||
       (cone && !r->u_cosine) ||
       (nested && (!r->u_flags || !r->tail_unresolved || !r->calibrated_level || !r->inner_flags ||
        !r->inner_count || !r->inner_status || !levels || !outer_error || !parent_levels))) {
      pls_error(detail,sizeof(detail),"cannot allocate bootstrap moments"); goto cleanup;
   }
   /* se temporarily holds the Welford M2 accumulator, avoiding another p*k
      array. Every finalization path either converts it to SD or writes NaN. */
   for (ib=0;ib<nb;ib++) {
      int status=pls_bootstrap_fit(d,m,x,y,subjects+(size_t)ib*d->nsubject,&fit,nested,detail,sizeof(detail));
      if (status==THD_PLS_BOOT_ERROR) goto cleanup;
      r->status[ib]=status; r->refit_count[status]++;
      if (nested) {
         if (!status) {
            a=THD_pls_align(m,fit,gap_tol,match_tol,detail,sizeof(detail));
            if (!a) goto cleanup;
            for (j=0;j<k;j++) outer_error[j]=pls_u_distance(m,j,fit,a->source[j],a->sign[j]);
         }
         if (!pls_nested_parent(d,m,x,y,subjects+(size_t)ib*d->nsubject,fit,a,ni,
               inner+(size_t)ib*ni*d->nsubject,gap_tol,match_tol,outer_error,parent_levels,
               r->inner_flags+(size_t)ib*k,r->inner_count+(size_t)ib*k,
               r->inner_status+(size_t)ib*4,detail,sizeof(detail))) goto cleanup;
         for (j=0;j<k;j++) {
            levels[(size_t)j*nb+ib]=parent_levels[j];
            r->u_flags[j]|=r->inner_flags[(size_t)ib*k+j];
         }
      }
      if (status!=THD_PLS_BOOT_OK) {
         for (j=0;j<k;j++) r->mode_flags[j]|=THD_PLS_ALIGN_REFIT_FAILED;
         THD_pls_free(fit); fit=NULL;
         continue;
      }
      if (!a) a=THD_pls_align(m,fit,gap_tol,match_tol,detail,sizeof(detail));
      if (!a) goto cleanup;
      if (a->subspace_valid) {
         r->subspace_count++;
         r->subspace_u+=(a->subspace_u-r->subspace_u)/r->subspace_count;
         r->subspace_v+=(a->subspace_v-r->subspace_v)/r->subspace_count;
      }
      for (j=0;j<k;j++) {
         r->mode_flags[j]|=a->flags[j];
         if (a->flags[j]) continue;
         r->mode_count[j]++;
         /* Coordinate-major storage makes each eventual sort contiguous.
            Unfilled draw slots are never read unless ALL draws were valid. */
         if (cone) {
            double distance2=0;
            for (i=0;i<r->u_rows;i++) {
               double delta=a->sign[j]*fit->svd->u[(size_t)i*fit->svd->r+a->source[j]]-
                  m->svd->u[(size_t)i*m->svd->r+j];
               distance2+=delta*delta;
            }
            /* For unit vectors cos(theta)=1-||u*-u||^2/2. This form preserves
               exactly zero angular error for identical factors; a dot product
               can turn unit-norm rounding into a spurious tiny cone. */
            u_samples[(size_t)j*nb+ib]=nested?outer_error[j]:fmax(-1.,fmin(1.,1.-.5*distance2));
         } else {
            for (i=0;i<r->u_rows;i++)
               u_samples[((size_t)i*k+j)*nb+ib]=a->sign[j]*fit->svd->u[(size_t)i*fit->svd->r+a->source[j]];
         }
         for (i=0;i<m->p;i++) {
            size_t ix=(size_t)i*k+j;
            double value=a->sign[j]*fit->svd->v[(size_t)i*fit->svd->r+a->source[j]];
            double delta=value-r->mean[ix];
            r->mean[ix]+=delta/r->mode_count[j];
            r->se[ix]+=delta*(value-r->mean[ix]);
         }
      }
      THD_pls_alignment_free(a); a=NULL; THD_pls_free(fit); fit=NULL;
   }
   if (!r->subspace_count) r->subspace_u=r->subspace_v=NAN;
   if (cone) for (j=0;j<k;j++) {
      r->u_cosine[j]=NAN;
      if (nested) {
         r->u_flags[j]|=r->mode_flags[j];
         r->calibrated_level[j]=NAN;
         /* A numerically unidentified mode has no calibration target. Do
            not mislabel that failure as insufficient empirical tail support. */
         if (r->u_flags[j]) continue;
         qsort(levels+(size_t)j*nb,nb,sizeof(double),pls_double_compare);
         r->calibrated_level[j]=levels[(size_t)j*nb+(size_t)ceil(.95*nb)-1];
         r->tail_unresolved[j]=!isfinite(r->calibrated_level[j]);
         if (r->u_flags[j] || r->tail_unresolved[j]) continue;
      }
      if (r->mode_count[j]!=nb || r->mode_flags[j]) continue;
      qsort(u_samples+(size_t)j*nb,nb,sizeof(double),pls_double_compare);
      r->u_cosine[j]=nested?1.-.5*pls_percentile(u_samples+(size_t)j*nb,nb,r->calibrated_level[j]):
         pls_percentile(u_samples+(size_t)j*nb,nb,.05);
   }
   for (i=0;i<r->u_rows;i++) for (j=0;j<k;j++) {
      size_t ix=(size_t)i*k+j;
      r->u_low[ix]=r->u_high[ix]=NAN;
      if (r->mode_count[j]!=nb || r->mode_flags[j] ||
          (nested && (r->u_flags[j] || r->tail_unresolved[j]))) continue;
      if (cone) {
         double center=fmax(-1.,fmin(1.,m->svd->u[(size_t)i*m->svd->r+j]));
         double c=r->u_cosine[j],radius=sqrt((1.-center)*(1.+center)*(1.-c)*(1.+c));
         /* A coordinate pole inside the cap attains +/-1. Otherwise its
            extremum lies on the cap boundary in the center/pole plane. */
         r->u_low[ix]=(-center>=c)?-1.:center*c-radius;
         r->u_high[ix]=(center>=c)?1.:center*c+radius;
      } else {
         double *sample=u_samples+ix*nb;
         qsort(sample,nb,sizeof(double),pls_double_compare);
         r->u_low[ix]=pls_percentile(sample,nb,.025);
         r->u_high[ix]=pls_percentile(sample,nb,.975);
      }
      r->u_valid[ix]=1;
   }
   for (j=0;j<k;j++) for (i=0;i<m->p;i++) {
      size_t ix=(size_t)i*k+j;
      r->bsr[ix]=NAN;
      if (r->mode_count[j]!=nb || r->mode_flags[j]) {
         r->mean[ix]=r->se[ix]=NAN; continue;
      }
      if (!isfinite(r->se[ix]) || r->se[ix]<0) {
         pls_error(detail,sizeof(detail),"invalid bootstrap second moment"); goto cleanup;
      }
      r->se[ix]=sqrt(r->se[ix]/(nb-1));
      if (r->se[ix]>0) {
         r->bsr[ix]=m->svd->v[(size_t)i*m->svd->r+j]/r->se[ix];
         r->valid[ix]=isfinite(r->bsr[ix]);
         if (!r->valid[ix]) r->bsr[ix]=NAN;
      }
   }
   ok=1;
cleanup:
   free(u_samples); free(levels); free(outer_error); free(parent_levels);
   THD_pls_alignment_free(a); THD_pls_free(fit);
   if (!ok) {
      if (ib<nb) pls_error(err,nerr,"bootstrap draw %d: %s",ib+1,detail);
      else pls_error(err,nerr,"bootstrap summary: %s",detail);
      THD_pls_bootstrap_free(r); r=NULL;
   }
   return r;
}

/* Upper-tail ties are relative to statistic magnitude, preserving changes of
   measurement units. No positive absolute floor merges tiny nonzero effects
   with a zero null statistic. The multiplier covers ordinary SVD roundoff. */
static int pls_null_exceeds(double value, double observed)
{
   return value>=observed || observed-value<=64*DBL_EPSILON*fmax(value,observed);
}

/* Interval for k/B, the probability of exceeding the fixed observed statistic
   under uniform random relabeling. Wilson avoids zero-width intervals at k=0
   and k=B. The add-one reported p-value is a separate quantity. */
static void pls_mc_interval(int k, int b, double *tail, double *low, double *high)
{
   const double z=1.959963984540054; /* standard normal 97.5th percentile */
   double den=1+z*z/b, center, half;
   *tail=(double)k/b;
   center=(*tail+z*z/(2.0*b))/den;
   half=z*sqrt(*tail*(1-*tail)/b+z*z/(4.0*b*b))/den;
   *low=k==0?0:fmax(0,center-half);
   *high=k==b?1:fmin(1,center+half);
}

/* The full spectrum enters the omnibus norm, regardless of reporting rank.
   hypot guards the intermediate norm; unrepresentable squared norms fail. */
static int pls_null_statistics(const THD_pls_model *m, double *stats,
   char *err, int nerr)
{
   double norm=0; int k;
   for (k=0;k<m->svd->r;k++) norm=hypot(norm,m->svd->s[k]);
   stats[0]=norm*norm; stats[1]=m->svd->s[0];
   if (!isfinite(stats[0]) || !isfinite(stats[1]) || stats[1]<0)
      return pls_error(err,nerr,"nonfinite/unrepresentable null statistic");
   return 1;
}

/* Check original-row bijections before indexing any matrix. Behavioral source
   subjects must be identical across every condition of a destination subject;
   merely keeping each condition in its cell would break repeated profiles. */
static int pls_null_rows(const THD_pls_design *d, int mode, const int *rows,
   int identity, int *seen, char *err, int nerr)
{
   int i,src;
   for (i=0;i<d->nrow;i++) seen[i]=0;
   for (i=0;i<d->nrow;i++) {
      src=rows[i];
      if (src<0 || src>=d->nrow || seen[src] || (identity && src!=i))
         return pls_error(err,nerr,"invalid/repeated source or nonidentity at row %d",i+1);
      seen[src]=1;
   }
   for (i=0;i<d->nrow;i++) {
      src=rows[i];
      if (mode==THD_PLS_TASK) {
         if (d->row_subject[src]!=d->row_subject[i])
            return pls_error(err,nerr,"task mapping crosses subjects at row %d",i+1);
      } else {
         int first=d->subject_rows[(size_t)d->row_subject[i]*d->ncondition];
         if (d->row_cell[src]!=d->row_cell[i] || d->row_subject[src]!=d->row_subject[rows[first]])
            return pls_error(err,nerr,"behavior mapping breaks group/condition/profile at row %d",i+1);
      }
   }
   return 1;
}

void THD_pls_null_free(THD_pls_null *result)
{
   if (!result) return;
   free(result->statistics); free(result);
}

THD_pls_null *THD_pls_permutation_test(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int np,
   const int *rows, int exact, char *err, int nerr)
{
   THD_pls_null *result=NULL;
   THD_pls_model *fit=NULL;
   float *work=NULL; int *seen=NULL;
   int ip=0,i,j,width,task,ok=0; char detail[512]="";
   if (!d || !m || !m->svd || m->svd->r<1 || !rows || np<1 ||
       (exact!=0 && exact!=1) || (!exact && np<2) || m->nrow!=d->nrow ||
       m->ncell!=d->ncell || m->ncondition!=d->ncondition ||
       (m->mode!=THD_PLS_BEHAVIOR && m->mode!=THD_PLS_TASK) ||
       (size_t)np>SIZE_MAX/sizeof(int)/(size_t)d->nrow) {
      pls_error(err,nerr,"invalid permutation-test configuration"); return NULL;
   }
   task=m->mode==THD_PLS_TASK; width=task?m->ninput:m->q;
   if ((task && y) || !pls_finite(x,d->nrow,m->ninput,"X",err,nerr) ||
       (!task && !pls_finite(y,d->nrow,m->q,"Y",err,nerr))) {
      if (task && y) pls_error(err,nerr,"task permutation test does not accept Y");
      return NULL;
   }
   result=calloc(1,sizeof(*result));
   seen=pls_array(d->nrow,1,sizeof(int)); work=pls_array(d->nrow,width,sizeof(float));
   if (result) result->statistics=pls_array(np,2,sizeof(double));
   if (!result || !seen || !work || !result->statistics) {
      pls_error(detail,sizeof(detail),"cannot allocate permutation evaluation"); goto cleanup;
   }
   result->nperm=np; result->is_exact=exact;
   /* Validate the entire supplied set before fitting or returning any counts. */
   for (ip=0;ip<np;ip++) if (!pls_null_rows(d,m->mode,rows+(size_t)ip*d->nrow,
         ip==0,seen,detail,sizeof(detail))) goto cleanup;
   ip=0;
   if (!pls_null_statistics(m,result->statistics,detail,sizeof(detail))) goto cleanup;
   for (ip=1;ip<np;ip++) {
      const float *input=task?x:y;
      for (i=0;i<d->nrow;i++) for (j=0;j<width;j++)
         work[(size_t)i*width+j]=input[(size_t)rows[(size_t)ip*d->nrow+i]*width+j];
      fit=task ? THD_pls_task_fit(d,work,m->ninput,m->rank_tol,detail,sizeof(detail))
               : THD_pls_behavior_fit(d,x,m->ninput,work,m->q,m->normalization,m->rank_tol,detail,sizeof(detail));
      if (!fit) goto cleanup;
      /* X never moves in behavioral mode, so its constant-feature selection
         is invariant. Task retains every feature. Assert both invariants. */
      if (fit->p!=m->p) { pls_error(detail,sizeof(detail),"feature set changed"); goto cleanup; }
      for (j=0;j<m->p;j++) if (fit->feature[j]!=m->feature[j]) {
         pls_error(detail,sizeof(detail),"feature set changed"); goto cleanup;
      }
      if (!pls_null_statistics(fit,result->statistics+(size_t)ip*2,detail,sizeof(detail))) goto cleanup;
      THD_pls_free(fit); fit=NULL;
   }
   for (j=0;j<2;j++) {
      for (ip=0;ip<np;ip++) if (pls_null_exceeds(result->statistics[(size_t)ip*2+j],result->statistics[j]))
         result->count[j]++;
      result->p[j]=(double)result->count[j]/np;
      result->mc_tail[j]=result->mc_low[j]=result->mc_high[j]=NAN;
      if (!exact) pls_mc_interval(result->count[j]-1,np-1,&result->mc_tail[j],&result->mc_low[j],&result->mc_high[j]);
   }
   ok=1;
cleanup:
   THD_pls_free(fit); free(seen); free(work);
   if (!ok) {
      pls_error(err,nerr,"permutation arrangement %d: %s",ip+1,detail);
      THD_pls_null_free(result); result=NULL;
   }
   return result;
}
