/* Dataset-independent behavioral/task PLSC. Matrix definitions and the independent
   reference implementation are in pmolfese/tests/pls_audit/oracle.py.
   PLSC is a single cross-block SVD; this does not implement PLS regression. */
#include "thd_pls.h"
#include <limits.h>
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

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
