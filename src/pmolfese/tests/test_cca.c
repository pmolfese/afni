/* Analytic fit/project contracts, including allocation-failure cleanup.
   Instrument only thd_cca allocations; the independently tested SVD is linked. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int alloc_call, fail_call, live;
static void *test_calloc(size_t n, size_t size)
{
   void *p;
   if (++alloc_call==fail_call) return NULL;
   p=calloc(n,size); if (p) live++; return p;
}
static void test_free(void *p) { if(p)live--; free(p); }
#define calloc test_calloc
#define free test_free
#include "../../thd_cca.c"
#undef calloc
#undef free

#define CHECK(c) do { if (!(c)) { \
   fprintf(stderr,"FAIL line %d: %s (%s)\n",__LINE__,#c,err); return 1; \
} } while(0)
#define NEAR(a,b) (fabs((a)-(b))<1.e-11*fmax(1.,fabs(b)))

/* CCA analytic subspaces, frozen projection, degeneracy and every local
   allocation failure. The independent CLI audit adds random eigen/QR oracles. */
static int cca_contract(void)
{
   char err[512]="";
   /* Orthogonal, centered integer columns: unequal singular values allow PCA. */
   float x[]={-2,-1,7, -2,1,7, 2,-1,7, 2,1,7};
   float y[]={-1,-1, -1,1, 1,-1, 1,1};
   float z[]={1,-1,-1,1}, constant[]={3,3,3,3};
   float tx[]={10,20,7}, ty[]={30,40};
   double xs[8],ys[8],a[2],b[2],saved;
   THD_cca_model *m;
   int i,j,k,calls;
   m=THD_cca_fit(x,y,4,3,2,0,0,1e-10,err,sizeof(err)); CHECK(m);
   CHECK(m->rank_x==2 && m->rank_y==2 && m->k==2 && m->forced==1);
   CHECK(m->flags[0]==THD_CCA_TIED && m->flags[1]==THD_CCA_TIED);
   CHECK(NEAR(m->rho[0],1.) && NEAR(m->rho[1],1.));
   CHECK(m->xweight[4]==0 && m->xweight[5]==0 && isnan(m->xloading[4]));
   CHECK(THD_cca_project(m,x,y,4,xs,ys,err,sizeof(err)));
   for(i=0;i<2;i++) for(j=0;j<2;j++) {
      double xx=0,yy=0,xy=0;
      for(k=0;k<4;k++) { xx+=xs[2*k+i]*xs[2*k+j]; yy+=ys[2*k+i]*ys[2*k+j]; xy+=xs[2*k+i]*ys[2*k+j]; }
      CHECK(NEAR(xx/3.,(double)(i==j)) && NEAR(yy/3.,(double)(i==j)) && NEAR(xy/3.,(double)(i==j)));
   }
   CHECK(THD_cca_project(m,tx,ty,1,a,b,err,sizeof(err)));
   for(i=0;i<2;i++) {
      double expected=0;
      for(j=0;j<3;j++) expected+=(tx[j]-m->xmean[j])*m->xweight[2*j+i];
      CHECK(NEAR(a[i],expected));
   }
   saved=a[0]; ty[0]=-99;
   CHECK(THD_cca_project(m,tx,ty,1,a,b,err,sizeof(err)) && a[0]==saved);
   CHECK(THD_cca_project(m,NULL,ty,1,NULL,b,err,sizeof(err)));
   CHECK(THD_cca_project(m,tx,NULL,1,a,NULL,err,sizeof(err)));
   CHECK(!THD_cca_project(m,tx,NULL,1,a,b,err,sizeof(err)));
   tx[0]=NAN; CHECK(!THD_cca_project(m,tx,NULL,1,a,NULL,err,sizeof(err))); tx[0]=10;
   THD_cca_free(m); CHECK(!live);
   /* Zero cross-association retains a unit-variance descriptive basis. */
   m=THD_cca_fit(y,z,4,2,1,0,0,1e-10,err,sizeof(err)); CHECK(m);
   CHECK(m->k==1 && m->rho[0]<1e-10 && m->flags[0]==THD_CCA_ZERO);
   CHECK(THD_cca_project(m,y,z,4,xs,ys,err,sizeof(err)));
   saved=0; for(i=0;i<4;i++) saved+=xs[i]*xs[i]; CHECK(NEAR(saved,3.));
   THD_cca_free(m);
   CHECK(!THD_cca_fit(x,constant,4,3,1,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_fit(x,y,4,3,2,0,1,1e-10,err,sizeof(err)) && strstr(err,"tied"));
   m=THD_cca_fit(x,y,4,3,2,1,0,1e-10,err,sizeof(err)); CHECK(m);
   CHECK(m->rx==1 && m->ry==2 && m->forced==0);
   CHECK(THD_cca_project(m,tx,ty,1,a,b,err,sizeof(err)));
   CHECK(NEAR(a[0],10./sqrt(16./3.))); THD_cca_free(m);
   CHECK(!THD_cca_fit(x,y,1,3,2,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_fit(x,y,4,3,2,-1,0,1e-10,err,sizeof(err)));
   x[0]=INFINITY; CHECK(!THD_cca_fit(x,y,4,3,2,0,0,1e-10,err,sizeof(err))); x[0]=-2;
   /* More features than observations, exact duplicate and constant columns. */
   { float wide[]={-2,-1,7,-2,-1, -2,1,7,-2,1, 2,-1,7,2,-1, 2,1,7,2,1};
     m=THD_cca_fit(wide,y,4,5,2,9,9,1e-10,err,sizeof(err)); CHECK(m);
     CHECK(m->rank_x==2 && m->rx==2 && m->ry==2); THD_cca_free(m); }
   /* Hand-derived one-dimensional correlation and held-out scores. Nonzero
      means and overwritten training buffers rule out refitting/borrowed state. */
   { float xx[]={5,7,9,11}, yy[]={1,3,3,5}, testx[]={10}, testy[]={8};
     m=THD_cca_fit(xx,yy,4,1,1,0,0,1e-10,err,sizeof(err)); CHECK(m);
     CHECK(NEAR(m->rho[0],12./sqrt(160.)) && m->flags[0]==0);
     memset(xx,0,sizeof(xx)); memset(yy,0,sizeof(yy));
     CHECK(THD_cca_project(m,testx,testy,1,a,b,err,sizeof(err)));
     CHECK(NEAR(a[0],2./sqrt(20./3.)) && NEAR(b[0],5./sqrt(8./3.)));
     testx[0]=900;
     CHECK(THD_cca_project(m,testx,testy,1,a,b,err,sizeof(err)));
     CHECK(NEAR(b[0],5./sqrt(8./3.)));
     testy[0]=NAN; CHECK(!THD_cca_project(m,NULL,testy,1,NULL,b,err,sizeof(err)));
     THD_cca_free(m); }
   alloc_call=0;
   m=THD_cca_fit(x,y,4,3,2,0,0,1e-10,err,sizeof(err)); CHECK(m);
   calls=alloc_call; THD_cca_free(m);
   for(i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i;
      CHECK(!THD_cca_fit(x,y,4,3,2,0,0,1e-10,err,sizeof(err))); CHECK(!live);
   }
   fail_call=0; CHECK(!live); return 0;
}

/* Unrestricted CCA analytic null tails, undefined cuts/closure, identity maps
   and every local allocation failure, without altering fitting tolerances. */
static int cca_inference_contract(void)
{
   char err[512]="";
   float x[]={-1,-1, -1,1, 1,-1, 1,1, -1,-1, -1,1, 1,-1, 1,1};
   float y[]={-1,-1, -1,-1, -1,-1, -1,-1, 1,1, 1,1, 1,1, 1,1};
   int rows[16],i,j,calls; THD_cca_null *r;
   for(i=0;i<16;i++) rows[i]=i%8;
   r=THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err)); CHECK(r);
   CHECK(r->k==1 && r->count[0]==2 && r->p[0]==1 && r->p_fwer[0]==1);
   CHECK(r->mode_flags[0]==THD_CCA_ZERO && r->test_flags[0]==0);
   THD_cca_null_free(r); CHECK(!live);
   /* A perfect correlation remains a valid fit but has no finite Wilks test. */
   r=THD_cca_permutation_test(x,x,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err)); CHECK(r);
   CHECK(r->test_flags[0]==THD_CCA_TEST_UNIT && r->test_flags[1]==THD_CCA_TEST_UNIT);
   CHECK(r->count[0]==-1 && isnan(r->p[0]) && isnan(r->p_fwer[1])); THD_cca_null_free(r);
   rows[0]=1; CHECK(!THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err))); rows[0]=0;
   rows[8]=-1; CHECK(!THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err))); rows[8]=0;
   rows[8]=1; CHECK(!THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err))); rows[8]=0;
   CHECK(!THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,1,rows,0,err,sizeof(err)));
   CHECK(!live);
   /* A tied first pair has a valid joint first tail, an undefined cut at 2,
      and a valid raw third test whose closed test cannot skip the missing cut. */
   { float xx[24],yy[24]; int signs[8][6];
     for(i=0;i<8;i++) for(j=0;j<6;j++) {
        unsigned bits=(unsigned)i & (unsigned)(j+1); int sign=1;
        while(bits) { sign=-sign; bits&=bits-1; } signs[i][j]=sign;
     }
     for(i=0;i<8;i++) for(j=0;j<3;j++) {
        xx[3*i+j]=signs[i][j];
        yy[3*i+j]=(j<2?.6f:.2f)*signs[i][j]+(j<2?.8f:(float)sqrt(.96))*signs[i][j+3];
     }
     r=THD_cca_permutation_test(xx,yy,8,3,3,0,0,1e-10,2,rows,0,err,sizeof(err)); CHECK(r);
     CHECK(r->test_flags[0]==0 && r->test_flags[1]==THD_CCA_TEST_TIED_CUT &&
           r->test_flags[2]==THD_CCA_TEST_CLOSURE);
     CHECK(r->p[0]==1 && isnan(r->p[1]) && r->p[2]==1 && isnan(r->p_fwer[2]));
     THD_cca_null_free(r);
   }
   alloc_call=0;
   r=THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err)); CHECK(r);
   calls=alloc_call; THD_cca_null_free(r);
   for(i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i;
      CHECK(!THD_cca_permutation_test(x,y,8,2,2,0,0,1e-10,2,rows,0,err,sizeof(err)));
      CHECK(!live);
   }
   fail_call=0; CHECK(!live); return 0;
}

/* Partial CCA preserves the residual dimension and rejects unsupported projection;
   every allocation failure must release owned basis, coordinate and test arrays. */
static int cca_partial_contract(void)
{
   char err[512] = "";
   float x[48], y[32], z[48];
   double xs[32], ys[32];
   int i, j, a, calls, baseline, rows[26];
   THD_cca_partial *fit;
   THD_cca_null *test;
   for (i = 0; i < 16; i++) {
      z[3 * i] = i;
      z[3 * i + 1] = i % 2;
      z[3 * i + 2] = i;
      for (j = 0; j < 3; j++)
         x[3 * i + j] = sin((i + 1) * (j + 1) * .71) + i;
      for (j = 0; j < 2; j++)
         y[2 * i + j] = cos((i + 2) * (j + 1) * .39) - i;
   }
   alloc_call = 0;
   fit = THD_cca_partial_fit(x, y, z, 16, 3, 2, 3, 0, 0, 1e-10, err, sizeof(err));
   CHECK(fit);
   calls = alloc_call;
   CHECK(fit->nuisance_rank == 3 && fit->d == 13 && fit->model->df == 13);
   CHECK(fit->model->residual && fit->model->k == 2);
   CHECK(!THD_cca_project(fit->model, x, y, 16, xs, ys, err, sizeof(err)));
   CHECK(THD_cca_partial_scores(fit, xs, ys, err, sizeof(err)));
   for (j = 0; j < 2; j++) {
      double sum = 0, square = 0;
      for (i = 0; i < 16; i++) {
         sum += xs[2 * i + j];
         square += xs[2 * i + j] * xs[2 * i + j];
      }
      CHECK(NEAR(sum, 0.));
      CHECK(NEAR(square / 13, 1.));
   }
   for (j = 0; j < fit->d; j++)
      for (a = 0; a < fit->d; a++) {
         double dot = 0;
         for (i = 0; i < 16; i++)
            dot += fit->basis[i * 13 + j] * fit->basis[i * 13 + a];
         CHECK(NEAR(dot, j == a ? 1. : 0.));
      }
   THD_cca_partial_free(fit);
   CHECK(!live);
   for (i = 1; i <= calls; i++) {
      alloc_call = 0;
      fail_call = i;
      CHECK(!THD_cca_partial_fit(x, y, z, 16, 3, 2, 3, 0, 0, 1e-10, err, sizeof(err)));
      CHECK(!live);
   }
   fail_call = 0;
   fit = THD_cca_partial_fit(x, y, z, 16, 3, 2, 3, 0, 0, 1e-10, err, sizeof(err));
   CHECK(fit);
   baseline = live;
   alloc_call = 0;
   fail_call = 1;
   CHECK(!THD_cca_partial_scores(fit, xs, ys, err, sizeof(err)));
   CHECK(live == baseline);
   fail_call = 0;
   for (i = 0; i < 26; i++)
      rows[i] = i % 13;
   alloc_call = 0;
   test = THD_cca_partial_test(fit, 2, rows, 0, err, sizeof(err));
   CHECK(test);
   calls = alloc_call;
   CHECK(test->p[0] == 1 && test->p_fwer[1] == 1);
   THD_cca_null_free(test);
   CHECK(live == baseline);
   for (i = 1; i <= calls; i++) {
      alloc_call = 0;
      fail_call = i;
      CHECK(!THD_cca_partial_test(fit, 2, rows, 0, err, sizeof(err)));
      CHECK(live == baseline);
   }
   fail_call = 0;
   THD_cca_partial_free(fit);
   CHECK(!live);
   CHECK(!THD_cca_partial_fit(z, y, z, 16, 3, 2, 3, 0, 0, 1e-10, err, sizeof(err)));
   CHECK(!THD_cca_partial_fit(x, y, z, 16, 3, 2, 3, 0, 0, NAN, err, sizeof(err)));
   CHECK(!THD_cca_partial_fit(x, y, z, 100000, 3, 2, 3, 0, 0, 1e-10, err, sizeof(err)));
   CHECK(!THD_cca_partial_scores(NULL, xs, ys, err, sizeof(err)));
   CHECK(!THD_cca_partial_test(NULL, 2, rows, 0, err, sizeof(err)));
   CHECK(!live);
   return 0;
}
/* Cluster maps, Theil geometry, ownership and failure of each local allocation.
   The exact numerical/PermCCA cases live in the independent Python audit. */
static int cca_cluster_contract(void)
{
   char err[512] = "";
   float x[36], y[24], saved;
   double c[12], xs[24], ys[24];
   int rows[24*8], mc[16], dropped[2] = {0,5};
   int i, j, k, a, b, d, e, ip = 0, calls, baseline;
   THD_cca_cluster *fit;
   THD_cca_null *test;
   for (i = 0; i < 6; i++) {
      c[2*i] = 1;
      c[2*i+1] = i;
   }
   for (i = 0; i < 12; i++) {
      x[3*i] = sin(i*.71)+i/2;
      x[3*i+1] = cos(i*.53)-i/2;
      x[3*i+2] = i%2; /* fully explained by the role-specific intercepts */
      y[2*i] = cos((i+1)*.37)+i%2;
      y[2*i+1] = sin((i+1)*.91)-i/2;
   }
   for (a = 0; a < 4; a++) for (b = 0; b < 4; b++)
      for (d = 0; d < 4; d++) for (e = 0; e < 4; e++)
         if (a != b && a != d && a != e && b != d && b != e && d != e) {
            int perm[4] = {a,b,d,e};
            for (i = 0; i < 8; i++) rows[ip*8+i] = 2*perm[i/2]+i%2;
            ip++;
         }
   CHECK(ip == 24);
   alloc_call = 0;
   fit = THD_cca_cluster_fit(x,y,c,6,2,3,2,2,NULL,0,0,0,1e-10,err,sizeof(err));
   CHECK(fit && fit->partial && fit->model == fit->partial->model);
   calls = alloc_call;
   CHECK(fit->effective_clusters == 4 && fit->partial->d == 8 && fit->model->df == 8);
   CHECK(fit->dropped[0] == 0 && fit->dropped[1] == 1);
   CHECK(fit->model->rank_x == 2 && fit->model->xweight[4] == 0 && isnan(fit->model->xloading[4]));
   CHECK(THD_cca_cluster_scores(fit,xs,ys,err,sizeof(err)));
   for (i = 0; i < 8; i++) for (j = 0; j < 8; j++) {
      double dot = 0;
      for (k = 0; k < 12; k++) dot += fit->partial->basis[k*8+i]*fit->partial->basis[k*8+j];
      CHECK(NEAR(dot,i == j ? 1. : 0.));
   }
   for (i = 0; i < 2; i++) {
      double square = 0;
      for (k = 0; k < 12; k++) square += xs[k*2+i]*xs[k*2+i];
      CHECK(NEAR(square,8.));
   }
   THD_cca_cluster_free(fit); CHECK(!live);
   for (i = 1; i <= calls; i++) {
      alloc_call = 0; fail_call = i;
      CHECK(!THD_cca_cluster_fit(x,y,c,6,2,3,2,2,NULL,0,0,0,1e-10,err,sizeof(err)));
      CHECK(!live);
   }
   fail_call = 0;
   fit = THD_cca_cluster_fit(x,y,c,6,2,3,2,2,dropped,2,0,0,1e-10,err,sizeof(err)); CHECK(fit);
   baseline = live; alloc_call = 0;
   test = THD_cca_cluster_test(fit,24,rows,1,err,sizeof(err)); CHECK(test);
   calls = alloc_call; THD_cca_null_free(test); CHECK(live == baseline);
   for (i = 1; i <= calls; i++) {
      alloc_call = 0; fail_call = i;
      CHECK(!THD_cca_cluster_test(fit,24,rows,1,err,sizeof(err)));
      CHECK(live == baseline);
   }
   fail_call = 0;
   CHECK(!THD_cca_cluster_test(fit,23,rows,1,err,sizeof(err)));
   rows[8] = 1; CHECK(!THD_cca_cluster_test(fit,24,rows,1,err,sizeof(err))); rows[8] = 0;
   saved = rows[9]; rows[9] = 3;
   CHECK(!THD_cca_cluster_test(fit,24,rows,1,err,sizeof(err))); rows[9] = saved;
   memcpy(rows+8,rows,8*sizeof(int));
   CHECK(!THD_cca_cluster_test(fit,24,rows,1,err,sizeof(err)));
   for (i = 0; i < 16; i++) mc[i] = i%8;
   test = THD_cca_cluster_test(fit,2,mc,0,err,sizeof(err)); CHECK(test);
   CHECK(test->count[0] == 2 && test->p_fwer[0] == 1); THD_cca_null_free(test);
   alloc_call = 0; fail_call = 1;
   CHECK(!THD_cca_cluster_scores(fit,xs,ys,err,sizeof(err)) && live == baseline);
   fail_call = 0;
   THD_cca_cluster_free(fit); CHECK(!live);
   dropped[1] = 0;
   CHECK(!THD_cca_cluster_fit(x,y,c,6,2,3,2,2,dropped,2,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_cluster_fit(x,y,c,6,2,3,2,2,dropped,1,0,0,1e-10,err,sizeof(err)));
   c[0] = NAN;
   CHECK(!THD_cca_cluster_fit(x,y,c,6,2,3,2,2,NULL,0,0,0,1e-10,err,sizeof(err))); c[0] = 1;
   CHECK(!THD_cca_cluster_fit(x,y,NULL,INT_MAX,2,3,2,0,NULL,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_cluster_fit(x,y,NULL,6,0,3,2,0,NULL,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_cluster_fit(x,y,c,6,2,3,2,0,NULL,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_cluster_scores(NULL,xs,ys,err,sizeof(err)));
   CHECK(!THD_cca_cluster_test(NULL,2,mc,0,err,sizeof(err)));
   CHECK(!live);
   alloc_call = 0;
   fit = THD_cca_cluster_fit(x,y,NULL,6,2,3,2,0,NULL,0,0,0,1e-10,err,sizeof(err)); CHECK(fit);
   calls = alloc_call; saved = x[0]; x[0] = 100;
   CHECK(fit->x[0] == saved); x[0] = saved;
   CHECK(THD_cca_cluster_scores(fit,xs,ys,err,sizeof(err)));
   THD_cca_cluster_free(fit); CHECK(!live);
   for (i = 1; i <= calls; i++) {
      alloc_call = 0; fail_call = i;
      CHECK(!THD_cca_cluster_fit(x,y,NULL,6,2,3,2,0,NULL,0,0,0,1e-10,err,sizeof(err)));
      CHECK(!live);
   }
   fail_call = 0;
   puts("Cluster Theil, exact maps, scores, ownership and allocation contracts passed");
   return 0;
}

/* C2 numeric guards, hand-derived nuisance projection, caller ownership and
   failure cleanup for every local allocation in fitting and projection. */
static int cca_training_contract(void)
{
   char err[512] = "";
   float x[24], y[8], z[24], tx[]={11,99,100}, ty[]={9}, tz[]={1,1,1};
   double xs[8], ys[8], saved;
   THD_cca_train *fit;
   int i,j,calls,base_live;
   for (i=0;i<8;i++) {
      float a=(i&1)?1:-1, b=(i&2)?1:-1, c=(i&4)?1:-1;
      z[3*i]=z[3*i+1]=a; z[3*i+2]=1;
      x[3*i]=5+2*a+b; x[3*i+1]=a; x[3*i+2]=7;
      y[i]=7-a+3*b+4*c;
   }
   alloc_call=0;
   fit=THD_cca_train_fit(x,y,z,8,3,1,3,0,0,1e-10,err,sizeof(err)); CHECK(fit);
   calls=alloc_call;
   CHECK(fit->nuisance_rank==2 && fit->df==6 && fit->model->k==1);
   CHECK(fit->x.excluded[1] && fit->x.excluded[2] && !fit->x.excluded[0]);
   CHECK(NEAR(fit->model->rho[0],.6));
   CHECK(THD_cca_train_project(fit,THD_CCA_BLOCK_X,tx,1,3,tz,3,xs,err,sizeof(err)));
   CHECK(NEAR(xs[0],4*sqrt(6./8.)));
   CHECK(THD_cca_train_project(fit,THD_CCA_BLOCK_Y,ty,1,1,tz,3,ys,err,sizeof(err)));
   CHECK(NEAR(ys[0],3*sqrt(6./8.)/5));
   saved=xs[0];
   for (i=0;i<24;i++) {x[i]=0;z[i]=0;}
   for (i=0;i<8;i++) y[i]=0;
   CHECK(THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)) && xs[0]==saved);
   CHECK(!THD_cca_train_project(fit,2,tx,1,3,tz,3,xs,err,sizeof(err)));
   CHECK(!THD_cca_train_project(fit,0,tx,0,3,tz,3,xs,err,sizeof(err)));
   CHECK(!THD_cca_train_project(fit,0,tx,1,2,tz,3,xs,err,sizeof(err)));
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,NULL,0,xs,err,sizeof(err)));
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,2,xs,err,sizeof(err)));
   CHECK(!THD_cca_train_project(fit,0,NULL,1,3,tz,3,xs,err,sizeof(err)));
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,NULL,err,sizeof(err)));
   tz[1]=2;
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)) && strstr(err,"estimable"));
   tz[1]=1;tz[2]=2;
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)) && strstr(err,"estimable"));
   tz[2]=1;tz[0]=INFINITY;
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)) && strstr(err,"nonfinite"));
   tz[0]=1;tx[1]=NAN; /* even an excluded feature must be finite */
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)) && strstr(err,"nonfinite"));
   tx[1]=99;
   base_live=live;alloc_call=0;fail_call=1;
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)) && live==base_live);
   fail_call=0;THD_cca_train_free(fit);CHECK(!live);
   /* Restore inputs and exhaust every allocation in both fit paths. */
   for (i=0;i<8;i++) {
      float a=(i&1)?1:-1, b=(i&2)?1:-1, c=(i&4)?1:-1;
      z[3*i]=z[3*i+1]=a; z[3*i+2]=1;
      x[3*i]=5+2*a+b; x[3*i+1]=a; x[3*i+2]=7;
      y[i]=7-a+3*b+4*c;
   }
   for (j=0;j<2;j++) {
      alloc_call=0;
      fit=THD_cca_train_fit(x,y,j?z:NULL,8,3,1,j?3:0,0,0,1e-10,err,sizeof(err)); CHECK(fit);
      calls=alloc_call;THD_cca_train_free(fit);CHECK(!live);
      for (i=1;i<=calls;i++) {
         alloc_call=0;fail_call=i;
         CHECK(!THD_cca_train_fit(x,y,j?z:NULL,8,3,1,j?3:0,0,0,1e-10,err,sizeof(err)));
         CHECK(!live);
      }
      fail_call=0;
   }
   CHECK(!THD_cca_train_fit(NULL,y,z,8,3,1,3,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,NULL,8,3,1,3,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,z,8,3,1,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,NULL,2,3,1,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,NULL,8,3,1,0,-1,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,NULL,8,3,1,0,0,0,NAN,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,z,8,3,1,INT_MAX,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_train_fit(x,y,NULL,INT_MAX,INT_MAX,1,0,0,0,1e-10,err,sizeof(err)));
   x[0]=NAN;
   CHECK(!THD_cca_train_fit(x,y,z,8,3,1,3,0,0,1e-10,err,sizeof(err)));x[0]=2;
   z[0]=NAN;
   CHECK(!THD_cca_train_fit(x,y,z,8,3,1,3,0,0,1e-10,err,sizeof(err)));z[0]=-1;
   CHECK(!THD_cca_train_fit(x,y,z,3,3,1,3,0,0,1e-10,err,sizeof(err)));
   /* No nuisance may be introduced after an ordinary training fit. */
   fit=THD_cca_train_fit(x,y,NULL,8,3,1,0,0,0,1e-10,err,sizeof(err));CHECK(fit);
   CHECK(!THD_cca_train_project(fit,0,tx,1,3,tz,3,xs,err,sizeof(err)));
   CHECK(!THD_cca_project(fit->model,tx,NULL,1,xs,NULL,err,sizeof(err)));
   THD_cca_train_free(fit);THD_cca_train_free(NULL);CHECK(!live);
   puts("C2 frozen train/project, estimability, ownership and allocation contracts passed");
   return 0;
}

/* Metric centering must not alter frozen scores. Check signed Pearson, all
   undefined flags, stable large inputs and complete-fold-only aggregation. */
static int cca_metrics_contract(void)
{
   char err[512]="";
   int mode_flags[]={0,THD_CCA_TIED},flags[3],count[2];
   THD_cca_model model={0};THD_cca_train fit={0};
   double x[]={-1,1, 0,2, 1,3},y[]={1,1, 0,2, -1,3},values[3],mean[2],saved[6];
   double folds[]={.8,NAN,-.4,.6};int i;
   model.k=2;model.flags=mode_flags;model.rank_tol=1e-10;fit.model=&model;
   memcpy(saved,x,sizeof(x));
   CHECK(THD_cca_score_metrics(&fit,x,y,3,2,3,values,flags,err,sizeof(err)));
   CHECK(NEAR(values[0],-1.) && flags[0]==0 && isnan(values[1]) && flags[1]==THD_CCA_EVAL_TIED);
   CHECK(isnan(values[2]) && flags[2]==THD_CCA_EVAL_MISSING && !memcmp(saved,x,sizeof(x)));
   mode_flags[0]=THD_CCA_ZERO;
   CHECK(THD_cca_score_metrics(&fit,x,y,3,2,1,values,flags,err,sizeof(err)) && flags[0]==THD_CCA_EVAL_ZERO);
   mode_flags[0]=0;
   CHECK(THD_cca_score_metrics(&fit,x,y,2,2,1,values,flags,err,sizeof(err)) && flags[0]==THD_CCA_EVAL_SMALL);
   CHECK(THD_cca_score_metrics(&fit,x,y,3,1,1,values,flags,err,sizeof(err)) && flags[0]==THD_CCA_EVAL_SMALL);
   for(i=0;i<6;i+=2)x[i]=1;
   CHECK(THD_cca_score_metrics(&fit,x,y,3,2,1,values,flags,err,sizeof(err)) && flags[0]==THD_CCA_EVAL_CONSTANT);
   for(i=0;i<6;i+=2){x[i]=saved[i]*1e300;y[i]=-x[i];}
   CHECK(THD_cca_score_metrics(&fit,x,y,3,2,1,values,flags,err,sizeof(err)) && NEAR(values[0],-1.));
   x[0]=NAN;CHECK(!THD_cca_score_metrics(&fit,x,y,3,2,1,values,flags,err,sizeof(err)));
   CHECK(THD_cca_score_aggregate(folds,2,2,mean,count,err,sizeof(err)));
   CHECK(NEAR(mean[0],.2) && isnan(mean[1]) && count[0]==2 && count[1]==1);
   folds[1]=INFINITY;CHECK(!THD_cca_score_aggregate(folds,2,2,mean,count,err,sizeof(err)));
   folds[1]=1.01;CHECK(!THD_cca_score_aggregate(folds,2,2,mean,count,err,sizeof(err)));
   CHECK(!THD_cca_score_aggregate(folds,0,2,mean,count,err,sizeof(err)));
   CHECK(!THD_cca_score_metrics(NULL,x,y,3,2,1,values,flags,err,sizeof(err)));
   puts("C2 signed metrics, flags, stable accumulation and complete-fold aggregation passed");
   return 0;
}

/* Ridge units, owned state, invalid requests, extreme representable penalties
   and all local allocation failures. Reference audits add independent matrices. */
/* Ordered selection uses signed complete-fold means and a tolerance to the
   true maximum, not a chain of pairwise approximate comparisons. */
static int cca_ridge_selection_contract(void)
{
   char err[256] = "";
   double v[] = {-.9, -.9, .2, .2, .99, NAN}, mean[3];
   int count[3], chosen;
   CHECK(THD_cca_ridge_select(v, 3, 2, mean, count, &chosen, err, sizeof(err)) && chosen == 1);
   CHECK(count[2] == 1 && isnan(mean[2]) && NEAR(mean[0], -.9));
   v[0] = v[1] = .2;
   v[2] = v[3] = .2 + THD_CCA_RIDGE_SELECTION_TOL / 2;
   CHECK(THD_cca_ridge_select(v, 3, 2, mean, count, &chosen, err, sizeof(err)) && chosen == 0);
   v[4] = v[5] = .2 + 1.5 * THD_CCA_RIDGE_SELECTION_TOL;
   CHECK(THD_cca_ridge_select(v, 3, 2, mean, count, &chosen, err, sizeof(err)) && chosen == 1);
   v[0] = v[2] = v[4] = NAN;
   CHECK(THD_cca_ridge_select(v, 3, 2, mean, count, &chosen, err, sizeof(err)) && chosen == -1);
   v[0] = INFINITY;
   CHECK(!THD_cca_ridge_select(v, 3, 2, mean, count, &chosen, err, sizeof(err)));
   v[0] = 1.01;
   CHECK(!THD_cca_ridge_select(v, 3, 2, mean, count, &chosen, err, sizeof(err)));
   CHECK(!THD_cca_ridge_select(v, INT_MAX, INT_MAX, mean, count, &chosen, err, sizeof(err)));
   CHECK(!THD_cca_ridge_select(v, 0, 2, mean, count, &chosen, err, sizeof(err)));
   puts("M9a signed complete-coverage selection and maximum-relative ties passed");
   return 0;
}

static int cca_ridge_contract(void)
{
   char err[512]="";
   float x[]={5,7, 7,7, 9,7, 11,7},y[]={1,3,3,5},z[]={1,1,1,1};
   float tx[]={10,999},tz[]={1};
   double scores[4],expected=12./sqrt(160.),saved_root,base_lambda;
   THD_cca_ridge *r,copy;
   int i,j,calls,baseline;
   r=THD_cca_ridge_fit(x,y,z,4,2,1,1,0,0,3,8,1e-10,err,sizeof(err));CHECK(r);
   CHECK(r->k==1 && r->df==3 && r->rank_x==1 && r->rank_y==1 && r->flags[0]==0);
   CHECK(NEAR(r->tau_x,20./3.) && NEAR(r->tau_y,8./3.));
   CHECK(NEAR(r->lambda_x,20.) && NEAR(r->lambda_y,64./3.));
   CHECK(NEAR(r->objective_roots[0],expected/6) && NEAR(r->training_correlations[0],expected));
   CHECK(NEAR(r->xscore_sd[0],.5) && NEAR(r->yscore_sd[0],1./3.));
   CHECK(r->xweight[1]==0 && isnan(r->xloading[1]) && NEAR(r->xloading[0],1.0));
   copy=*r;saved_root=r->objective_roots[0];base_lambda=r->lambda_x;
   CHECK(THD_cca_ridge_project(r,0,tx,1,2,tz,1,scores,err,sizeof(err)));
   CHECK(NEAR(scores[0],2./sqrt(80./3.)) && !memcmp(&copy,r,sizeof(copy)) && r->objective_roots[0]==saved_root);
   CHECK(!THD_cca_ridge_project(NULL,0,tx,1,2,tz,1,scores,err,sizeof(err)));
   CHECK(!THD_cca_ridge_project(r,3,tx,1,2,tz,1,scores,err,sizeof(err)));
   CHECK(!THD_cca_ridge_project(r,0,tx,0,2,tz,1,scores,err,sizeof(err)));
   CHECK(!THD_cca_ridge_project(r,0,tx,1,1,tz,1,scores,err,sizeof(err)));
   CHECK(!THD_cca_ridge_project(r,0,tx,1,2,NULL,0,scores,err,sizeof(err)));
   tz[0]=2;CHECK(!THD_cca_ridge_project(r,0,tx,1,2,tz,1,scores,err,sizeof(err)));tz[0]=1;
   tx[1]=NAN;CHECK(!THD_cca_ridge_project(r,0,tx,1,2,tz,1,scores,err,sizeof(err)));tx[1]=999;
   baseline=live;alloc_call=0;fail_call=1;
   CHECK(!THD_cca_ridge_project(r,0,tx,1,2,tz,1,scores,err,sizeof(err)) && live==baseline);fail_call=0;
   THD_cca_ridge_free(r);CHECK(!live);
   /* Block-wide powers of two preserve float input exactly. */
   for(i=-80;i<=80;i+=160) {
      float scaled[8];for(j=0;j<8;j++)scaled[j]=ldexpf(x[j],i);
      r=THD_cca_ridge_fit(scaled,y,NULL,4,2,1,0,0,0,3,8,1e-10,err,sizeof(err));CHECK(r);
      CHECK(NEAR(r->lambda_x/ldexp(1.,2*i),base_lambda) && NEAR(r->objective_roots[0],saved_root));
      THD_cca_ridge_free(r);
   }
   r=THD_cca_ridge_fit(x,y,NULL,4,2,1,0,0,0,1e300,1e300,1e-10,err,sizeof(err));CHECK(r);
   CHECK(r->flags[0]==0 && NEAR(r->objective_roots[0]/r->identifiability_scale,expected));
   CHECK(NEAR(r->training_correlations[0],expected));
   CHECK(THD_cca_ridge_project(r,0,tx,1,2,NULL,0,scores,err,sizeof(err)));
   CHECK(NEAR(scores[0]*1e150,2./sqrt(20./3.)));THD_cca_ridge_free(r);
   CHECK(!THD_cca_ridge_fit(x,y,NULL,4,2,1,0,0,0,DBL_MAX,1,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,NULL,4,2,1,0,0,0,-1,1,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,NULL,4,2,1,0,0,0,NAN,1,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,NULL,4,2,1,0,0,0,1,INFINITY,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,NULL,INT_MAX,INT_MAX,1,0,0,0,1,1,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,NULL,4,2,1,0,-1,0,1,1,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,NULL,4,2,1,0,0,0,1,1,NAN,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(x,y,z,4,2,1,0,0,0,1,1,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_ridge_fit(NULL,y,NULL,4,2,1,0,0,0,1,1,1e-10,err,sizeof(err)));
   CHECK(!live);
   alloc_call=0;
   r=THD_cca_ridge_fit(x,y,z,4,2,1,1,0,0,3,8,1e-10,err,sizeof(err));CHECK(r);
   calls=alloc_call;THD_cca_ridge_free(r);CHECK(!live);
   for(i=1;i<=calls;i++) {
      alloc_call=0;fail_call=i;
      CHECK(!THD_cca_ridge_fit(x,y,z,4,2,1,1,0,0,3,8,1e-10,err,sizeof(err)));
      CHECK(!live);
   }
   fail_call=0;THD_cca_ridge_free(NULL);
   printf("M9a ridge analytic/scale/project guards and %d fit allocation failures passed\n",calls);
   return 0;
}

/* C1 owns both spaces; test ordinary/part/common/bipartial normalization,
   compatibility and failure cleanup for every local fit/score allocation. */
static int cca_separate_contract(void)
{
   float x[48], y[32], zx[16], zy[32], bad[16];
   double xs[32], ys[32], oldxs[32], oldys[32];
   THD_cca_separate *fit;
   THD_cca_model *ordinary;
   THD_cca_partial *partial;
   int mode, i, j, a, calls, baseline, total = 0, test_total = 0;
   char err[512] = "";
   for (i = 0; i < 16; i++) {
      zx[i] = i;
      zy[2*i] = i%2; zy[2*i+1] = i*i;
      bad[i] = NAN;
      for (j = 0; j < 3; j++) x[3*i+j] = sin((i+1)*(j+1)*.71)+i;
      for (j = 0; j < 2; j++) y[2*i+j] = cos((i+2)*(j+1)*.39)-i;
   }
   for (mode = 0; mode < 4; mode++) {
      const float *z1 = mode ? zx : NULL;
      const float *z2 = mode == 2 ? zx : (mode == 3 ? zy : NULL);
      int nz1 = mode ? 1 : 0, nz2 = mode == 2 ? 1 : (mode == 3 ? 2 : 0);
      alloc_call = 0;
      fit = THD_cca_separate_fit(x,y,z1,z2,16,3,2,nz1,nz2,0,0,1e-10,err,sizeof(err));
      CHECK(fit);
      calls = alloc_call; total += calls;
      CHECK(fit->x.d == (mode ? 14 : 15));
      CHECK(fit->y.d == (mode == 3 ? 13 : (mode == 2 ? 14 : 15)));
      CHECK(THD_cca_separate_scores(fit,xs,ys,err,sizeof(err)));
      for (j = 0; j < fit->k; j++) {
         double dot = 0, xx = 0, yy = 0;
         for (i = 0; i < 16; i++) {
            dot += xs[2*i+j]*ys[2*i+j];
            xx += xs[2*i+j]*xs[2*i+j]; yy += ys[2*i+j]*ys[2*i+j];
         }
         CHECK(NEAR(xx,(double)fit->x.d) && NEAR(yy,(double)fit->y.d));
         CHECK(NEAR(dot/sqrt((double)fit->x.d*fit->y.d),fit->rho[j]));
      }
      if (!mode) {
         ordinary = THD_cca_fit(x,y,16,3,2,0,0,1e-10,err,sizeof(err)); CHECK(ordinary);
         CHECK(THD_cca_project(ordinary,x,y,16,oldxs,oldys,err,sizeof(err)));
         for (i = 0; i < 32; i++) CHECK(NEAR(xs[i],oldxs[i]) && NEAR(ys[i],oldys[i]));
         THD_cca_free(ordinary);
      }
      if (mode == 2) {
         partial = THD_cca_partial_fit(x,y,zx,16,3,2,1,0,0,1e-10,err,sizeof(err)); CHECK(partial);
         CHECK(THD_cca_partial_scores(partial,oldxs,oldys,err,sizeof(err)));
         for (i = 0; i < 32; i++) CHECK(NEAR(xs[i],oldxs[i]) && NEAR(ys[i],oldys[i]));
         THD_cca_partial_free(partial);
      }
      baseline = live;
      alloc_call = 0; fail_call = 1;
      CHECK(!THD_cca_separate_scores(fit,xs,ys,err,sizeof(err)) && live == baseline);
      fail_call = 0;
      CHECK(!THD_cca_separate_scores(fit,NULL,ys,err,sizeof(err)));
      CHECK(!THD_cca_separate_scores(fit,xs,NULL,err,sizeof(err)));
      {
         int rows[30], test_calls;
         THD_cca_null *test;
         for (i = 0; i < 2*fit->x.d; i++) rows[i] = i%fit->x.d;
         alloc_call = 0;
         test = THD_cca_separate_test(fit,2,rows,0,err,sizeof(err)); CHECK(test);
         test_calls = alloc_call; test_total += test_calls;
         for (i = 0; i < fit->k; i++) CHECK(test->count[i] == 2 && test->p_fwer[i] == 1);
         THD_cca_null_free(test); CHECK(live == baseline);
         for (i = 1; i <= test_calls; i++) {
            alloc_call = 0; fail_call = i; err[0] = '\0';
            CHECK(!THD_cca_separate_test(fit,2,rows,0,err,sizeof(err)));
            CHECK(live == baseline && err[0]);
         }
         fail_call = 0;
         CHECK(!THD_cca_separate_test(fit,INT_MAX,rows,0,err,sizeof(err)));
         CHECK(!THD_cca_separate_test(fit,2,NULL,0,err,sizeof(err)));
         CHECK(!THD_cca_separate_test(fit,2,rows,1,err,sizeof(err)));
         CHECK(live == baseline);
         /* Caller corruption is outside the contract, but numerical failure
            must still abort, report the hypothesis, and release scratch. */
         for (j = 0; j < fit->x.p; j++) fit->x.weight[j*fit->k] = 0;
         CHECK(!THD_cca_separate_test(fit,2,rows,0,err,sizeof(err)));
         CHECK(strstr(err,"hypothesis 1") && live == baseline);
      }
      THD_cca_separate_free(fit); CHECK(!live);
      for (a = 1; a <= calls; a++) {
         alloc_call = 0; fail_call = a; err[0] = '\0';
         CHECK(!THD_cca_separate_fit(x,y,z1,z2,16,3,2,nz1,nz2,0,0,1e-10,err,sizeof(err)));
         CHECK(!live && err[0]);
      }
      fail_call = 0;
   }
   CHECK(!THD_cca_separate_fit(x,y,bad,NULL,16,3,2,1,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,NULL,bad,16,3,2,0,1,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,zx,NULL,16,3,2,0,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,NULL,NULL,16,3,2,1,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,NULL,NULL,INT_MAX,3,2,0,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,NULL,NULL,16,INT_MAX,2,0,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,zx,NULL,16,3,2,INT_MAX,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(x,y,NULL,NULL,16,3,2,0,0,0,0,NAN,err,sizeof(err)));
   CHECK(!THD_cca_separate_fit(zx,y,zx,NULL,16,1,2,1,0,0,0,1e-10,err,sizeof(err)));
   CHECK(!THD_cca_separate_scores(NULL,xs,ys,err,sizeof(err)));
   CHECK(!THD_cca_separate_test(NULL,2,NULL,0,err,sizeof(err)));
   {
      int rows[] = {0,1,2, 0,2,1, 1,0,2, 1,2,0, 2,0,1, 2,1,0};
      THD_cca_null *test;
      fit = THD_cca_separate_fit(x,y,zx,zy,5,3,2,1,2,1,1,1e-10,err,sizeof(err)); CHECK(fit);
      baseline = live; alloc_call = 0;
      test = THD_cca_separate_test(fit,6,rows,1,err,sizeof(err)); CHECK(test);
      calls = alloc_call; test_total += calls;
      CHECK(test->is_exact && test->count[0] >= 1 && test->count[0] <= 6);
      THD_cca_null_free(test); CHECK(live == baseline);
      for (i = 1; i <= calls; i++) {
         alloc_call = 0; fail_call = i; err[0] = '\0';
         CHECK(!THD_cca_separate_test(fit,6,rows,1,err,sizeof(err)));
         CHECK(live == baseline && err[0]);
      }
      fail_call = 0; THD_cca_separate_free(fit);
   }
   THD_cca_separate_free(NULL);
   CHECK(!live);
   printf("C1 separate-space compatibility, score guards and %d local fit allocation failures passed\n",total);
   printf("C1 candidate inference, exact/Monte Carlo guards and %d local allocation failures passed\n",test_total);
   return 0;
}

int main(void)
{
   char err[256] = "";
   CHECK(!cca_separate_contract());
   CHECK(!cca_ridge_selection_contract());
   CHECK(!cca_ridge_contract());
   CHECK(!cca_metrics_contract());
   CHECK(!cca_training_contract());
   CHECK(!cca_contract());
   CHECK(!cca_inference_contract());
   CHECK(!cca_partial_contract());
   CHECK(!cca_cluster_contract());
   puts("CCA fit, projection, inference, nuisance and allocation contracts passed");
   return 0;
}
