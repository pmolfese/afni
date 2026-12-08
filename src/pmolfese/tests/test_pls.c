/* Analytic fit/project contracts, including allocation-failure cleanup.
   Instrument only thd_pls allocations; the independently tested SVD is linked. */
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
#include "../../thd_pls.c"
#undef calloc
#undef free

#define CHECK(c) do { if (!(c)) { \
   fprintf(stderr,"FAIL line %d: %s (%s)\n",__LINE__,#c,err); return 1; \
} } while(0)
#define NEAR(a,b) (fabs((a)-(b))<1.e-11*fmax(1.,fabs(b)))

/* Interleaved rows: each behavior source must move both conditions together;
   task sources must stay within the same subject. Invalid/duplicate sources,
   identity mistakes and allocation failures cannot yield a usable mapping. */
static int permutation_contract(void)
{
   char err[256]="";
   int sub[]={2,0,3,1,0,2,1,3},grp[]={1,0,1,0,0,1,0,1},cond[]={1,0,0,1,1,0,0,1};
   int behavior[]={0,1,2,3, 1,0,3,2},out[16],i,baseline;
   int expected[]={7,6,5,4,3,2,1,0};
   int task[]={0,1,2,3,4,5,6,7, 5,4,7,6,1,0,3,2};
   THD_pls_design *d=THD_pls_design_create(8,4,2,2,sub,grp,cond,err,sizeof(err));
   CHECK(d); baseline=live;
   CHECK(THD_pls_permutation_rows(d,THD_PLS_BEHAVIOR,2,behavior,out,err,sizeof(err)));
   for (i=0;i<8;i++) CHECK(out[i]==i && out[i+8]==expected[i]);
   CHECK(THD_pls_permutation_rows(d,THD_PLS_TASK,2,task,out,err,sizeof(err)));
   for (i=0;i<16;i++) CHECK(out[i]==task[i]);
   behavior[4]=0; CHECK(!THD_pls_permutation_rows(d,0,2,behavior,out,err,sizeof(err)));
   behavior[4]=2; behavior[7]=1; CHECK(!THD_pls_permutation_rows(d,0,2,behavior,out,err,sizeof(err)));
   behavior[4]=-1; CHECK(!THD_pls_permutation_rows(d,0,2,behavior,out,err,sizeof(err)));
   behavior[4]=4; CHECK(!THD_pls_permutation_rows(d,0,2,behavior,out,err,sizeof(err)));
   behavior[4]=1; behavior[7]=2; behavior[0]=1; behavior[1]=0;
   CHECK(!THD_pls_permutation_rows(d,0,2,behavior,out,err,sizeof(err)));
   behavior[0]=0; behavior[1]=1;
   task[8]=4; task[9]=5; CHECK(!THD_pls_permutation_rows(d,1,2,task,out,err,sizeof(err)));
   CHECK(!THD_pls_permutation_rows(d,3,2,behavior,out,err,sizeof(err)));
   CHECK(!THD_pls_permutation_rows(d,0,0,behavior,out,err,sizeof(err)));
   CHECK(!THD_pls_permutation_rows(d,0,2,behavior,behavior,err,sizeof(err)));
   alloc_call=0; fail_call=1;
   CHECK(!THD_pls_permutation_rows(d,0,2,behavior,out,err,sizeof(err)));
   fail_call=0; CHECK(live==baseline);
   THD_pls_design_free(d); CHECK(!live); return 0;
}

/* Exact two-subject/two-condition task group: two maps preserve the effect,
   two cancel it. Identity-inclusive exact p is 2/4, not an add-one variant. */
static int null_contract(void)
{
   char err[512]="";
   int sub[]={0,0,1,1},grp[]={0,0,0,0},cond[]={0,1,0,1};
   int rows[]={0,1,2,3, 1,0,2,3, 0,1,3,2, 1,0,3,2},bad[16];
   float x[]={1,-1,1,-1};
   THD_pls_design *d=THD_pls_design_create(4,2,1,2,sub,grp,cond,err,sizeof(err));
   THD_pls_model *m; THD_pls_null *r; int i,calls,baseline;
   CHECK(d); m=THD_pls_task_fit(d,x,1,0.9,err,sizeof(err)); CHECK(m);
   r=THD_pls_permutation_test(d,m,x,NULL,4,rows,1,err,sizeof(err)); CHECK(r);
   CHECK(NEAR(r->statistics[0],2.) && NEAR(r->statistics[1],sqrt(2.)));
   CHECK(r->statistics[2]==0 && r->statistics[4]==0);
   CHECK(r->count[0]==2 && r->count[1]==2 && r->p[0]==0.5 && r->p[1]==0.5);
   CHECK(isnan(r->mc_low[0]) && isnan(r->mc_tail[1])); THD_pls_null_free(r);
   r=THD_pls_permutation_test(d,m,x,NULL,4,rows,0,err,sizeof(err)); CHECK(r);
   CHECK(r->count[0]==2 && r->p[0]==0.5 && NEAR(r->mc_tail[0],1./3));
   CHECK(r->mc_low[0]<r->mc_tail[0] && r->mc_high[0]>r->mc_tail[0]); THD_pls_null_free(r);
   r=THD_pls_permutation_test(d,m,x,NULL,2,rows,0,err,sizeof(err)); CHECK(r);
   CHECK(r->p[0]==0.5 && r->mc_tail[0]==0 && r->mc_low[0]==0 && r->mc_high[0]>0.79);
   THD_pls_null_free(r);
   memcpy(bad,rows,sizeof(rows)); bad[4]=2; bad[6]=1;
   CHECK(!THD_pls_permutation_test(d,m,x,NULL,4,bad,1,err,sizeof(err)) && strstr(err,"arrangement 2"));
   memcpy(bad,rows,sizeof(rows)); bad[0]=1; bad[1]=0;
   CHECK(!THD_pls_permutation_test(d,m,x,NULL,4,bad,1,err,sizeof(err)));
   CHECK(!THD_pls_permutation_test(d,m,x,NULL,1,rows,0,err,sizeof(err)));
   CHECK(!THD_pls_permutation_test(d,m,x,NULL,4,rows,2,err,sizeof(err)));
   CHECK(!THD_pls_permutation_test(d,m,x,x,4,rows,1,err,sizeof(err)));
   x[0]=NAN; CHECK(!THD_pls_permutation_test(d,m,x,NULL,4,rows,1,err,sizeof(err))); x[0]=1;
   baseline=live; alloc_call=0;
   r=THD_pls_permutation_test(d,m,x,NULL,4,rows,1,err,sizeof(err)); CHECK(r);
   calls=alloc_call; THD_pls_null_free(r); CHECK(live==baseline);
   for (i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i;
      CHECK(!THD_pls_permutation_test(d,m,x,NULL,4,rows,1,err,sizeof(err)));
      CHECK(live==baseline);
   }
   fail_call=0;
   CHECK(pls_null_exceeds(nextafter(1.,0.),1.));
   CHECK(!pls_null_exceeds(1.-128*DBL_EPSILON,1.));
   CHECK(!pls_null_exceeds(0.,1.e-200) && pls_null_exceeds(0.,0.));
   { double tail,low,high;
     pls_mc_interval(0,10,&tail,&low,&high); CHECK(tail==0 && low==0 && NEAR(high,0.2775327998628892));
     pls_mc_interval(10,10,&tail,&low,&high); CHECK(tail==1 && high==1 && NEAR(low,0.7224672001371107));
     pls_mc_interval(1,INT_MAX-1,&tail,&low,&high); CHECK(isfinite(low) && isfinite(high) && high>low);
   }
   THD_pls_free(m);
   for (i=0;i<4;i++) x[i]=7;
   m=THD_pls_task_fit(d,x,1,1e-10,err,sizeof(err)); CHECK(m);
   r=THD_pls_permutation_test(d,m,x,NULL,4,rows,1,err,sizeof(err)); CHECK(r);
   CHECK(r->statistics[0]==0 && r->p[0]==1 && r->p[1]==1);
   THD_pls_null_free(r); THD_pls_free(m); THD_pls_design_free(d); CHECK(!live);
   return 0;
}

/* Task effects may be completely constant across subjects within a cell.
   Contrast scores retain the raw pattern amplitude and supplied direction. */
static int task_contract(void)
{
   char err[256]="";
   int s[]={0,0,0,1,1,1},g[]={0,0,0,0,0,0},c[]={0,1,2,0,1,2};
   float x[]={1,0,7, 0,2,7, -1,-2,7, 1,0,7, 0,2,7, -1,-2,7};
   float testx[]={4,5,7};
   double coefficients[]={1,1, 0,-1, -1,0},bad[6],scores[2];
   THD_pls_design *d=THD_pls_design_create(6,2,1,3,s,g,c,err,sizeof(err));
   THD_pls_model *m;
   THD_pls_contrasts *ct;
   int calls,i,baseline;
   CHECK(d);
   alloc_call=0; m=THD_pls_task_fit(d,x,3,1e-10,err,sizeof(err)); CHECK(m);
   calls=alloc_call; CHECK(m->p==3 && m->q==0 && m->svd->rank==2);
   CHECK(m->xmean[2]==7 && m->cross[2]==0 && m->cross[8]==0);
   CHECK(THD_pls_project(m,testx,NULL,1,c,scores,NULL,err,sizeof(err)));
   CHECK(!THD_pls_project(m,testx,testx,1,c,scores,scores,err,sizeof(err)));
   ct=THD_pls_contrast_fit(m,coefficients,2,err,sizeof(err)); CHECK(ct);
   CHECK(NEAR(ct->pattern[0],sqrt(2.)) && NEAR(ct->pattern[2],sqrt(2.)));
   CHECK(NEAR(ct->norm[0],2.) && NEAR(ct->norm[1],sqrt(2.5)));
   CHECK(THD_pls_contrast_project(m,ct,testx,1,c,scores,err,sizeof(err)));
   CHECK(NEAR(scores[0],9.*sqrt(2.)) && NEAR(scores[1],-6./sqrt(2.)));
   THD_pls_contrasts_free(ct);
   memcpy(bad,coefficients,sizeof(bad)); bad[0]=NAN;
   CHECK(!THD_pls_contrast_fit(m,bad,2,err,sizeof(err)));
   bad[0]=2; CHECK(!THD_pls_contrast_fit(m,bad,2,err,sizeof(err)) && strstr(err,"sum to zero"));
   for (i=0;i<3;i++) bad[2*i+1]=bad[2*i]=coefficients[2*i];
   CHECK(!THD_pls_contrast_fit(m,bad,2,err,sizeof(err)) && strstr(err,"dependent"));
   memset(bad,0,sizeof(bad)); CHECK(!THD_pls_contrast_fit(m,bad,2,err,sizeof(err)));
   for (i=0;i<6;i++) bad[i]=-coefficients[i]*1e308;
   ct=THD_pls_contrast_fit(m,bad,2,err,sizeof(err)); CHECK(ct);
   CHECK(NEAR(ct->pattern[0],-sqrt(2.))); THD_pls_contrasts_free(ct);
   THD_pls_free(m); baseline=live;
   for (i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i; CHECK(!THD_pls_task_fit(d,x,3,1e-10,err,sizeof(err)));
      CHECK(live==baseline);
   }
   fail_call=0;
   /* Contrast patterns use the full matrix even if task LVs are discarded. */
   m=THD_pls_task_fit(d,x,3,0.9,err,sizeof(err)); CHECK(m && m->svd->rank==1);
   alloc_call=0; ct=THD_pls_contrast_fit(m,coefficients,2,err,sizeof(err));
   /* This loose cutoff also rejects nearly overlapping coefficient columns. */
   CHECK(!ct && strstr(err,"dependent")); THD_pls_free(m);
   { double single[]={1,0,-1};
     m=THD_pls_task_fit(d,x,3,0.9,err,sizeof(err)); CHECK(m);
     ct=THD_pls_contrast_fit(m,single,1,err,sizeof(err)); CHECK(ct);
     CHECK(NEAR(ct->pattern[0],sqrt(2.)) && NEAR(ct->pattern[1],sqrt(2.)));
     THD_pls_contrasts_free(ct); THD_pls_free(m);
   }
   m=THD_pls_task_fit(d,x,3,1e-10,err,sizeof(err)); CHECK(m);
   alloc_call=0; ct=THD_pls_contrast_fit(m,coefficients,2,err,sizeof(err)); CHECK(ct);
   calls=alloc_call; THD_pls_contrasts_free(ct); baseline=live;
   for (i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i; CHECK(!THD_pls_contrast_fit(m,coefficients,2,err,sizeof(err)));
      CHECK(live==baseline);
   }
   fail_call=0; THD_pls_free(m);
   memset(x,0,sizeof(x)); m=THD_pls_task_fit(d,x,3,1e-10,err,sizeof(err)); CHECK(m);
   CHECK(m->p==3 && m->svd->rank==0 && isnan(m->fraction[0]));
   ct=THD_pls_contrast_fit(m,coefficients,2,err,sizeof(err)); CHECK(ct && ct->norm[0]==0);
   THD_pls_design_free(d);
   CHECK(THD_pls_contrast_project(m,ct,testx,1,c,scores,err,sizeof(err)));
   CHECK(scores[0]==0 && scores[1]==0);
   THD_pls_contrasts_free(ct); THD_pls_free(m); CHECK(live==0);
   return 0;
}

/* Bootstrap maps deliberately repeat subjects; both X and Y move together.
   Degeneracies have distinct statuses and never return a reduced-feature fit. */
static int bootstrap_contract(void)
{
   char err[512]="";
   int ss[]={2,0,3,1,0,2,1,3},gg[]={1,0,1,0,0,1,0,1},cc[]={1,0,0,1,1,0,0,1};
   int sources[]={1,1,2,2, 0,0,3,3},rows[16],expected[]={0,6,5,3,3,5,6,0};
   int i,calls,baseline,status;
   THD_pls_design *d=THD_pls_design_create(8,4,2,2,ss,gg,cc,err,sizeof(err));
   THD_pls_model *m,*fit=NULL;
   CHECK(d); CHECK(THD_pls_bootstrap_rows(d,2,sources,rows,err,sizeof(err)));
   for (i=0;i<8;i++) CHECK(rows[i]==expected[i]);
   sources[7]=4; for(i=0;i<16;i++) rows[i]=-99;
   CHECK(!THD_pls_bootstrap_rows(d,2,sources,rows,err,sizeof(err)));
   for(i=0;i<16;i++) CHECK(rows[i]==-99); /* No partial output for a bad later draw. */
   sources[7]=0; CHECK(!THD_pls_bootstrap_rows(d,2,sources,rows,err,sizeof(err)));
   sources[7]=-1; CHECK(!THD_pls_bootstrap_rows(d,2,sources,rows,err,sizeof(err)));
   CHECK(!THD_pls_bootstrap_rows(d,1,sources,sources,err,sizeof(err)));
   THD_pls_design_free(d); CHECK(!live);
   {
      int s[]={0,1,2,3},g[]={0,0,0,0},c[]={0,0,0,0};
      int draw[]={0,1,1,3},identity[]={0,1,2,3},constant[]={0,0,0,0},cy[]={0,1,0,1};
      float x[]={0,7, 1,7, 3,7, 6,7},y[]={0,0,1,2};
      d=THD_pls_design_create(4,4,1,1,s,g,c,err,sizeof(err)); CHECK(d);
      m=THD_pls_behavior_fit(d,x,2,y,1,THD_PLS_COVARIANCE,1e-10,err,sizeof(err)); CHECK(m);
      baseline=live;
      CHECK(THD_pls_bootstrap_fit(d,m,x,y,identity,&fit,err,sizeof(err))==THD_PLS_BOOT_OK);
      CHECK(fit->p==1 && fit->feature[0]==0 && NEAR(fit->cross[0],m->cross[0])); THD_pls_free(fit);
      alloc_call=0;
      CHECK(THD_pls_bootstrap_fit(d,m,x,y,draw,&fit,err,sizeof(err))==THD_PLS_BOOT_OK);
      calls=alloc_call;
      /* Paired rows: X={0,1,1,6}, Y={0,0,0,2}; covariance=8/3. */
      CHECK(NEAR(fit->cross[0],8./3.) && NEAR(fit->xmean[0],2.) && NEAR(fit->ymean[0],.5));
      THD_pls_free(fit); CHECK(live==baseline);
      for(i=1;i<=calls;i++) {
         alloc_call=0; fail_call=i;
         status=THD_pls_bootstrap_fit(d,m,x,y,draw,&fit,err,sizeof(err));
         CHECK(status==THD_PLS_BOOT_ERROR && !fit && live==baseline);
      }
      fail_call=0;
      CHECK(THD_pls_bootstrap_fit(d,m,x,y,constant,&fit,err,sizeof(err))==THD_PLS_BOOT_CONSTANT_X && !fit);
      CHECK(THD_pls_bootstrap_fit(d,m,x,y,cy,&fit,err,sizeof(err))==THD_PLS_BOOT_CONSTANT_Y && !fit);
      draw[0]=9; CHECK(THD_pls_bootstrap_fit(d,m,x,y,draw,&fit,err,sizeof(err))==THD_PLS_BOOT_ERROR && !fit);
      draw[0]=0; x[0]=NAN;
      CHECK(THD_pls_bootstrap_fit(d,m,x,y,draw,&fit,err,sizeof(err))==THD_PLS_BOOT_ERROR && !fit); x[0]=0;
      CHECK(NEAR(m->xmean[0],2.5) && NEAR(m->ymean[0],.75) && live==baseline);
      THD_pls_free(m); THD_pls_design_free(d); CHECK(!live);
   }
   {
      int s[]={0,0,1,1},g[]={0,0,0,0},c[]={0,1,0,1},draw[]={0,0},good[]={1,1};
      float x[]={1,1,1,-1};
      d=THD_pls_design_create(4,2,1,2,s,g,c,err,sizeof(err)); CHECK(d);
      m=THD_pls_task_fit(d,x,1,1e-10,err,sizeof(err)); CHECK(m);
      CHECK(THD_pls_bootstrap_fit(d,m,x,NULL,draw,&fit,err,sizeof(err))==THD_PLS_BOOT_RANK_LOSS && !fit);
      CHECK(THD_pls_bootstrap_fit(d,m,x,NULL,good,&fit,err,sizeof(err))==THD_PLS_BOOT_OK);
      CHECK(NEAR(fit->cross[0],1.) && NEAR(fit->cross[1],-1.)); THD_pls_free(fit);
      CHECK(THD_pls_bootstrap_fit(d,m,x,x,good,&fit,err,sizeof(err))==THD_PLS_BOOT_ERROR && !fit);
      THD_pls_free(m); THD_pls_design_free(d); CHECK(!live);
   }
   return 0;
}

/* Exhaustive independent assignment reference for tiny rectangular fixtures. */
static double brute_assignment(const double *score, int k, int l, int row,
   int used, int forbid)
{
   double best=-INFINITY;
   int j;
   if(row==k) return 0;
   for(j=0;j<l;j++) if(!(used&(1<<j)) && row*l+j!=forbid) {
      double value=fabs(score[row*l+j])+brute_assignment(score,k,l,row+1,used|(1<<j),forbid);
      if(value>best) best=value;
   }
   return best;
}

static int alignment_contract(void)
{
   char err[512]="";
   int feature[]={0,1,2},assignment[5],i,j,k,l,baseline,calls;
   double score[20],total;
   double sr[]={3,2,1},sf[]={3,2,1};
   double ur[]={1,0,0,0,1,0,0,0,1},vr[]={1,0,0,0,1,0,0,0,1};
   double uf[]={0,1,0,0,0,-1,-1,0,0},vf[]={0,1,0,0,0,-1,-1,0,0};
   THD_svd rs={3,3,3,2,ur,sr,vr,0},fs={3,3,3,3,uf,sf,vf,0};
   THD_pls_model ref={0},fit={0}; THD_pls_alignment *a;
   for(k=1;k<=4;k++) for(l=k;l<=5;l++) {
      for(i=0;i<k*l;i++) score[i]=sin((i+1)*3.7+k);
      for(j=-1;j<k*l;j++) {
         double brute=brute_assignment(score,k,l,0,0,j);
         CHECK(pls_assignment(score,k,l,j,assignment,&total));
         CHECK((isinf(brute) && total==brute) || NEAR(total,brute));
      }
   }
   ref.p=fit.p=3; ref.ninput=fit.ninput=3; ref.q=fit.q=3;
   ref.ncell=fit.ncell=ref.ncondition=fit.ncondition=1;
   ref.feature=fit.feature=feature; ref.svd=&rs; fit.svd=&fs;
   baseline=live; alloc_call=0;
   a=THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err)); CHECK(a);
   calls=alloc_call;
   CHECK(a->source[0]==1 && a->source[1]==2 && a->sign[0]==1 && a->sign[1]==-1);
   CHECK(!a->flags[0] && !a->flags[1] && a->subspace_valid);
   CHECK(NEAR(a->subspace_u,1.) && NEAR(a->subspace_v,1.));
   CHECK(uf[5]==-1 && sf[0]==3); THD_pls_alignment_free(a); CHECK(live==baseline);
   for(i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i;
      CHECK(!THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err))); CHECK(live==baseline);
   }
   fail_call=0;
   sr[1]=3-1e-8;
   a=THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err)); CHECK(a);
   CHECK((a->flags[0]&1) && (a->flags[1]&1) && a->subspace_valid); THD_pls_alignment_free(a);
   sr[2]=sr[1];
   a=THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err)); CHECK(a);
   CHECK(!a->subspace_valid && isnan(a->subspace_v)); THD_pls_alignment_free(a);
   sr[0]=3; sr[1]=2; sr[2]=1; sf[1]=3-1e-8;
   a=THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err)); CHECK(a);
   CHECK((a->flags[0]&THD_PLS_ALIGN_DRAW_GAP) && !a->subspace_valid);
   THD_pls_alignment_free(a);
   /* A rotation inside a tied two-mode block is stable as a subspace, not as
      uniquely identifiable vectors. Both assignment choices are optimal. */
   sr[0]=sr[1]=sf[0]=sf[1]=3; sr[2]=sf[2]=1; fs.rank=2;
   for(i=0;i<9;i++) uf[i]=vf[i]=0;
   uf[0]=uf[1]=uf[4]=vf[0]=vf[1]=vf[4]=sqrt(.5);
   uf[3]=vf[3]=-sqrt(.5); uf[8]=vf[8]=1;
   a=THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err)); CHECK(a);
   CHECK(a->flags[0]==7 && a->flags[1]==7 && a->subspace_valid);
   CHECK(NEAR(a->subspace_u,1.) && NEAR(a->subspace_v,1.)); THD_pls_alignment_free(a);
   uf[0]=NAN; CHECK(!THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err))); uf[0]=sqrt(.5);
   CHECK(!THD_pls_align(&ref,&fit,-1,1e-8,err,sizeof(err)));
   rs.rank=0; CHECK(!THD_pls_align(&ref,&fit,1e-6,1e-8,err,sizeof(err)));
   CHECK(live==baseline); return 0;
}

static int bootstrap_moment_contract(int interval_method)
{
   char err[512]="";
   int sub[]={0,1,2,3},group[]={0,0,0,0},condition[]={0,0,0,0};
   int subjects[]={0,1,2,3, 0,1,1,3, 0,2,2,3},bad[]={0,1,2,3, 0,0,0,0};
   float x[]={0,0,1,0,0,1,2,3},y[]={0,1,2,3};
   THD_pls_design *d=THD_pls_design_create(4,4,1,1,sub,group,condition,err,sizeof(err));
   THD_pls_model *m,*fit; THD_pls_bootstrap *r; THD_pls_alignment *a;
   double samples[6]; int i,j,calls,baseline;
   {
      double endpoints[]={-1,1},ties[]={-1,-.5,0,0,1};
      CHECK(NEAR(pls_percentile(endpoints,2,.025),-.95));
      CHECK(NEAR(pls_percentile(endpoints,2,.975),.95));
      CHECK(NEAR(pls_percentile(ties,5,.025),-.95));
      CHECK(NEAR(pls_percentile(ties,5,.975),.9));
   }
   CHECK(d); m=THD_pls_behavior_fit(d,x,2,y,1,1,1e-10,err,sizeof(err)); CHECK(m);
   baseline=live;
   for(i=0;i<3;i++) {
      CHECK(THD_pls_bootstrap_fit(d,m,x,y,subjects+4*i,&fit,err,sizeof(err))==0);
      a=THD_pls_align(m,fit,1e-6,1e-8,err,sizeof(err)); CHECK(a);
      for(j=0;j<2;j++) samples[2*i+j]=a->sign[0]*fit->svd->v[j];
      THD_pls_alignment_free(a); THD_pls_free(fit);
   }
   alloc_call=0; r=THD_pls_bootstrap_run_interval(d,m,x,y,3,subjects,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
   calls=alloc_call;
   CHECK(r->interval_method==interval_method);
   if (interval_method==THD_PLS_INTERVAL_CONE) CHECK(r->u_cosine && r->u_cosine[0]==1);
   else CHECK(!r->u_cosine);
   CHECK(r->u_rows==1 && r->u_valid[0] && NEAR(r->u_low[0],1.) && NEAR(r->u_high[0],1.));
   CHECK(r->mode_count[0]==3 && !r->mode_flags[0] && r->subspace_count==3);
   for(j=0;j<2;j++) {
      double mean=(samples[j]+samples[2+j]+samples[4+j])/3,variance=0;
      for(i=0;i<3;i++) variance+=(samples[2*i+j]-mean)*(samples[2*i+j]-mean);
      CHECK(r->valid[j] && NEAR(r->mean[j],mean) && NEAR(r->se[j],sqrt(variance/2)));
      CHECK(NEAR(r->bsr[j],m->svd->v[j]/sqrt(variance/2)));
   }
   THD_pls_bootstrap_free(r); CHECK(live==baseline);
   for(i=1;i<=calls;i++) {
      alloc_call=0; fail_call=i;
      CHECK(!THD_pls_bootstrap_run_interval(d,m,x,y,3,subjects,1e-6,1e-8,interval_method,err,sizeof(err)));
      CHECK(live==baseline);
   }
   fail_call=0;
   CHECK(!THD_pls_bootstrap_run_interval(d,m,x,y,3,subjects,1e-6,1e-8,2,err,sizeof(err)));
   r=THD_pls_bootstrap_run_interval(d,m,x,y,2,bad,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
   CHECK(r->refit_count[1]==1 && r->status[1]==1 && r->mode_flags[0]==8);
   CHECK(!r->valid[0] && isnan(r->mean[0]) && isnan(r->se[0]) && isnan(r->bsr[0]));
   CHECK(!r->u_valid[0] && isnan(r->u_low[0]) && isnan(r->u_high[0]));
   THD_pls_bootstrap_free(r);
   bad[7]=9; CHECK(!THD_pls_bootstrap_run_interval(d,m,x,y,2,bad,1e-6,1e-8,interval_method,err,sizeof(err)));
   CHECK(strstr(err,"draw 2"));
   CHECK(!THD_pls_bootstrap_run_interval(d,m,x,y,1,subjects,1e-6,1e-8,interval_method,err,sizeof(err)));
   CHECK(!THD_pls_bootstrap_run_interval(d,m,x,y,INT_MAX,subjects,1e-6,1e-8,interval_method,err,sizeof(err)));
   CHECK(strstr(err,"256 MiB"));
   THD_pls_free(m);
   /* One positive unit salience is exactly constant across these draws. */
   m=THD_pls_behavior_fit(d,y,1,y,1,1,1e-10,err,sizeof(err)); CHECK(m);
   r=THD_pls_bootstrap_run_interval(d,m,y,y,3,subjects,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
   CHECK(r->mode_count[0]==3 && r->se[0]==0 && !r->valid[0] && isnan(r->bsr[0]));
   CHECK(r->u_valid[0] && r->u_low[0]==1 && r->u_high[0]==1);
   THD_pls_bootstrap_free(r); THD_pls_free(m);
   {
      float tied[]={-1,-1,-1,1,1,-1,1,1};
      int same[]={0,1,2,3,0,1,2,3},rankloss[]={0,1,2,3,0,3,0,3};
      m=THD_pls_behavior_fit(d,tied,2,tied,2,1,1e-10,err,sizeof(err)); CHECK(m);
      r=THD_pls_bootstrap_run_interval(d,m,tied,tied,2,same,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
      CHECK((r->mode_flags[0]&3)==3 && (r->mode_flags[1]&3)==3);
      CHECK(r->subspace_count==2 && NEAR(r->subspace_u,1.) && NEAR(r->subspace_v,1.));
      for(i=0;i<4;i++) {
         CHECK(!r->valid[i] && isnan(r->bsr[i]));
         CHECK(!r->u_valid[i] && isnan(r->u_low[i]) && isnan(r->u_high[i]));
      }
      THD_pls_bootstrap_free(r);
      r=THD_pls_bootstrap_run_interval(d,m,tied,tied,2,rankloss,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
      CHECK(r->refit_count[3]==1 && r->status[1]==THD_PLS_BOOT_RANK_LOSS);
      for(i=0;i<4;i++) {
         CHECK(!r->valid[i] && isnan(r->mean[i]));
         CHECK(!r->u_valid[i] && isnan(r->u_low[i]) && isnan(r->u_high[i]));
      }
      THD_pls_bootstrap_free(r); THD_pls_free(m);
   }
   /* Only the tied pair is invalid: the separated first mode keeps its U
      intervals even though all three modes share one subspace diagnostic. */
   {
      float partial[]={-2,-1,-1, -2,1,1, 2,-1,1, 2,1,-1};
      int same[]={0,1,2,3,0,1,2,3};
      m=THD_pls_behavior_fit(d,partial,3,partial,3,1,1e-10,err,sizeof(err)); CHECK(m);
      r=THD_pls_bootstrap_run_interval(d,m,partial,partial,2,same,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
      CHECK(r->k==3 && !r->mode_flags[0] && r->mode_flags[1] && r->mode_flags[2]);
      for(i=0;i<3;i++) for(j=0;j<3;j++) {
         int ix=i*3+j;
         CHECK(r->u_valid[ix]==(j==0));
         if(j==0) CHECK(NEAR(r->u_low[ix],m->svd->u[ix]) && NEAR(r->u_high[ix],m->svd->u[ix]));
         else CHECK(isnan(r->u_low[ix]) && isnan(r->u_high[ix]));
      }
      THD_pls_bootstrap_free(r); THD_pls_free(m);
   }
   {
      float bx[]={0,1,3,6},by[]={0,0,1,2};
      int constant_y[]={0,1,2,3,0,1,0,1};
      m=THD_pls_behavior_fit(d,bx,1,by,1,1,1e-10,err,sizeof(err)); CHECK(m);
      r=THD_pls_bootstrap_run_interval(d,m,bx,by,2,constant_y,1e-6,1e-8,interval_method,err,sizeof(err)); CHECK(r);
      CHECK(r->refit_count[2]==1 && r->mode_flags[0]==8);
      CHECK(!r->u_valid[0] && isnan(r->u_low[0]) && isnan(r->u_high[0]));
      THD_pls_bootstrap_free(r); THD_pls_free(m);
   }
   THD_pls_design_free(d);
   CHECK(!live); return 0;
}

/* Held-out features/outcomes (even nonfinite ones) cannot affect a subset fit;
   independent selections can retain different feature sets. */
static int subject_fit_contract(void)
{
   char err[512]="";
   int sub[]={0,1,2,3,4,5,6,7},group[]={0,0,0,0,1,1,1,1},condition[]={0,0,0,0,0,0,0,0};
   unsigned char selected[]={1,0,1,0,1,0,1,0},other[]={0,1,0,1,0,1,0,1};
   float x[]={0,7,1,8,2,7,3,9,4,7,5,6,7,7,8,5},y[]={0,1,3,2,4,6,8,7};
   THD_pls_design *d=THD_pls_design_create(8,8,2,1,sub,group,condition,err,sizeof(err));
   THD_pls_model *a,*b,*again; THD_pls_alignment *match;
   int i,calls,baseline;
   CHECK(d); baseline=live; alloc_call=0;
   a=THD_pls_subject_fit(d,THD_PLS_BEHAVIOR,THD_PLS_CORRELATION,x,2,y,1,1e-10,selected,err,sizeof(err)); CHECK(a);
   calls=alloc_call; CHECK(a->nrow==4 && a->p==1 && a->feature[0]==0);
   THD_pls_free(a); CHECK(live==baseline);
   for(i=1;i<=calls;i++) {
      alloc_call=0;fail_call=i;
      CHECK(!THD_pls_subject_fit(d,THD_PLS_BEHAVIOR,0,x,2,y,1,1e-10,selected,err,sizeof(err)));
      CHECK(live==baseline);
   }
   fail_call=0;
   a=THD_pls_subject_fit(d,0,0,x,2,y,1,1e-10,selected,err,sizeof(err));CHECK(a);
   b=THD_pls_subject_fit(d,0,0,x,2,y,1,1e-10,other,err,sizeof(err));CHECK(b && b->p==2);
   baseline=live;alloc_call=0;match=THD_pls_align_features(a,b,1e-6,1e-8,err,sizeof(err));CHECK(match);
   calls=alloc_call;THD_pls_alignment_free(match);CHECK(live==baseline);
   for(i=1;i<=calls;i++) {
      alloc_call=0;fail_call=i;
      CHECK(!THD_pls_align_features(a,b,1e-6,1e-8,err,sizeof(err)));CHECK(live==baseline);
   }
   fail_call=0;
   for(i=0;i<8;i++) if(!selected[i]) {x[i*2]=x[i*2+1]=NAN;y[i]=NAN;}
   again=THD_pls_subject_fit(d,0,0,x,2,y,1,1e-10,selected,err,sizeof(err));CHECK(again);
   CHECK(again->p==a->p && again->svd->s[0]==a->svd->s[0]);
   for(i=0;i<a->ncell;i++) CHECK(again->xmean[i]==a->xmean[i] && again->ymean[i]==a->ymean[i]);
   THD_pls_free(again);THD_pls_free(a);THD_pls_free(b);
   selected[0]=2;CHECK(!THD_pls_subject_fit(d,0,0,x,2,y,1,1e-10,selected,err,sizeof(err)));
   selected[0]=0;CHECK(!THD_pls_subject_fit(d,0,0,x,2,y,1,1e-10,selected,err,sizeof(err)));
   THD_pls_design_free(d);CHECK(!live);return 0;
}

/* Nested calibration owns every failure path, retains all inner statuses,
   and leaves the outer BSR contract intact when only an interval fails. */
static int nested_contract(void)
{
   int s[]={0,1,2,3},g[]={0,0,0,0},c[]={0,0,0,0};
   int outer[]={0,1,2,3,0,1,2,3},inner[]={0,1,2,3,0,1,2,3,0,1,2,3,0,1,2,3};
   float x[]={-3,-1,1,3},y[]={-3,-1,1,3};
   char err[512]; int base,nalloc,j;
   THD_pls_design *d=THD_pls_design_create(4,4,1,1,s,g,c,err,sizeof(err));
   THD_pls_model *m; THD_pls_bootstrap *r;
   double ordered[]={0,.25,.25,1};
   CHECK(d);
   m=THD_pls_behavior_fit(d,x,1,y,1,THD_PLS_COVARIANCE,THD_PLS_RANK_TOL,err,sizeof(err)); CHECK(m);
   CHECK(pls_required_level(ordered,4,0)==0);
   CHECK(NEAR(pls_required_level(ordered,4,.25),1./3.));
   CHECK(pls_required_level(ordered,4,1)==1);
   CHECK(isinf(pls_required_level(ordered,4,2)));
   CHECK(pls_percentile(ordered,4,1)==1);
   base=live; alloc_call=0;
   r=THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,2,inner,1e-6,1e-8,err,sizeof(err)); CHECK(r);
   nalloc=alloc_call;
   CHECK(!r->u_flags[0] && !r->tail_unresolved[0] && r->u_valid[0]);
   CHECK(r->calibrated_level[0]==0 && r->u_cosine[0]==1);
   CHECK(r->u_low[0]==r->u_high[0] && !r->valid[0] && r->se[0]==0);
   CHECK(r->inner_status[0]==2 && r->inner_status[4]==2);
   THD_pls_bootstrap_free(r); CHECK(live==base);
   for (j=1;j<=nalloc;j++) {
      alloc_call=0; fail_call=j;
      r=THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,2,inner,1e-6,1e-8,err,sizeof(err));
      CHECK(!r && live==base);
   }
   fail_call=0;
   CHECK(!THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,1,inner,1e-6,1e-8,err,sizeof(err)));
   CHECK(!THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,INT_MAX,inner,1e-6,1e-8,err,sizeof(err)));
   CHECK(!THD_pls_bootstrap_run_interval(d,m,x,y,2,outer,1e-6,1e-8,THD_PLS_INTERVAL_NESTED,err,sizeof(err)));
   inner[15]=4;
   CHECK(!THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,2,inner,1e-6,1e-8,err,sizeof(err)));
   CHECK(live==base); inner[15]=3;
   x[0]=NAN;
   CHECK(!THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,2,inner,1e-6,1e-8,err,sizeof(err)));
   CHECK(live==base); x[0]=-3;
   for(j=0;j<4;j++) inner[j]=0;
   r=THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,2,inner,1e-6,1e-8,err,sizeof(err)); CHECK(r);
   CHECK(!r->mode_flags[0] && r->mode_count[0]==2 && r->se[0]==0);
   CHECK(r->u_flags[0]==8 && !r->u_valid[0] && isnan(r->u_low[0]));
   CHECK(isnan(r->calibrated_level[0]) && !r->tail_unresolved[0]);
   CHECK(r->inner_status[0]==1 && r->inner_status[1]==1 && r->inner_status[4]==2);
   THD_pls_bootstrap_free(r);
   for(j=0;j<4;j++) { outer[j]=0; inner[j]=j; }
   r=THD_pls_bootstrap_run_nested(d,m,x,y,2,outer,2,inner,1e-6,1e-8,err,sizeof(err)); CHECK(r);
   CHECK(r->mode_flags[0]==8 && r->u_flags[0]==8 && r->inner_flags[0]==8 && r->inner_count[0]==0);
   CHECK(r->inner_status[1]==2 && r->inner_status[4]==2);
   THD_pls_bootstrap_free(r); CHECK(live==base);
   THD_pls_free(m); THD_pls_design_free(d); CHECK(!live);
   return 0;
}

/* Exercise discarded-boundary ties and cell-specific held-out summaries;
   no fit or frontend writer participates in these analytic checks. */
static int evaluation_summary_contract(void)
{
   char err[256]="";
   double singular[]={10,2,2+1e-8};
   THD_svd svd={0};
   int flags[2],rows[]={0,1,2,3},cells[]={0,1,0,1},count,complete;
   double x[]={1,10,3,14},y[]={2,9,6,5},constant[]={2,2,2,2};
   double coefficients[]={-1,1};
   THD_pls_design design={0};THD_pls_contrasts contrast={0};
   svd.s=singular;svd.rank=2;svd.r=3;
   THD_pls_reference_flags(&svd,1e-6,flags);
   CHECK(flags[0]==0 && flags[1]==THD_PLS_ALIGN_REFERENCE_GAP);
   design.nrow=4;design.ncell=2;design.ngroup=1;design.ncondition=2;design.row_cell=cells;
   contrast.k=1;contrast.coefficient=coefficients;
   CHECK(NEAR(THD_pls_score_correlation(&design,4,rows,1,x,y,0,0,&count),1) && count==2);
   CHECK(NEAR(THD_pls_score_correlation(&design,4,rows,1,x,y,1,0,&count),-1) && count==2);
   CHECK(isnan(THD_pls_score_correlation(&design,4,rows,1,x,constant,0,0,&count)));
   CHECK(isnan(THD_pls_score_correlation(&design,1,rows,1,x,y,0,0,&count)) && count==1);
   CHECK(NEAR(THD_pls_score_contrast(&design,&contrast,4,rows,1,x,0,0,0,&complete),10) && complete);
   THD_pls_score_contrast(&design,&contrast,1,rows,1,x,0,0,0,&complete);
   CHECK(!complete);
   return 0;
}

int main(void)
{
   char err[256]="";
   int s[]={0,1,2,3}, g[]={0,0,0,0}, c[]={0,0,0,0}, i,j,nalloc,baseline;
   float x[]={-3,6,7, -1,2,7, 1,-2,7, 3,-6,7}, y[]={-3,-1,1,3};
   THD_pls_design *d=THD_pls_design_create(4,4,1,1,s,g,c,err,sizeof(err));
   THD_pls_model *m;
   double xs[4],ys[4],xnewscore,ynewscore;
   float newx[]={5,-10,123},newy[]={100};
   CHECK(d);
   for (i=0;i<2;i++) {
      m=THD_pls_behavior_fit(d,x,3,y,1,i,1e-10,err,sizeof(err)); CHECK(m);
      CHECK(m->p==2 && m->feature[0]==0 && m->feature[1]==1 && m->svd->rank==1);
      CHECK(NEAR(m->cross[0],i?20./3.:1.) && NEAR(m->cross[1],i?-40./3.:-1.));
      CHECK(NEAR(m->svd->s[0],i?sqrt(5.)*20./3.:sqrt(2.)));
      CHECK(THD_pls_project(m,x,y,4,c,xs,ys,err,sizeof(err)));
      CHECK(NEAR(fabs(xs[0]),i?3.*sqrt(5.):3.*sqrt(2.)/sqrt(20./3.)));
      CHECK(THD_pls_project(m,newx,newy,1,c,&xnewscore,&ynewscore,err,sizeof(err)));
      CHECK(NEAR(xnewscore,-5.*xs[0]/3.));
      /* Projection uses training centering/scales even for a single new row;
         changing test Y cannot change brain scores or the fitted model. */
      CHECK(NEAR(fabs(ynewscore),i?100.:100./sqrt(20./3.)));
      newy[0]=-40;
      CHECK(THD_pls_project(m,newx,newy,1,c,xs,ys,err,sizeof(err)));
      CHECK(NEAR(xs[0],xnewscore)); newy[0]=100;
      CHECK(THD_pls_project(m,newx,NULL,1,c,xs,NULL,err,sizeof(err)));
      CHECK(!THD_pls_project(m,newx,NULL,1,c,xs,ys,err,sizeof(err)));
      c[0]=1; CHECK(!THD_pls_project(m,newx,NULL,1,c,xs,NULL,err,sizeof(err))); c[0]=0;
      THD_pls_free(m);
   }
   /* A true orthogonal null is a valid zero-rank model, not a numerical error. */
   { float xx[]={-1,1,-1,1}, yy[]={-1,-1,1,1};
     m=THD_pls_behavior_fit(d,xx,1,yy,1,1,1e-10,err,sizeof(err)); CHECK(m);
     CHECK(m->svd->rank==0 && isnan(m->fraction[0]));
     CHECK(THD_pls_project(m,xx,yy,4,c,NULL,NULL,err,sizeof(err))); THD_pls_free(m);
   }
   x[2]=NAN; CHECK(!THD_pls_behavior_fit(d,x,3,y,1,0,1e-10,err,sizeof(err))); x[2]=7;
   y[0]=INFINITY; CHECK(!THD_pls_behavior_fit(d,x,3,y,1,0,1e-10,err,sizeof(err))); y[0]=-3;
   { float constant[]={1,1,1,1};
     CHECK(!THD_pls_behavior_fit(d,x,3,constant,1,1,1e-10,err,sizeof(err)));
     CHECK(!THD_pls_behavior_fit(d,constant,1,y,1,0,1e-10,err,sizeof(err)));
   }
   /* Model owns fitted state: release design and overwrite the training data. */
   m=THD_pls_behavior_fit(d,x,3,y,1,0,1e-10,err,sizeof(err)); CHECK(m);
   THD_pls_design_free(d); memset(x,0,sizeof(x)); memset(y,0,sizeof(y));
   CHECK(THD_pls_project(m,newx,newy,1,c,xs,ys,err,sizeof(err)));
   CHECK(NEAR(fabs(xs[0]),5.*sqrt(2.)/sqrt(20./3.))); THD_pls_free(m); CHECK(live==0);

   /* Interleaved complete repeated cells; failures retain row diagnostics. */
   { int ss[]={0,1,0,1},cc[]={0,1,1,0},gg[]={0,0,0,0};
     d=THD_pls_design_create(4,2,1,2,ss,gg,cc,err,sizeof(err)); CHECK(d);
     CHECK(d->row_cell[1]==1 && d->rows[1]==3 && d->count[0]==2); THD_pls_design_free(d);
     CHECK(!THD_pls_design_create(3,2,1,2,ss,gg,cc,err,sizeof(err)) && strstr(err,"missing"));
     cc[2]=0; CHECK(!THD_pls_design_create(4,2,1,2,ss,gg,cc,err,sizeof(err)) && strstr(err,"duplicate")); cc[2]=1;
     gg[2]=1; CHECK(!THD_pls_design_create(4,2,2,2,ss,gg,cc,err,sizeof(err)) && strstr(err,"changes group"));
     gg[2]=0; gg[1]=gg[3]=1;
     CHECK(!THD_pls_design_create(4,2,2,2,ss,gg,cc,err,sizeof(err)) && strstr(err,"two independent"));
   }
   CHECK(live==0);
   alloc_call=0; d=THD_pls_design_create(4,4,1,1,s,g,c,err,sizeof(err)); CHECK(d);
   nalloc=alloc_call; THD_pls_design_free(d);
   for(j=1;j<=nalloc;j++) {
      alloc_call=0; fail_call=j;
      CHECK(!THD_pls_design_create(4,4,1,1,s,g,c,err,sizeof(err))); CHECK(!live);
   }
   fail_call=0; d=THD_pls_design_create(4,4,1,1,s,g,c,err,sizeof(err)); CHECK(d);
   baseline=live;
   { float xx[]={-3,-1,1,3},yy[]={-3,-1,1,3};
     alloc_call=0; m=THD_pls_behavior_fit(d,xx,1,yy,1,0,1e-10,err,sizeof(err)); CHECK(m);
     nalloc=alloc_call; THD_pls_free(m);
     for(j=1;j<=nalloc;j++) {
        alloc_call=0; fail_call=j;
        CHECK(!THD_pls_behavior_fit(d,xx,1,yy,1,0,1e-10,err,sizeof(err))); CHECK(live==baseline);
     }
   }
   fail_call=0; THD_pls_design_free(d); CHECK(!live);
   CHECK(!evaluation_summary_contract());
   CHECK(!task_contract());
   CHECK(!permutation_contract());
   CHECK(!null_contract());
   CHECK(!subject_fit_contract());
   CHECK(!bootstrap_contract());
   CHECK(!alignment_contract());
   CHECK(!bootstrap_moment_contract(THD_PLS_INTERVAL_PERCENTILE));
   CHECK(!bootstrap_moment_contract(THD_PLS_INTERVAL_CONE));
   CHECK(!nested_contract());
   puts("Behavior/task PLS, contrasts, projection, design and allocation contracts passed");
   return 0;
}
