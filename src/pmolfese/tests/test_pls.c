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
   CHECK(!task_contract());
   CHECK(!permutation_contract());
   CHECK(!null_contract());
   puts("Behavior/task PLS, contrasts, projection, design and allocation contracts passed");
   return 0;
}
