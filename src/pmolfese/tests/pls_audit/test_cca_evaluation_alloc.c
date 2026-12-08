/* Inject failures only in C2 orchestration allocations. Shared sampleset/fold
   and numerical allocators retain their independent ownership and tests. */
#include "thd_cca_io.h"
static int alloc_call,fail_call,live;
static void *eval_test_calloc(size_t n,size_t size)
{
   void *p;if(++alloc_call==fail_call)return NULL;
   p=calloc(n,size);if(p)live++;return p;
}
static void eval_test_free(void *p){if(p)live--;free(p);}
#define calloc eval_test_calloc
#define free eval_test_free
#include "../../../thd_cca_io.c"
#undef calloc
#undef free
#define REQUIRE(c) do{if(!(c)){fprintf(stderr,"FAIL %d: %s (%s), live=%d\n",__LINE__,#c,err,live);return 1;}}while(0)
int main(int argc,char **argv)
{
   THD_sampleset_columns columns={"Subj",NULL,NULL,NULL,"ID"};
   THD_sampleset *ss;THD_datatable *dt;THD_cca_eval_spec s={0};THD_cca_evaluation *r,*failed;
   const char *levels[]={"f0","f1","f2","f3"},*xn[]={"x0","x1","x2","x3"},*yn[]={"y0","y1","y2"},*zn[]={"z0","z1"};
   float *x,*y;char err[512]="";int i,j,calls,checks,base_live,n;
   if(argc!=2)return 2;
   dt=THD_read_datatable_file(argv[1]);ss=THD_sampleset_from_table(dt,&columns,err,sizeof(err));THD_free_datatable(dt);REQUIRE(ss);
   n=ss->nsample;x=calloc((size_t)n*4,sizeof(float));y=calloc((size_t)n*3,sizeof(float));REQUIRE(x && y);
   for(i=0;i<n;i++){
      for(j=0;j<4;j++)x[4*i+j]=sin((i+1)*(j+1)*.3)+cos(i*(j+2)*.7);
      for(j=0;j<3;j++)y[3*i+j]=cos((i+1)*(j+2)*.4)+sin(i*(j+1)*.8);
   }
   s.samples=ss;s.unit_column="Unit";s.fold_column="Fold";s.nlevels=4;s.levels=levels;
   s.x=(THD_cca_labeled_matrix){n,4,x,(const char *const *)ss->sample_label,xn};
   s.y=(THD_cca_labeled_matrix){n,3,y,(const char *const *)ss->sample_label,yn};
   s.nz=2;s.znames=zn;s.modes=2;s.rank_tol=1e-10;
   alloc_call=0;r=THD_cca_evaluate(&s,err,sizeof(err));REQUIRE(r);calls=alloc_call;
   for(i=0;i<r->plan->nfold;i++)REQUIRE(!r->fold[i].status);
   THD_cca_evaluation_free(r);REQUIRE(live==0);
   for(i=1;i<=calls;i++){
      alloc_call=0;fail_call=i;failed=THD_cca_evaluate(&s,err,sizeof(err));
      REQUIRE(!failed);REQUIRE(!live);
   }
   fail_call=0;r=THD_cca_evaluate(&s,err,sizeof(err));REQUIRE(r);base_live=live;
   alloc_call=0;REQUIRE(THD_cca_evaluation_check(r,&s,err,sizeof(err)));checks=alloc_call;REQUIRE(live==base_live);
   for(i=1;i<=checks;i++){
      alloc_call=0;fail_call=i;REQUIRE(!THD_cca_evaluation_check(r,&s,err,sizeof(err)));REQUIRE(live==base_live);
   }
   fail_call=0;THD_cca_evaluation_free(r);REQUIRE(live==0);
   free(x);free(y);THD_sampleset_free(ss);
   printf("PASS C2 evaluation %d and provenance-check %d local allocation failures; zero live allocations\n",calls,checks);
   return 0;
}
