/* Exercise each opt-in component-buffer allocation failure without changing
   production allocation APIs. Link only linalg, EISPACK/f2c and libm. */
#include <stdlib.h>
#include <stdio.h>
static int fail_at, count;
static void *test_calloc(size_t n,size_t size)
{
   if(fail_at && ++count==fail_at)return NULL;
   return calloc(n,size);
}
#define calloc test_calloc
#include "../../../thd_regression.c"
#undef calloc

int main(void)
{
   double parameter[]={2,0};char err[256];int i;
   THD_regression_config cfg={THD_REG_PLS,1,0,0,500,1e-9,parameter,NULL,NULL};
   for(i=1;i<=4;i++) {
      THD_regression *m=THD_regression_alloc(6,3,2,&cfg,err,sizeof(err));
      if(!m)return 1;
      count=0;fail_at=i;
      if(THD_regression_enable_pls_state(m,err,sizeof(err)) || m->pls_weights || m->pls_scores || m->pls_responses || m->pls_ss)return 2;
      fail_at=0;
      if(!THD_regression_enable_pls_state(m,err,sizeof(err)))return 3;
      THD_regression_free(m);
   }
   /* The accumulator owns its object and three buffers; every partial
      allocation must be releasable before a fresh successful attempt. */
   for(i=1;i<=4;i++) {
      THD_plsr_bootstrap *b;
      count=0;fail_at=i;
      b=THD_plsr_bootstrap_alloc(3,2,5,2,err,sizeof(err));
      if(b)return 4;
      fail_at=0;
      b=THD_plsr_bootstrap_alloc(3,2,5,2,err,sizeof(err));
      if(!b)return 5;
      THD_plsr_bootstrap_free(b);
   }
   puts("PASS component and bootstrap allocation failures and recovery");return 0;
}
