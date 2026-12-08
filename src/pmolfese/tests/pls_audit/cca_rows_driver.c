/* Non-installed M8d integration adapter: real tables, masked volume inputs,
   row alignment, inference, restored scores, and strict replay. */
#include "thd_cca_io.h"

/* Positional controls are test-only; no 3dCCA options are added.
   table mask result-json save|load indices nc draws seed exact selector order px tol view */
int main(int argc, char **argv)
{
   THD_datatable *dt;
   THD_sampleset *ss;
   THD_sampleset_columns columns = {"Subj",NULL,NULL,NULL,"ID"};
   THD_cca_rows *rows;
   THD_cca_null *test;
   THD_3dim_dataset *maskset;
   byte *mask;
   intvec vox;
   float *x,*y;
   double *xs,*ys;
   int i,nc,drop[2]={0,5},ndrop=0,px;
   char err[512],**xn;
   char *clusters[]={"C0","C1","C2","C3","C4","C5"};
   char *roles[]={"left role","right%role"};
   char *yn[]={"y0","y1"},*cn[]={"(Intercept)","Age","AgeCopy"};
   FILE *fp;
   if(argc!=15) ERROR_exit("cca_rows_driver: expected 14 positional arguments");
   nc=atoi(argv[6]);px=atoi(argv[12]);
   if(nc<0 || nc>3) ERROR_exit("bad nc");
   dt=THD_read_datatable_file(argv[1]);
   ss=THD_sampleset_from_table(dt,&columns,err,sizeof(err));
   THD_free_datatable(dt);
   if(!ss) ERROR_exit("%s",err);
   /* Exercise a nonidentity sample-to-table mapping without rebuilding metadata. */
   if(!strcmp(argv[14],"reverse")) {
      for(i=0;i<ss->nsample/2;i++) {
         int j=ss->nsample-1-i,t;
         char *s=ss->sample_label[i];ss->sample_label[i]=ss->sample_label[j];ss->sample_label[j]=s;
#define SWAP(field) t=ss->field[i];ss->field[i]=ss->field[j];ss->field[j]=t
         SWAP(table_row);SWAP(sample_dset);SWAP(sample_brick);SWAP(subject);
#undef SWAP
      }
   }
   if(!strcmp(argv[14],"duplicate-row")) ss->table_row[1]=ss->table_row[0];
   if(!strcmp(argv[11],"duplicate-clusters")) clusters[1]=clusters[0];
   if(!strcmp(argv[11],"roles")) {char *t=roles[0];roles[0]=roles[1];roles[1]=t;}
   if(!strcmp(argv[11],"clusters")) {char *t=clusters[0];clusters[0]=clusters[5];clusters[5]=t;}
   if(!strcmp(argv[11],"duplicate")) roles[1]=roles[0];
   if(!strcmp(argv[10],"alternate")) {ndrop=nc;drop[1]=4;}
   if(!strcmp(argv[10],"explicit")) ndrop=nc;
   if(ndrop>2) ERROR_exit("unsupported test selector");
   x=THD_mva_load_masked(ss,argv[2],&vox,&maskset,&mask);
   y=THD_sampleset_numeric_columns(ss,(const char *const *)yn,2,err,sizeof(err));
   if(!y) ERROR_exit("%s",err);
   xn=THD_mva_allocate(vox.nar,sizeof(char *));
   for(i=0;i<vox.nar;i++) {char name[48];snprintf(name,sizeof(name),"voxel_%d",vox.ar[i]);xn[i]=strdup(name);}
   if(!strcmp(argv[11],"duplicate-features")) {free(xn[1]);xn[1]=strdup(xn[0]);}
   rows=THD_cca_rows_prepare(ss,"Cluster","Role",6,clusters,2,roles,
      x,vox.nar,xn,y,2,yn,nc,nc ? cn : NULL,ndrop ? drop : NULL,ndrop,px,0,strtod(argv[13],NULL));
   /* Destroy caller data before replay/scores to verify ownership. */
   free(x);free(y);THD_sampleset_free_levels(xn,vox.nar);THD_sampleset_free(ss);
   free(vox.ar);free(mask);DSET_delete(maskset);
   if(!strcmp(argv[4],"load")) {
      fp=fopen(argv[5],"rb");if(!fp) ERROR_exit("cannot open replay");
      THD_cca_rows_load(rows,fp);fclose(fp);
   } else {
      THD_cca_rows_generate(rows,atoi(argv[7]),atoi(argv[8]),atoi(argv[9]));
   }
   /* No inference/result file is allowed until replay validation succeeds. */
   test=THD_cca_cluster_test(rows->fit,rows->permutations.nperm,rows->permutations.rows,
                            rows->permutations.is_exact,err,sizeof(err));
   if(!test) ERROR_exit("%s",err);
   THD_cca_rows_scores(rows,&xs,&ys);
   if(!strcmp(argv[4],"save")) {
      fp=THD_mva_new_text(argv[5]);THD_cca_rows_save(rows,fp);THD_mva_close_text(fp,argv[5]);
   }
   fp=THD_mva_new_text(argv[3]);
   fprintf(fp,"{\"n\":%d,\"k\":%d,\"nperm\":%d,\"exact\":%d,\"rho\":",rows->n,test->k,test->nperm,test->is_exact);
   THD_mva_json_doubles(fp,test->rho,test->k);
   fputs(",\"p\":",fp);THD_mva_json_doubles(fp,test->p,test->k);
   fputs(",\"pfwer\":",fp);THD_mva_json_doubles(fp,test->p_fwer,test->k);
   fputs(",\"statistics\":",fp);THD_mva_json_doubles(fp,test->statistics,(size_t)test->nperm*test->k);
   fputs(",\"xs\":",fp);THD_mva_json_doubles(fp,xs,(size_t)rows->n*test->k);
   fputs(",\"ys\":",fp);THD_mva_json_doubles(fp,ys,(size_t)rows->n*test->k);
   fputs(",\"row_of\":[",fp);
   for(i=0;i<rows->n;i++) fprintf(fp,"%s%d",i ? "," : "",rows->row_of[i]);
   fputs("],\"c\":",fp);THD_mva_json_doubles(fp,rows->c,rows->g*rows->nc);
   fputs("}\n",fp);THD_mva_close_text(fp,argv[3]);
   free(xs);free(ys);THD_cca_null_free(test);THD_cca_rows_free(rows);
   return 0;
}
