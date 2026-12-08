/* Non-installed C2 evaluation adapter using real tables, volume identities,
   shared fold plans, bound projections and strict input-provenance checking. */
#include "thd_cca_io.h"

static void integers(FILE *fp,const char *name,const int *v,int n)
{
   int i;fprintf(fp,"\"%s\":[",name);
   for(i=0;i<n;i++)fprintf(fp,"%s%d",i?",":"",v[i]);fputc(']',fp);
}
static void doubles(FILE *fp,const char *name,const double *v,size_t n)
{fprintf(fp,"\"%s\":",name);THD_mva_json_doubles(fp,v,n);}
static void labels(FILE *fp,const char *name,char **v,int n)
{
   int i;fprintf(fp,"\"%s\":[",name);
   for(i=0;i<n;i++){if(i)fputc(',',fp);THD_mva_json_string(fp,v[i]);}fputc(']',fp);
}
/* Every owned numerical array participates in the leakage/state comparison. */
static void model(FILE *fp,const THD_cca_train *t)
{
   int b;const THD_cca_model *m;
   if(!t){fputs("null",fp);return;}m=t->model;
   fprintf(fp,"{\"n\":%d,\"nz\":%d,\"df\":%d,\"nuisance_rank\":%d,\"k\":%d,\"forced\":%d,"
              "\"px\":%d,\"py\":%d,\"rank_tol\":%.17g,",t->n,t->nz,t->df,t->nuisance_rank,m->k,m->forced,m->pca_x,m->pca_y,m->rank_tol);
   doubles(fp,"rho",m->rho,m->k);fputc(',',fp);integers(fp,"flags",m->flags,m->k);fputc(',',fp);
   doubles(fp,"zmean",t->zmean,t->nz);fputc(',',fp);doubles(fp,"zscale",t->zscale,t->nz);fputc(',',fp);
   doubles(fp,"design_projector",t->design_projector,(size_t)(t->nz+1)*(t->nz+1));
   for(b=0;b<2;b++){
      const THD_cca_transform *v=b?&t->y:&t->x;int j;
      fprintf(fp,",\"%s\":{\"rank\":%d,\"retained\":%d,",b?"y":"x",b?m->rank_y:m->rank_x,v->retained);
      doubles(fp,"mean",v->mean,v->p);fputc(',',fp);doubles(fp,"beta",v->beta,(size_t)(t->nz+1)*v->p);fputc(',',fp);
      doubles(fp,"singular",v->singular,v->nsingular);fputc(',',fp);doubles(fp,"pca",v->pca,(size_t)v->p*v->retained);fputc(',',fp);
      doubles(fp,"weight",b?m->yweight:m->xweight,(size_t)v->p*m->k);fputc(',',fp);
      doubles(fp,"loading",b?m->yloading:m->xloading,(size_t)v->p*m->k);fputc(',',fp);
      doubles(fp,"sd",b?m->ysd:m->xsd,v->p);fputc(',',fp);doubles(fp,"residual_mean",b?m->ymean:m->xmean,v->p);
      fputs(",\"excluded\":[",fp);for(j=0;j<v->p;j++)fprintf(fp,"%s%d",j?",":"",v->excluded[j]);fputs("]}",fp);
   }
   fputc('}',fp);
}
static float *gather(const float *v,int p,const int *rows,int n)
{
   float *out=THD_mva_allocate((size_t)n*p,sizeof(float));int i;
   for(i=0;i<n;i++)memcpy(out+(size_t)i*p,v+(size_t)rows[i]*p,(size_t)p*sizeof(float));return out;
}
static char **names(int n,const char *prefix)
{
   char **v=THD_mva_allocate(n,sizeof(char *));int j;
   for(j=0;j<n;j++){char s[40];snprintf(s,sizeof(s),"%s%d",prefix,j);v[j]=strdup(s);}return v;
}
int main(int argc,char **argv)
{
   THD_datatable *dt;THD_sampleset *ss;THD_sampleset_columns cols={"Subj",NULL,NULL,NULL,"ID"};
   THD_3dim_dataset *maskset;byte *mask;intvec vox;THD_cca_eval_spec s={0};THD_cca_evaluation *r;
   char err[512],**xn,**yn,**zn=NULL,**xids,**yids;float *x,*y;int i,f,block,rejected=0;
   FILE *fp;const char *action;
   if(argc<13)ERROR_exit("table mask output q nz px py modes fixed nlevels action levels...");
   s.y.p=atoi(argv[4]);s.nz=atoi(argv[5]);s.px=atoi(argv[6]);s.py=atoi(argv[7]);s.modes=atoi(argv[8]);
   s.fixed=atoi(argv[9]);s.nlevels=atoi(argv[10]);action=argv[11];
   if(s.y.p<1 || s.y.p>128 || s.nz<0 || s.nz>128 || s.nlevels<2 || argc!=12+s.nlevels)ERROR_exit("bad adapter dimensions");
   s.levels=(const char *const *)(argv+12);s.rank_tol=THD_CCA_RANK_TOL;
   dt=THD_read_datatable_file(argv[1]);ss=THD_sampleset_from_table(dt,&cols,err,sizeof(err));THD_free_datatable(dt);
   if(!ss)ERROR_exit("%s",err);
   if(!strcmp(action,"reverse"))for(i=0;i<ss->nsample/2;i++){
      int j=ss->nsample-1-i,tmp;char *c=ss->sample_label[i];ss->sample_label[i]=ss->sample_label[j];ss->sample_label[j]=c;
#define SWAP(field) tmp=ss->field[i];ss->field[i]=ss->field[j];ss->field[j]=tmp
      SWAP(table_row);SWAP(sample_dset);SWAP(sample_brick);SWAP(subject);
#undef SWAP
   }
   if(!strcmp(action,"duplicate-table-row"))ss->table_row[1]=ss->table_row[0];
   x=THD_mva_load_masked(ss,argv[2],&vox,&maskset,&mask);s.x.p=vox.nar;
   xn=names(s.x.p,"x");yn=names(s.y.p,"y");if(s.nz)zn=names(s.nz,"z");
   y=THD_sampleset_numeric_columns(ss,(const char *const *)yn,s.y.p,err,sizeof(err));if(!y)ERROR_exit("%s",err);
   xids=THD_mva_allocate(ss->nsample,sizeof(char *));yids=THD_mva_allocate(ss->nsample,sizeof(char *));
   for(i=0;i<ss->nsample;i++)xids[i]=yids[i]=ss->sample_label[i];
   if(!strcmp(action,"misalign-x")){char *t=xids[0];xids[0]=xids[1];xids[1]=t;}
   if(!strcmp(action,"misalign-y")){char *t=yids[0];yids[0]=yids[1];yids[1]=t;}
   if(!strcmp(action,"duplicate-x-schema")){free(xn[1]);xn[1]=strdup(xn[0]);}
   if(!strcmp(action,"empty-x-schema")){free(xn[0]);xn[0]=strdup("");}
   if(!strcmp(action,"duplicate-y-schema")){free(yn[1]);yn[1]=strdup(yn[0]);}
   if(!strcmp(action,"duplicate-z-schema") && s.nz>1){free(zn[1]);zn[1]=strdup(zn[0]);}
   if(!strcmp(action,"nonfinite-x"))x[0]=NAN;
   if(!strcmp(action,"nonfinite-y"))y[0]=NAN;
   if(!strcmp(action,"mismatched-affine"))ss->dset[0]->daxes->ijk_to_dicom_real.m[0][3]+=1;
   if(!strcmp(action,"mismatched-grid"))ss->dset[0]->daxes->nxx++;
   s.samples=ss;s.unit_column="Unit";s.fold_column="Fold";
   s.x.n=s.y.n=ss->nsample;s.x.values=x;s.y.values=y;s.x.names=(const char *const *)xn;s.y.names=(const char *const *)yn;
   s.x.row_ids=(const char *const *)xids;s.y.row_ids=(const char *const *)yids;s.znames=(const char *const *)zn;
   r=THD_cca_evaluate(&s,err,sizeof(err));if(!r)ERROR_exit("%s",err);
   if(!THD_cca_evaluation_check(r,&s,err,sizeof(err)))ERROR_exit("initial check: %s",err);
   if(!strncmp(action,"check-",6)){
      if(!strcmp(action,"check-x"))x[0]+=1;
      else if(!strcmp(action,"check-y"))y[0]+=1;
      else if(!strcmp(action,"check-schema")){char *t=xn[0];xn[0]=xn[1];xn[1]=t;}
      else if(!strcmp(action,"check-zschema")){char *t=zn[0];zn[0]=zn[1];zn[1]=t;}
      else if(!strcmp(action,"check-levels")){char *t=argv[12];argv[12]=argv[13];argv[13]=t;}
      else if(!strcmp(action,"check-source"))ss->sample_brick[0]=ss->sample_brick[1];
      else if(!strcmp(action,"check-table-row"))ss->table_row[0]=ss->table_row[1];
      else if(!strcmp(action,"check-subject"))ss->subject[0]=ss->subject[3];
      else if(!strcmp(action,"check-row-id")){char *t=ss->sample_label[0];ss->sample_label[0]=ss->sample_label[1];ss->sample_label[1]=t;}
      else if(!strcmp(action,"check-px"))s.px++;
      else if(!strcmp(action,"check-modes"))s.modes++;
      else if(!strcmp(action,"check-tol"))s.rank_tol*=2;
      else if(!strcmp(action,"check-affine"))ss->dset[0]->daxes->ijk_to_dicom_real.m[0][3]+=1;
      else if(!strcmp(action,"check-grid"))ss->dset[0]->daxes->nxx++;
      else {
         const char *column=!strcmp(action,"check-unit")?"Unit":!strcmp(action,"check-fold")?"Fold":"z0";
         int col=THD_datatable_column(ss->metadata,(char *)column);
         if(col<0)ERROR_exit("unknown mutation");
         free(DT_CELL(ss->metadata,0,col));DT_CELL(ss->metadata,0,col)=strdup(!strcmp(column,"z0")?"999":"changed");
      }
      if(THD_cca_evaluation_check(r,&s,err,sizeof(err)))ERROR_exit("changed provenance accepted");rejected++;
      if(!strcmp(action,"check-affine"))ss->dset[0]->daxes->ijk_to_dicom_real.m[0][3]-=1;
      if(!strcmp(action,"check-grid"))ss->dset[0]->daxes->nxx--;
   }
   /* Prove no sampleset, label or numeric input is borrowed by the result. */
   free(x);free(y);free(xids);free(yids);THD_sampleset_free_levels(xn,s.x.p);THD_sampleset_free_levels(yn,s.y.p);
   if(zn)THD_sampleset_free_levels(zn,s.nz);THD_sampleset_free(ss);free(vox.ar);free(mask);DSET_delete(maskset);
   fp=THD_mva_new_text(argv[3]);
   fprintf(fp,"{\"protocol\":\"%s\",\"nfold\":%d,",r->protocol,r->plan->nfold);
   labels(fp,"sample",r->sample,r->n);fputc(',',fp);labels(fp,"subject",r->subject,r->n);fputc(',',fp);
   labels(fp,"source",r->source,r->n);fputc(',',fp);labels(fp,"unit",r->unit,r->n);fputc(',',fp);
   labels(fp,"assignment",r->assignment,r->n);fputc(',',fp);labels(fp,"levels",r->levels,r->nlevels);fputc(',',fp);
   integers(fp,"table_row",r->table_row,r->n);fputc(',',fp);integers(fp,"brick",r->brick,r->n);fputc(',',fp);
   integers(fp,"shape",r->shape,3*r->n);fputc(',',fp);doubles(fp,"affine",r->affine,(size_t)12*r->n);fputc(',',fp);
   doubles(fp,"mean",r->mean,r->modes);fputc(',',fp);integers(fp,"count",r->count,r->modes);fputs(",\"folds\":[",fp);
   for(f=0;f<r->plan->nfold;f++){
      THD_cca_eval_fold *fold=&r->fold[f];int ne=r->plan->ntest[f];
      if(f)fputc(',',fp);fputs("{\"name\":",fp);THD_mva_json_string(fp,r->plan->name[f]);
      fprintf(fp,",\"train_units\":%d,\"test_units\":%d,\"status\":%d,\"error\":",fold->train_units,fold->test_units,fold->status);
      THD_mva_json_string(fp,fold->error);fputc(',',fp);integers(fp,"train",r->plan->train[f],r->plan->ntrain[f]);fputc(',',fp);
      integers(fp,"test",r->plan->test[f],ne);fputc(',',fp);doubles(fp,"values",r->values+(size_t)f*r->modes,r->modes);fputc(',',fp);
      integers(fp,"flags",r->flags+(size_t)f*r->modes,r->modes);fputs(",\"model\":",fp);model(fp,fold->fit);
      if(!fold->status){
         int k=fold->fit->model->k;char **ids=THD_mva_allocate(ne,sizeof(char *));double *score=THD_mva_allocate((size_t)ne*k,sizeof(double));
         float *z=r->nz?gather(r->z,r->nz,r->plan->test[f],ne):NULL;
         THD_cca_labeled_matrix zv={ne,r->nz,z,(const char *const *)ids,(const char *const *)r->znames};
         for(i=0;i<ne;i++)ids[i]=r->sample[r->plan->test[f][i]];
         for(block=0;block<2;block++){
            int p=block?r->q:r->p;float *v=gather(block?r->y:r->x,p,r->plan->test[f],ne);
            THD_cca_labeled_matrix input={ne,p,v,(const char *const *)ids,(const char *const *)(block?r->ynames:r->xnames)};
            if(!THD_cca_evaluation_project(r,f,block,&input,r->nz?&zv:NULL,score,err,sizeof(err)))ERROR_exit("bound projection: %s",err);
            if(memcmp(score,block?fold->ys:fold->xs,(size_t)ne*k*sizeof(double)))ERROR_exit("bound projection differs");
            if(f==0 && block==0 && (!strcmp(action,"project-new-values") || !strcmp(action,"project-new-z"))){
               double *expected=THD_mva_allocate((size_t)ne*k,sizeof(double));
               float saved=(!strcmp(action,"project-new-z")?z:v)[0];
               (!strcmp(action,"project-new-z")?z:v)[0]+=7;
               if(!THD_cca_evaluation_project(r,f,block,&input,r->nz?&zv:NULL,score,err,sizeof(err)) ||
                  !THD_cca_train_project(fold->fit,block,v,ne,p,z,r->nz,expected,err,sizeof(err)))ERROR_exit("new values: %s",err);
               if(memcmp(score,expected,(size_t)ne*k*sizeof(double)) || !memcmp(score,fold->xs,(size_t)ne*k*sizeof(double)))
                  ERROR_exit("new bound values failed to change scores as frozen projection predicts");
               (!strcmp(action,"project-new-z")?z:v)[0]=saved;free(expected);
            }
            else if(f==0 && block==0 && !strncmp(action,"project-",8)){
               int target=f;
               if(!strcmp(action,"project-row")){char *t=ids[0];ids[0]=ids[1];ids[1]=t;}
               else if(!strcmp(action,"project-schema"))input.names=(const char *const *)r->ynames;
               else if(!strcmp(action,"project-zschema"))zv.names=(const char *const *)r->xnames;
               else if(!strcmp(action,"project-missing-z"))zv.p=0;
               else if(!strcmp(action,"project-fold"))target=r->plan->nfold;
               else ERROR_exit("unknown project mutation");
               if(THD_cca_evaluation_project(r,target,block,&input,r->nz?&zv:NULL,score,err,sizeof(err)))ERROR_exit("bad bound projection accepted");
               if(!strcmp(action,"project-row")){char *t=ids[0];ids[0]=ids[1];ids[1]=t;}
               zv.names=(const char *const *)r->znames;zv.p=r->nz;rejected++;
            }
            free(v);
         }
         fputc(',',fp);doubles(fp,"xs",fold->xs,(size_t)ne*k);fputc(',',fp);doubles(fp,"ys",fold->ys,(size_t)ne*k);
         free(ids);free(score);free(z);
      }
      fputs(",\"after\":",fp);model(fp,fold->fit);fputc('}',fp);
   }
   fprintf(fp,"],\"rejected_checks\":%d}\n",rejected);THD_mva_close_text(fp,argv[3]);THD_cca_evaluation_free(r);
   return 0;
}
