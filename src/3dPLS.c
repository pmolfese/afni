/* Whole-mask behavioral/task PLSC. AFNI I/O and table roles are kept here;
   thd_pls owns dataset-independent fitting and projection. */
#include "mrilib.h"
#include "thd_datatable.h"
#include "thd_pls.h"
#include "thd_sampleset.h"
#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <unistd.h>

#define PROGRAM "3dPLS"
#define PLS_VERSION "M3.2"

static char *options[]={"-help","-h","-ver","-method","-mode","-behav",
   "-normalization","-rank_tol","-mask","-automask","-prefix",
   "-dataTable","-dataTableFile","-contrasts",NULL};

static void help(void)
{
   printf(
"3dPLS: deterministic behavioral/task partial least squares correlation (PLSC)\n"
"\n"
"Usage:\n"
"  3dPLS -method pls -mode behavior -behav Memory,RT \\\n"
"        -dataTable @subjects.txt -mask group_mask+tlrc -prefix result.nii.gz\n"
"  3dPLS -method pls -mode task -dataTable @tasks.txt -contrasts contrasts.txt \\\n"
"        -mask group_mask+tlrc -prefix task.nii.gz\n"
"\n"
"Required:\n"
"  -method pls             PLSC: behavioral cross-block or centered task means.\n"
"  -mode behavior|task     Explicit analysis mode.\n"
"  -behav COL,...          Required only for behavior: ordered numeric columns.\n"
"  -dataTable @FILE        AFNI whitespace table, or an inline table.\n"
"  -dataTableFile FILE     Equivalent file input; give exactly one table.\n"
"  -mask DSET | -automask  Exactly one is required. See masking below.\n"
"  -prefix PREFIX          Output stem; .nii or .nii.gz selects NIfTI output.\n"
"\n"
"Options:\n"
"  -normalization correlation|covariance  Behavior only; default: correlation.\n"
"  -contrasts FILE         Task only; optional named cell table (see below).\n"
"  -rank_tol T            Relative singular-value cutoff, default 1e-10.\n"
"                         Retain s > T*s_max; T must be in (0,1).\n"
"  -help, -h              This help.  -ver prints the program/AFNI version.\n"
"\n"
"Table (Subj and InputFile required; Group and Condition optional):\n"
"  Subj Group Condition Memory RT InputFile\n"
"  s01  young faces     0.82   612 stats.s01+tlrc[Faces#0_Coef]\n"
"  s01  young houses    0.82   612 stats.s01+tlrc[Houses#0_Coef]\n"
"  ...\n"
"Each row must select exactly one sub-brick. Omitted Group/Condition columns\n"
"each mean a single level 'All'. Every subject must have one row per condition\n"
"and belong to one group; at least two subjects are required in each group.\n"
"For inline tables InputFile must be last. File paths are interpreted relative\n"
"to the working directory. Cell order is first-seen group, then condition.\n"
"Rows, identifiers, resolved datasets/bricks, and cell/Y ordering are saved.\n"
"Missing/nonfinite behavior, duplicate cells and incomplete designs are errors.\n"
"\n"
"Behavioral fit:\n"
"Within each group x condition, center X and Y across subjects. Correlation\n"
"mode also divides each column by its sample SD. Stack R_c=Y_c'X_c/(n_c-1)\n"
"vertically with equal cell weight, then compute R=U diag(s) V'. Brain scores\n"
"are transformed X times V; behavioral scores use that cell's rows of U.\n"
"Constant behavioral columns are errors. Brain features constant in ANY cell\n"
"are excluded from EVERY cell and reported in the validity mask. All matrices\n"
"enter through AFNI's float data/table adapters; accumulation and fitting use\n"
"double precision. Salience maps contain unit V weights in the transformed\n"
"feature space, not structure correlations or regression coefficients.\n"
"Signs are set by the largest absolute brain weight (first voxel breaks ties).\n"
"Near-tied LVs identify a subspace; their individual weights may be unstable.\n"
"\n"
"Task fit:\n"
"At least two Conditions and complete subject-by-condition rows are required.\n"
"Compute a mean brain pattern for each Group x Condition cell, then subtract\n"
"each group's equally weighted mean across its conditions. SVD the resulting\n"
"R=U diag(s) V'. Cells contribute equally even with unequal group sizes.\n"
"No subject-wise SD scaling or behavioral variance exclusion is applied: a\n"
"feature constant within each cell may carry a real condition effect. All\n"
"in-mask finite features remain valid, including globally constant features.\n"
"Subject scores are (X - fitted group mean) V. U indexes cells; no row-level\n"
"Y score is defined. Group main effects are removed. Other centering choices\n"
"are unsupported. -behav and -normalization are errors in task mode.\n"
"\n"
"Fixed task contrasts (-contrasts FILE):\n"
"  Group Condition faces_minus_houses\n"
"  All   faces      1\n"
"  All   houses    -1\n"
"The first two columns must be Group and Condition, followed by one or more\n"
"unique contrast names. Use Group=All if the data table omits Group. Every\n"
"cell must appear exactly once; row order is arbitrary and labels match\n"
"exactly. Contrast column order and names are saved in JSON. Coefficients\n"
"are read as finite doubles and each column is normalized to unit L2 norm.\n"
"Each normalized contrast must sum to zero WITHIN EACH group (tolerance 1e-12).\n"
"Zero/dependent contrasts are errors; dependence uses -rank_tol. Nonorthogonal\n"
"contrasts are allowed and are never orthogonalized or rotated.\n"
"The signed raw brain pattern is R' C, using the full centered task matrix\n"
"even if task LVs were discarded. Its L2 norm is reported separately. Subject\n"
"contrast scores are (X - fitted group mean) times that RAW pattern. Signs\n"
"follow supplied coefficients, without SVD sign fixing. Zero response patterns\n"
"are saved as zero maps/norms/scores. Contrasts supplement the ordinary task\n"
"PLS outputs; norms are not p-values, variance fractions, or omnibus tests.\n"
"\n"
"Masking:\n"
"-mask must select one volume on the input grid; finite nonzero voxels enter.\n"
"-automask uses mri_automask_image on the mean absolute value across SELECTED\n"
"input rows, as in 3dShuffle. Nonfinite or all-zero loaded voxels are excluded before\n"
"automasking. Effect maps may not have suitable intensity structure for this\n"
"procedure; inspect the saved mask. An explicit group mask is preferable.\n"
"Input uses the standard AFNI dataset and float-brick readers. These may\n"
"replace invalid file values with zero before PLS sees them; 3dPLS does not\n"
"override that behavior or recover a source-data validity mask. Nonfinite\n"
"values remaining after loading are errors with an explicit mask. The .valid\n"
"output reports PLS feature selection, not original file-value validity.\n"
"No resampling/grid alignment is performed. Volume input only.\n"
"\n"
"Outputs (PREFIX's .nii[.gz] suffix is removed for text files):\n"
"  PREFIX.mask       Actual binary analysis mask, before constant exclusions.\n"
"  PREFIX.valid      Binary retained-feature mask.\n"
"  PREFIX.salience   Float LV1_salience,... maps for retained LVs only.\n"
"  PREFIX.lv.1D      All singular values, squared-norm fractions, retained flag.\n"
"  PREFIX.ysal.1D    cell y_column lv salience (retained LVs).\n"
"  PREFIX.scores.1D  Original row order: row X_LV1... Y_LV1... (retained LVs).\n"
"                    Task mode omits Y scores and uses y_column=0 in .ysal.1D.\n"
"  PREFIX.rows.tsv   Row identities, cell, resolved base brick and label.\n"
"  PREFIX.json       Schema, options, geometry, labels, feature mapping, fitted\n"
"                    means/scales, input identities and version provenance.\n"
"With -contrasts, also write (C1,... follow the file's named columns):\n"
"  PREFIX.contrast                  Float C1_pattern,... raw signed maps.\n"
"  PREFIX.contrasts.1D               contrast pattern_norm (all requested).\n"
"  PREFIX.contrast_scores.1D         row C1 C2 ... raw-pattern subject scores.\n"
"  PREFIX.contrast_coefficients.1D   cell contrast coefficient (normalized).\n"
"Voxel indices in JSON are zero-based AFNI flat indices; table IDs are one-based.\n"
"Fractions describe squared cross-block/centered-mean norm, not X variance/R^2.\n"
"A zero fitted matrix succeeds with rank=0, NaN fractions and no salience\n"
"dataset; score rows then contain row IDs only. No inference is performed, and\n"
"no maps receive statistic codes. Existing outputs are never overwritten.\n"
"PLS regression, CCA, nuisance adjustment, CV and resampling are not\n"
"implemented here. For predictive PLS regression see 3dMVPA -method pls.\n"
"\n"
"Implementation version: %s; AFNI: %s\n",PLS_VERSION,AFNI_VERSION_LABEL);
}

static void *allocate(size_t n, size_t size)
{
   void *p;
   if (!n || n>SIZE_MAX/size || !(p=calloc(n,size))) ERROR_exit(PROGRAM ": allocation failed or size overflow");
   return p;
}

static char *path_name(const char *stem, const char *suffix, const char *ext)
{
   size_t n=strlen(stem)+strlen(suffix)+strlen(ext)+1;
   char *p=allocate(n,1);
   snprintf(p,n,"%s%s%s",stem,suffix,ext); return p;
}

/* Parse the ordered behavior list, preserving names for the shared validator. */
static char **behavior_names(const char *text, int *q)
{
   char *copy=strdup(text), *start, *end, *comma;
   char **names; int count=1,i=0;
   const char *p;
   if (!copy) ERROR_exit(PROGRAM ": cannot copy behavioral columns");
   for (p=text;*p;p++) if (*p==',') count++;
   names=allocate(count,sizeof(*names)); start=copy;
   do {
      comma=strchr(start,','); if (comma) *comma='\0';
      while (isspace((unsigned char)*start)) start++;
      end=start+strlen(start); while (end>start && isspace((unsigned char)end[-1])) *--end='\0';
      if (!*start) ERROR_exit(PROGRAM ": -behav contains an empty column name");
      names[i++]=strdup(start); if (!names[i-1]) ERROR_exit(PROGRAM ": cannot copy behavior name");
      start=comma ? comma+1 : NULL;
   } while (start);
   free(copy); *q=i; return names;
}

/* AFNI geometry machinery supplies the actual oblique voxel-to-DICOM affine.
   The 1e-4 absolute tolerance admits header roundoff, not a changed grid. */
static void check_grid(THD_3dim_dataset *d, THD_3dim_dataset *ref, const char *name)
{
   mat44 a,b; int i,j;
   if (DSET_IS_1D(d) || DSET_IS_GIFTI(d) || DSET_IS_NIML(d) || DSET_IS_NI_SURF_DSET(d))
      ERROR_exit(PROGRAM ": volume input required: %s",name);
   if (!EQUIV_GRIDS(d,ref)) ERROR_exit(PROGRAM ": grid mismatch: %s",name);
   a=DSET_CMAT(d,1); b=DSET_CMAT(ref,1);
   for (i=0;i<3;i++) for (j=0;j<4;j++)
      if (!isfinite(a.m[i][j]) || !isfinite(b.m[i][j]) || fabs(a.m[i][j]-b.m[i][j])>1e-4)
         ERROR_exit(PROGRAM ": affine mismatch: %s (no automatic resampling)",name);
}

/* Use the standard AFNI loader/extractor. Verify loading succeeded first:
   THD_extract_float_brick can otherwise return a zero-filled image after a
   failed load. The returned image is caller-owned and follows AFNI's normal
   scaling and invalid-value conventions. */
static MRI_IMAGE *load_float_brick(THD_3dim_dataset *d, int brick)
{
   MRI_IMAGE *im;
   if (!DSET_ARRAY(d,brick)) DSET_load(d);
   if (!DSET_ARRAY(d,brick))
      ERROR_exit(PROGRAM ": cannot load dataset %s brick %d",DSET_HEADNAME(d),brick);
   im=THD_extract_float_brick(brick,d);
   if (!im) ERROR_exit(PROGRAM ": cannot extract dataset %s brick %d",DSET_HEADNAME(d),brick);
   return im;
}

/* Match 3dShuffle's automask construction, streaming the selected scaled
   bricks instead of storing all unmasked rows. Nonfinite/all-zero loaded
   voxels cannot be reintroduced by morphology. Counts describe the extracted
   values; source invalid values may already have been repaired by AFNI. */
static byte *automatic_mask(const THD_sampleset *ss, int *nbad)
{
   THD_3dim_dataset *ref=ss->dset[0];
   MRI_IMAGE *avg=mri_new_vol(DSET_NX(ref),DSET_NY(ref),DSET_NZ(ref),MRI_float);
   double *sum=allocate(ss->nvox,sizeof(double));
   byte *bad=allocate(ss->nvox,sizeof(byte)), *mask;
   float *a; int i,j;
   if (!avg) ERROR_exit(PROGRAM ": cannot allocate automask image");
   WARNING_message(PROGRAM ": automask of effect maps may have unreliable coverage; inspect the saved .mask dataset");
   for (i=0;i<ss->nsample;i++) {
      MRI_IMAGE *im=load_float_brick(ss->dset[ss->sample_dset[i]],ss->sample_brick[i]);
      a=MRI_FLOAT_PTR(im);
      for (j=0;j<ss->nvox;j++) {
         if (!isfinite(a[j])) bad[j]=1;
         else sum[j]+=fabs((double)a[j]);
      }
      mri_free(im);
   }
   a=MRI_FLOAT_PTR(avg); *nbad=0;
   for (j=0;j<ss->nvox;j++) {
      if (bad[j]) (*nbad)++;
      a[j]=bad[j] ? 0 : (float)(sum[j]/ss->nsample);
   }
   mask=mri_automask_image(avg);
   if (!mask) ERROR_exit(PROGRAM ": AFNI automask failed");
   for (j=0;j<ss->nvox;j++) if (bad[j] || sum[j]==0) mask[j]=0;
   mri_free(avg); free(sum); free(bad); return mask;
}

static void encode_role(const THD_sampleset *ss, const char *name,
   int **code, char ***labels, int *count)
{
   char err[512];
   if (THD_datatable_column(ss->metadata,(char *)name)>=0) {
      if (!THD_sampleset_encode_column(ss,name,code,labels,count,err,sizeof(err))) ERROR_exit(PROGRAM ": %s",err);
   } else {
      *code=allocate(ss->nsample,sizeof(int)); *labels=allocate(1,sizeof(char *));
      (*labels)[0]=strdup("All"); *count=1;
      if (!(*labels)[0]) ERROR_exit(PROGRAM ": cannot allocate role label");
   }
}

/* Align named Group/Condition rows through the shared table index, keeping
   contrast columns in file order. Parse coefficients as doubles from the raw
   tokens; the table's float cache would lose precision or overflow here.
   Returned names and coefficients are caller-owned; errors stop before output. */
static double *read_contrasts(char *file, char **groups, int ng,
   char **conditions, int nc, char ***names, int *k)
{
   THD_datatable *table=THD_read_datatable_file(file);
   THD_datatable_index *index;
   char *axes[]={"Group","Condition"}, **levels[]={groups,conditions};
   int sizes[]={ng,nc},i,j,row;
   double *coefficient;
   if (!table || table->ncol<3 || THD_datatable_column(table,"Group")!=0 ||
       THD_datatable_column(table,"Condition")!=1)
      ERROR_exit(PROGRAM ": contrast table needs Group Condition followed by named contrast columns");
   for (j=0;j<table->ncol;j++) for (i=0;i<j;i++)
      if (!strcasecmp(table->cname[i],table->cname[j]))
         ERROR_exit(PROGRAM ": duplicate contrast table column '%s'",table->cname[j]);
   *k=table->ncol-2;
   if (*k>32760 || *k>ng*(nc-1)) ERROR_exit(PROGRAM ": too many contrast columns for this design");
   index=THD_datatable_index_columns(table,2,axes,sizes,levels);
   if (!index) ERROR_exit(PROGRAM ": contrast table must contain every Group/Condition cell exactly once");
   if ((size_t)ng*nc>SIZE_MAX/sizeof(double)/(size_t)*k) ERROR_exit(PROGRAM ": contrast matrix size overflow");
   coefficient=allocate((size_t)ng*nc*(*k),sizeof(double));
   *names=allocate(*k,sizeof(char *));
   for (j=0;j<*k;j++) {
      if (!*table->cname[j+2] || !strcasecmp(table->cname[j+2],"Subj") ||
          !strcasecmp(table->cname[j+2],"InputFile"))
         ERROR_exit(PROGRAM ": invalid/reserved contrast name '%s'",table->cname[j+2]);
      (*names)[j]=strdup(table->cname[j+2]);
      if (!(*names)[j]) ERROR_exit(PROGRAM ": cannot copy contrast name");
   }
   for (i=0;i<ng*nc;i++) for (j=0;j<*k;j++) {
      char *text,*end;
      double value;
      row=index->row_of[i]; text=DT_CELL(table,row,j+2); errno=0;
      value=strtod(text,&end);
      if (errno || end==text || *end || !isfinite(value))
         ERROR_exit(PROGRAM ": contrast '%s', table row %d is not a finite double: %s",(*names)[j],row+1,text);
      coefficient[(size_t)i*(*k)+j]=value;
   }
   THD_free_datatable_index(index); THD_free_datatable(table);
   return coefficient;
}

/* Preflight both dataset files before any output is written, even when the
   user's global AFNI settings would normally allow overwrites. */
static THD_3dim_dataset *new_map(THD_3dim_dataset *ref, const char *name, int nbrick,
   int argc, char **argv)
{
   THD_3dim_dataset *out=EDIT_empty_copy(ref); char *compressed;
   if (!out) ERROR_exit(PROGRAM ": cannot allocate output dataset");
   EDIT_dset_items(out,ADN_prefix,name,ADN_nvals,nbrick,ADN_ntt,0,
      ADN_type,HEAD_FUNC_TYPE,ADN_func_type,FUNC_BUCK_TYPE,ADN_none);
   if (THD_is_file(DSET_HEADNAME(out)) || THD_is_file(DSET_BRIKNAME(out)))
      ERROR_exit(PROGRAM ": output already exists: %s",name);
   compressed=path_name(DSET_BRIKNAME(out),".gz","");
   if (THD_is_file(compressed)) ERROR_exit(PROGRAM ": output already exists: %s",compressed);
   free(compressed);
   tross_Copy_History(ref,out); tross_Make_History(PROGRAM,argc,argv,out);
   return out;
}

static void map_brick(THD_3dim_dataset *out, int brick, const char *label)
{
   EDIT_substitute_brick(out,brick,MRI_float,NULL);
   if (!DSET_ARRAY(out,brick)) ERROR_exit(PROGRAM ": cannot allocate map brick");
   memset(DSET_ARRAY(out,brick),0,(size_t)DSET_NVOX(out)*sizeof(float));
   EDIT_BRICK_LABEL(out,brick,(char *)label); EDIT_BRICK_FACTOR(out,brick,0.0f);
   EDIT_BRICK_TO_NOSTAT(out,brick);
}

static FILE *new_text(const char *name)
{
   int fd=open(name,O_WRONLY|O_CREAT|O_EXCL,0666); FILE *fp;
   if (fd<0) ERROR_exit(PROGRAM ": cannot create %s: %s",name,strerror(errno));
   fp=fdopen(fd,"w"); if (!fp) { close(fd); ERROR_exit(PROGRAM ": cannot open stream %s",name); }
   return fp;
}

static void close_text(FILE *fp, const char *name)
{
   int bad=ferror(fp);
   if (fclose(fp)!=0 || bad) ERROR_exit(PROGRAM ": error writing %s",name);
}

/* JSON strings preserve argument/identifier bytes and escape control chars. */
static void json_string(FILE *fp, const char *s)
{
   const unsigned char *p=(const unsigned char *)(s?s:"");
   fputc('"',fp);
   for (;*p;p++) {
      if (*p=='"' || *p=='\\') { fputc('\\',fp); fputc(*p,fp); }
      else if (*p<32) fprintf(fp,"\\u%04x",*p);
      else fputc(*p,fp);
   }
   fputc('"',fp);
}

static void json_doubles(FILE *fp, const double *v, size_t n)
{
   size_t i; fputc('[',fp);
   for (i=0;i<n;i++) {
      if (i) fputc(',',fp);
      if (isfinite(v[i])) fprintf(fp,"%.17g",v[i]); else fputs("null",fp);
   }
   fputc(']',fp);
}

/* Persist fitted transforms with their feature and cell axes, so the maps and
   scores have unambiguous coordinates. This is provenance, not a model-loader
   format: projection is exposed through thd_pls, not an apply-model CLI. */
static void provenance(FILE *fp, const THD_sampleset *ss, const THD_pls_design *d,
   const THD_pls_model *m, const intvec *vox, char **groups, char **conditions,
   char **behav, double tol, const char *maskname, int auto_bad, int argc, char **argv,
   const THD_pls_contrasts *ct, const char *contrast_file, char **contrast_names)
{
   int i,c,task=m->mode==THD_PLS_TASK; mat44 affine=DSET_CMAT(ss->dset[0],1);
   fprintf(fp,"{\n\"schema_version\":1,\"program\":\"3dPLS\",\"implementation\":\"%s\",\n\"afni_version\":",PLS_VERSION);
   json_string(fp,AFNI_VERSION_LABEL);
   fputs(",\n\"input_reader\":\"AFNI standard dataset/float-brick API\","
         "\"invalid_input_policy\":\"AFNI loader conventions\"",fp);
   fprintf(fp,",\n\"method\":\"pls\",\"mode\":\"%s\",\"normalization\":\"%s\",\n",
           task?"task":"behavior",task?"none":m->normalization==THD_PLS_CORRELATION?"correlation":"covariance");
   if (task) fputs("\"task_centering\":\"within_group_equal_condition_mean\",\n",fp);
   fprintf(fp,"\"nrow\":%d,\"nsubject\":%d,\"ncell\":%d,\"n_behavior\":%d,\"n_mask\":%d,\"n_features\":%d,\n",
           d->nrow,d->nsubject,d->ncell,m->q,vox->nar,m->p);
   fprintf(fp,"\"rank\":%d,\"rank_tol\":%.17g,\"rank_cutoff\":%.17g,\"status\":\"%s\",\n",
           m->svd->rank,tol,m->svd->cutoff,m->svd->rank?"ok":task?"zero_centered_means":"zero_cross_covariance");
   fprintf(fp,"\"cell_weighting\":\"equal\",\"input_precision\":\"float32 adapters\",\"fit_precision\":\"float64\",\n"
      "\"backend\":\"AFNI EISPACK svd_\",\"seed\":null,\"fit_threads\":1,\"inference\":null,\n"
      "\"mask_method\":\"%s\",\"automask_nonfinite_excluded\":%d,\"mask_input\":",
      maskname?"explicit":"mean_absolute_automask",auto_bad);
   if (maskname) json_string(fp,maskname); else fputs("null",fp);
   fprintf(fp,",\n\"grid_shape\":[%d,%d,%d],\"ijk_to_dicom\":[",DSET_NX(ss->dset[0]),DSET_NY(ss->dset[0]),DSET_NZ(ss->dset[0]));
   for (i=0;i<16;i++) fprintf(fp,"%s%.9g",i?",":"",affine.m[i/4][i%4]);
   fputs("],\n\"argv\":[",fp);
   for (i=0;i<argc;i++) { if(i)fputc(',',fp); json_string(fp,argv[i]); }
   fputs("],\n\"behavior_columns\":[",fp);
   for (i=0;i<m->q;i++) { if(i)fputc(',',fp); json_string(fp,behav[i]); }
   fputs("],\n\"feature_voxel_indices\":[",fp);
   for (i=0;i<m->p;i++) fprintf(fp,"%s%d",i?",":"",vox->ar[m->feature[i]]);
   fputs("],\n\"singular_values\":",fp); json_doubles(fp,m->svd->s,m->svd->r);
   fputs(",\n\"squared_norm_fraction\":",fp); json_doubles(fp,m->fraction,m->svd->r);
   fputs(",\n\"cells\":[",fp);
   for (c=0;c<d->ncell;c++) {
      fprintf(fp,"%s{\"cell\":%d,\"group\":",c?",\n":"",c+1); json_string(fp,groups[c/d->ncondition]);
      fputs(",\"condition\":",fp); json_string(fp,conditions[c%d->ncondition]);
      fprintf(fp,",\"nsubject\":%d,\"x_mean\":",d->count[c]); json_doubles(fp,m->xmean+(size_t)c*m->p,m->p);
      fputs(",\"x_scale\":",fp); json_doubles(fp,m->xscale+(size_t)c*m->p,m->p);
      fputs(",\"y_mean\":",fp); json_doubles(fp,task?NULL:m->ymean+(size_t)c*m->q,m->q);
      fputs(",\"y_scale\":",fp); json_doubles(fp,task?NULL:m->yscale+(size_t)c*m->q,m->q);
      if (task) {
         fputs(",\"cell_mean\":",fp); json_doubles(fp,m->cell_mean+(size_t)c*m->p,m->p);
         fputs(",\"centered_mean\":",fp); json_doubles(fp,m->cross+(size_t)c*m->p,m->p);
      }
      fputc('}',fp);
   }
   fputs("],\n\"inputs\":[",fp);
   for (i=0;i<ss->nsample;i++) {
      int dd=ss->sample_dset[i];
      fprintf(fp,"%s{\"row\":%d,\"cell\":%d,\"subject\":",i?",\n":"",i+1,d->row_cell[i]+1);
      json_string(fp,ss->subject_label[ss->subject[i]]);
      fputs(",\"input\":",fp); json_string(fp,ss->metadata->fname[ss->table_row[i]]);
      fputs(",\"dataset\":",fp); json_string(fp,DSET_HEADNAME(ss->dset[dd]));
      fprintf(fp,",\"brick_index\":%d,\"brick_label\":",ss->sample_brick[i]);
      json_string(fp,DSET_BRICK_LABEL(ss->dset[dd],ss->sample_brick[i])); fputc('}',fp);
   }
   fputc(']',fp);
   if (ct) {
      fputs(",\n\"contrasts\":{\"input\":",fp); json_string(fp,contrast_file);
      fputs(",\"normalization\":\"unit_L2_columns\",\"pattern\":\"R_transpose_C\","
            "\"scores\":\"group_centered_X_times_raw_pattern\",\"names\":[",fp);
      for (i=0;i<ct->k;i++) { if(i)fputc(',',fp); json_string(fp,contrast_names[i]); }
      fputs("],\"pattern_norm\":",fp); json_doubles(fp,ct->norm,ct->k);
      fputs(",\"coefficients_cell_by_contrast\":[",fp);
      for (c=0;c<ct->ncell;c++) {
         if(c)fputc(',',fp);
         json_doubles(fp,ct->coefficient+(size_t)c*ct->k,ct->k);
      }
      fputs("]}",fp);
   }
   fputs("\n}\n",fp);
}

int main(int argc, char **argv)
{
   char *method=NULL,*mode=NULL,*behavior=NULL,*prefix=NULL,*maskname=NULL;
   char *norm=NULL,*tolerance=NULL,*stem,*ext="",**behav=NULL,**groups,**conditions;
   char *contrast_file=NULL,**contrast_names=NULL;
   char *names[8], *mapnames[4], err[512], label[64];
   const char *suffix[]={".lv.1D",".ysal.1D",".scores.1D",".rows.tsv",".json",
                        ".contrasts.1D",".contrast_scores.1D",".contrast_coefficients.1D"};
   THD_datatable *table=NULL; THD_sampleset *ss; THD_sampleset_columns cols={"Subj",NULL,NULL,NULL,NULL};
   THD_pls_design *design; THD_pls_model *model;
   THD_pls_contrasts *ct=NULL;
   THD_3dim_dataset *maskset=NULL,*maps[4];
   int auto_mask=0,auto_bad=0,nopt=1,nused,q=0,ng,nc,*group,*condition;
   int i,j,k,c,nvox,normalization=THD_PLS_CORRELATION,rank,task,ncontrast=0,ntext,nmaps;
   double tol=THD_PLS_RANK_TOL,*xs=NULL,*ys=NULL,*coefficients=NULL,*cscores=NULL;
   float *x,*y=NULL; byte *mask; intvec vox; size_t len;
   FILE *fp[8];
   mainENTRY("3dPLS main"); machdep();
   if (argc==1) { help(); return 0; }
   for (i=1;i<argc;i++) if (!strcmp(argv[i],"-help") || !strcmp(argv[i],"-h")) { help(); return 0; }
   if (argc==2 && !strcmp(argv[1],"-ver")) { printf("3dPLS %s %s\n",PLS_VERSION,AFNI_VERSION_LABEL); return 0; }
   while (nopt<argc) {
      char *opt=argv[nopt++], **dest=NULL;
      if (!strcmp(opt,"-automask")) { if(auto_mask)ERROR_exit(PROGRAM ": duplicate -automask"); auto_mask=1; continue; }
      if (nopt>=argc) ERROR_exit(PROGRAM ": missing argument after %s",opt);
      if (!strcmp(opt,"-dataTable") || !strcmp(opt,"-dataTableFile")) {
         if (table) ERROR_exit(PROGRAM ": give exactly one data table");
         if (!strcmp(opt,"-dataTableFile")) table=THD_read_datatable_file(argv[nopt++]);
         else { table=THD_read_datatable_args(argc,argv,nopt,options,&nused); nopt+=nused; }
         if (!table) ERROR_exit(PROGRAM ": cannot read data table");
         continue;
      }
      if (!strcmp(opt,"-method")) dest=&method;
      else if (!strcmp(opt,"-mode")) dest=&mode;
      else if (!strcmp(opt,"-behav")) dest=&behavior;
      else if (!strcmp(opt,"-normalization")) dest=&norm;
      else if (!strcmp(opt,"-rank_tol")) dest=&tolerance;
      else if (!strcmp(opt,"-mask")) dest=&maskname;
      else if (!strcmp(opt,"-prefix")) dest=&prefix;
      else if (!strcmp(opt,"-contrasts")) dest=&contrast_file;
      else ERROR_exit(PROGRAM ": unknown/unsupported option %s",opt);
      if (*dest) ERROR_exit(PROGRAM ": duplicate option %s",opt);
      *dest=argv[nopt++];
   }
   if (!method || strcmp(method,"pls") || !mode || (strcmp(mode,"behavior") && strcmp(mode,"task")))
      ERROR_exit(PROGRAM ": require explicit -method pls -mode behavior|task");
   task=!strcmp(mode,"task");
   if (!table || !prefix || !*prefix) ERROR_exit(PROGRAM ": a data table and -prefix are required");
   if (task && (behavior || norm)) ERROR_exit(PROGRAM ": -behav and -normalization are only valid in behavior mode");
   if (!task && (!behavior || contrast_file)) ERROR_exit(PROGRAM ": behavior mode requires -behav and does not accept -contrasts");
   if ((maskname!=NULL)+auto_mask!=1) ERROR_exit(PROGRAM ": require exactly one of -mask or -automask");
   if (norm) {
      if (!strcmp(norm,"covariance")) normalization=THD_PLS_COVARIANCE;
      else if (strcmp(norm,"correlation")) ERROR_exit(PROGRAM ": -normalization must be correlation or covariance");
   }
   if (tolerance) {
      char *end; errno=0; tol=strtod(tolerance,&end);
      if (errno || end==tolerance || *end || !isfinite(tol) || tol<=0 || tol>=1)
         ERROR_exit(PROGRAM ": -rank_tol must be finite and in (0,1)");
   }
   if (table->icol_subj<0 || table->icol_input<0) ERROR_exit(PROGRAM ": Subj and InputFile columns are required");
   if (!THD_filename_ok(prefix) || strlen(prefix)>THD_MAX_PREFIX-64) ERROR_exit(PROGRAM ": invalid/overlong output prefix");
   if (!task) behav=behavior_names(behavior,&q);
   ss=THD_sampleset_from_table(table,&cols,err,sizeof(err)); THD_free_datatable(table);
   if (!ss) ERROR_exit(PROGRAM ": %s",err);
   encode_role(ss,"Group",&group,&groups,&ng); encode_role(ss,"Condition",&condition,&conditions,&nc);
   design=THD_pls_design_create(ss->nsample,ss->nsubject,ng,nc,ss->subject,group,condition,err,sizeof(err));
   if (!design) ERROR_exit(PROGRAM ": %s",err);
   if (task && nc<2) ERROR_exit(PROGRAM ": task PLS requires at least two conditions");
   if (!task) {
      y=THD_sampleset_numeric_columns(ss,(const char *const *)behav,q,err,sizeof(err));
      if (!y) ERROR_exit(PROGRAM ": %s",err);
   }
   if (contrast_file) coefficients=read_contrasts(contrast_file,groups,ng,conditions,nc,&contrast_names,&ncontrast);
   for (i=0;i<ss->ndset;i++) check_grid(ss->dset[i],ss->dset[0],ss->dset_name[i]);
   nvox=ss->nvox;
   if (maskname) {
      MRI_IMAGE *im; float *v;
      maskset=THD_open_dataset(maskname);
      if (!maskset || DSET_NVALS(maskset)!=1) ERROR_exit(PROGRAM ": -mask must select one volume");
      check_grid(maskset,ss->dset[0],maskname);
      im=load_float_brick(maskset,0);
      v=MRI_FLOAT_PTR(im);
      for (i=0;i<nvox;i++) if (!isfinite(v[i])) ERROR_exit(PROGRAM ": mask voxel %d is not finite",i);
      mask=allocate(nvox,sizeof(byte));
      for (i=0;i<nvox;i++) mask[i]=(v[i]!=0);
      mri_free(im);
   } else mask=automatic_mask(ss,&auto_bad);
   vox.nar=THD_countmask(nvox,mask);
   if (!vox.nar) ERROR_exit(PROGRAM ": empty analysis mask; supply a nonempty -mask");
   vox.ar=allocate(vox.nar,sizeof(int));
   for (i=j=0;i<nvox;i++) if (mask[i]) vox.ar[j++]=i;
   if ((size_t)ss->nsample>SIZE_MAX/sizeof(float)/(size_t)vox.nar) ERROR_exit(PROGRAM ": X matrix size overflow");
   x=allocate((size_t)ss->nsample*vox.nar,sizeof(float));
   for (i=0;i<ss->nsample;i++) {
      MRI_IMAGE *im=load_float_brick(ss->dset[ss->sample_dset[i]],ss->sample_brick[i]);
      float *v=MRI_FLOAT_PTR(im);
      for (j=0;j<vox.nar;j++) {
         if (!isfinite(v[vox.ar[j]]))
            ERROR_exit(PROGRAM ": sample row %d, voxel index %d is not finite",i+1,vox.ar[j]);
         x[(size_t)i*vox.nar+j]=v[vox.ar[j]];
      }
      mri_free(im);
   }
   model=task ? THD_pls_task_fit(design,x,vox.nar,tol,err,sizeof(err))
              : THD_pls_behavior_fit(design,x,vox.nar,y,q,normalization,tol,err,sizeof(err));
   if (!model) ERROR_exit(PROGRAM ": %s",err);
   rank=model->svd->rank;
   if (rank>32760) ERROR_exit(PROGRAM ": too many retained LVs for AFNI output");
   if (rank) {
      xs=allocate((size_t)ss->nsample*rank,sizeof(double));
      if (!task) ys=allocate((size_t)ss->nsample*rank,sizeof(double));
      if (!THD_pls_project(model,x,y,ss->nsample,design->row_cell,xs,ys,err,sizeof(err))) ERROR_exit(PROGRAM ": %s",err);
   }
   if (contrast_file) {
      ct=THD_pls_contrast_fit(model,coefficients,ncontrast,err,sizeof(err));
      if (!ct) ERROR_exit(PROGRAM ": %s",err);
      cscores=allocate((size_t)ss->nsample*ncontrast,sizeof(double));
      if (!THD_pls_contrast_project(model,ct,x,ss->nsample,design->row_cell,cscores,err,sizeof(err)))
         ERROR_exit(PROGRAM ": %s",err);
   }
   free(x); free(y);
   stem=strdup(prefix); if (!stem) ERROR_exit(PROGRAM ": cannot copy output prefix");
   len=strlen(stem);
   if (len>7 && !strcmp(stem+len-7,".nii.gz")) { stem[len-7]='\0'; ext=".nii.gz"; }
   else if (len>4 && !strcmp(stem+len-4,".nii")) { stem[len-4]='\0'; ext=".nii"; }
   ntext=ct?8:5; nmaps=ct?4:3;
   for (i=0;i<ntext;i++) { names[i]=path_name(stem,suffix[i],""); if(THD_is_file(names[i]))ERROR_exit(PROGRAM ": output already exists: %s",names[i]); }
   mapnames[0]=path_name(stem,".mask",ext); mapnames[1]=path_name(stem,".valid",ext); mapnames[2]=path_name(stem,".salience",ext);
   if (ct) mapnames[3]=path_name(stem,".contrast",ext);
   for (i=0;i<nmaps;i++) maps[i]=(i==2 && !rank)?NULL:new_map(ss->dset[0],mapnames[i],i==2?rank:i==3?ncontrast:1,argc,argv);
   map_brick(maps[0],0,"analysis_mask"); map_brick(maps[1],0,"valid_features");
   for (i=0;i<nvox;i++) ((float *)DSET_ARRAY(maps[0],0))[i]=mask[i]!=0;
   for (j=0;j<model->p;j++) ((float *)DSET_ARRAY(maps[1],0))[vox.ar[model->feature[j]]]=1;
   for (k=0;k<rank;k++) {
      float *v; snprintf(label,sizeof(label),"LV%d_salience",k+1); map_brick(maps[2],k,label); v=DSET_ARRAY(maps[2],k);
      for (j=0;j<model->p;j++) v[vox.ar[model->feature[j]]]=(float)model->svd->v[(size_t)j*model->svd->r+k];
   }
   if (ct) for (k=0;k<ncontrast;k++) {
      float *v;
      snprintf(label,sizeof(label),"C%d_pattern",k+1); map_brick(maps[3],k,label); v=DSET_ARRAY(maps[3],k);
      for (j=0;j<model->p;j++) {
         double value=ct->pattern[(size_t)j*ncontrast+k];
         if (fabs(value)>FLT_MAX) ERROR_exit(PROGRAM ": contrast %d pattern exceeds float output range",k+1);
         v[vox.ar[model->feature[j]]]=(float)value;
      }
   }
   for (i=0;i<ntext;i++) fp[i]=new_text(names[i]);
   fputs("# Columns: lv singular_value squared_norm_fraction retained\n",fp[0]);
   for (k=0;k<model->svd->r;k++) fprintf(fp[0],"%d %.17g %.17g %d\n",k+1,model->svd->s[k],model->fraction[k],k<rank);
   fputs("# Columns: cell y_column lv salience\n",fp[1]);
   for (c=0;c<design->ncell;c++) for (j=0;j<(task?1:q);j++) for (k=0;k<rank;k++)
      fprintf(fp[1],"%d %d %d %.17g\n",c+1,task?0:j+1,k+1,model->svd->u[((size_t)c*(task?1:q)+j)*model->svd->r+k]);
   fputs("# Columns: row",fp[2]);
   for (k=0;k<rank;k++) fprintf(fp[2]," X_LV%d",k+1);
   if (!task) for (k=0;k<rank;k++) fprintf(fp[2]," Y_LV%d",k+1);
   fputc('\n',fp[2]);
   fputs("row\tSubj\tGroup\tCondition\tcell\tInputFile\tDataset\tbrick_index\tbrick_label\n",fp[3]);
   for (i=0;i<ss->nsample;i++) {
      int dd=ss->sample_dset[i],bb=ss->sample_brick[i];
      const char *fields[]={ss->subject_label[ss->subject[i]],groups[group[i]],conditions[condition[i]]};
      fprintf(fp[2],"%d",i+1);
      for (k=0;k<rank;k++) fprintf(fp[2]," %.17g",xs[(size_t)i*rank+k]);
      if (!task) for (k=0;k<rank;k++) fprintf(fp[2]," %.17g",ys[(size_t)i*rank+k]);
      fputc('\n',fp[2]); fprintf(fp[3],"%d",i+1);
      for (j=0;j<3;j++) { fputc('\t',fp[3]); THD_1D_print_token(fp[3],fields[j]); }
      fprintf(fp[3],"\t%d\t",design->row_cell[i]+1); THD_1D_print_token(fp[3],ss->metadata->fname[ss->table_row[i]]);
      fputc('\t',fp[3]); THD_1D_print_token(fp[3],DSET_HEADNAME(ss->dset[dd])); fprintf(fp[3],"\t%d\t",bb);
      THD_1D_print_token(fp[3],DSET_BRICK_LABEL(ss->dset[dd],bb)); fputc('\n',fp[3]);
   }
   if (ct) {
      fputs("# Columns: contrast pattern_norm\n",fp[5]);
      for (k=0;k<ncontrast;k++) fprintf(fp[5],"%d %.17g\n",k+1,ct->norm[k]);
      fputs("# Columns: row",fp[6]);
      for (k=0;k<ncontrast;k++) fprintf(fp[6]," C%d",k+1);
      fputc('\n',fp[6]);
      for (i=0;i<ss->nsample;i++) {
         fprintf(fp[6],"%d",i+1);
         for (k=0;k<ncontrast;k++) fprintf(fp[6]," %.17g",cscores[(size_t)i*ncontrast+k]);
         fputc('\n',fp[6]);
      }
      fputs("# Columns: cell contrast coefficient\n",fp[7]);
      for (c=0;c<design->ncell;c++) for (k=0;k<ncontrast;k++)
         fprintf(fp[7],"%d %d %.17g\n",c+1,k+1,ct->coefficient[(size_t)c*ncontrast+k]);
   }
   provenance(fp[4],ss,design,model,&vox,groups,conditions,behav,tol,maskname,auto_bad,argc,argv,ct,contrast_file,contrast_names);
   for (i=0;i<ntext;i++) close_text(fp[i],names[i]);
   for (i=0;i<nmaps;i++) if (maps[i]) {
      THD_load_statistics(maps[i]);
      if (DSET_write(maps[i])!=True) ERROR_exit(PROGRAM ": failed writing %s",mapnames[i]);
      DSET_delete(maps[i]);
   }
   INFO_message(PROGRAM ": %d subjects, %d cells, %d/%d retained features, %d retained LVs",
                ss->nsubject,design->ncell,model->p,vox.nar,rank);
   if (!rank) WARNING_message(PROGRAM ": zero %s; no salience dataset written",task?"centered cell means":"cross-covariance");
   THD_pls_free(model); THD_pls_design_free(design); THD_sampleset_free(ss);
   THD_sampleset_free_levels(groups,ng); THD_sampleset_free_levels(conditions,nc);
   if (maskset) DSET_delete(maskset);
   for (i=0;i<q;i++) free(behav[i]);
   free(behav); free(group); free(condition);
   for (i=0;i<ntext;i++) free(names[i]);
   for (i=0;i<nmaps;i++) free(mapnames[i]);
   for (i=0;i<ncontrast;i++) free(contrast_names[i]);
   free(contrast_names); free(coefficients); free(cscores); THD_pls_contrasts_free(ct);
   free(stem); free(vox.ar); free(mask); free(xs); free(ys); return 0;
}
