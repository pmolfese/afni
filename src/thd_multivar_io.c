/* Shared, checked volume I/O and explicit permutation replay for multivariate commands. */
#include "thd_multivar_io.h"
#include "thd_permute.h"
#include "thd_datatable.h"
#include "nifti2_io.h"
#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <unistd.h>

/* Allocate zeroed frontend storage, rejecting empty or overflowing requests. */
void *THD_mva_allocate(size_t n, size_t size)
{
   void *p;
   if (!n || n > SIZE_MAX / size || !(p = calloc(n, size)))
      ERROR_exit("multivariate I/O"
                 ": allocation failed or size overflow");
   return p;
}

/* Return an owned output path assembled from its stem, suffix and extension. */
char *THD_mva_path_name(const char *stem, const char *suffix, const char *ext)
{
   size_t n = strlen(stem) + strlen(suffix) + strlen(ext) + 1;
   char *p = THD_mva_allocate(n, 1);
   snprintf(p, n, "%s%s%s", stem, suffix, ext);
   return p;
}

/* Split only recognized NIfTI extensions; the returned stem is caller-owned. */
void THD_mva_output_prefix(const char *prefix, char **stem, const char **extension)
{
   size_t length;
   *stem = strdup(prefix);
   if (!*stem)
      ERROR_exit("multivariate I/O"
                 ": cannot copy output prefix");
   *extension = "";
   length = strlen(*stem);
   if (length > 7 && !strcmp(*stem + length - 7, ".nii.gz")) {
      (*stem)[length - 7] = '\0';
      *extension = ".nii.gz";
   } else if (length > 4 && !strcmp(*stem + length - 4, ".nii")) {
      (*stem)[length - 4] = '\0';
      *extension = ".nii";
   }
}

/* Parse an ordered comma list without changing item spelling; caller owns it. */
char **THD_mva_comma_items(const char *text, int *q, const char *option)
{
   char *copy = strdup(text), *start, *end, *comma;
   char **names;
   int count = 1, i = 0;
   const char *p;
   if (!copy)
      ERROR_exit("multivariate I/O"
                 ": cannot copy comma list");
   for (p = text; *p; p++)
      if (*p == ',')
         count++;
   names = THD_mva_allocate(count, sizeof(*names));
   start = copy;
   do {
      comma = strchr(start, ',');
      if (comma)
         *comma = '\0';
      while (isspace((unsigned char)*start))
         start++;
      end = start + strlen(start);
      while (end > start && isspace((unsigned char)end[-1]))
         *--end = '\0';
      if (!*start)
         ERROR_exit("multivariate I/O"
                    ": %s contains an empty item",
                    option);
      names[i++] = strdup(start);
      if (!names[i - 1])
         ERROR_exit("multivariate I/O"
                    ": cannot copy list item");
      start = comma ? comma + 1 : NULL;
   } while (start);
   free(copy);
   *q = i;
   return names;
}

/* AFNI geometry machinery supplies the actual oblique voxel-to-DICOM affine.
   The 1e-4 absolute tolerance admits header roundoff, not a changed grid. */
void THD_mva_check_grid(THD_3dim_dataset *d, THD_3dim_dataset *ref, const char *name)
{
   mat44 a, b;
   int i, j;
   if (DSET_IS_1D(d) || DSET_IS_GIFTI(d) || DSET_IS_NIML(d) || DSET_IS_NI_SURF_DSET(d))
      ERROR_exit("multivariate I/O"
                 ": volume input required: %s",
                 name);
   if (!EQUIV_GRIDS(d, ref))
      ERROR_exit("multivariate I/O"
                 ": grid mismatch: %s",
                 name);
   a = DSET_CMAT(d, 1);
   b = DSET_CMAT(ref, 1);
   for (i = 0; i < 3; i++)
      for (j = 0; j < 4; j++)
         if (!isfinite(a.m[i][j]) || !isfinite(b.m[i][j]) || fabs(a.m[i][j] - b.m[i][j]) > 1e-4)
            ERROR_exit("multivariate I/O"
                       ": affine mismatch: %s (no automatic resampling)",
                       name);
}

/* Use the standard AFNI loader/extractor. Verify loading succeeded first:
   THD_extract_float_brick can otherwise return a zero-filled image after a
   failed load. The returned image is caller-owned and follows AFNI's normal
   scaling and invalid-value conventions. */
MRI_IMAGE *THD_mva_load_float_brick(THD_3dim_dataset *d, int brick)
{
   MRI_IMAGE *im;
   if (!DSET_ARRAY(d, brick))
      DSET_load(d);
   if (!DSET_ARRAY(d, brick))
      ERROR_exit("multivariate I/O"
                 ": cannot load dataset %s brick %d",
                 DSET_HEADNAME(d), brick);
   im = THD_extract_float_brick(brick, d);
   if (!im)
      ERROR_exit("multivariate I/O"
                 ": cannot extract dataset %s brick %d",
                 DSET_HEADNAME(d), brick);
   return im;
}

/* Encode an optional Group/Condition column, defaulting an absent role to All. */
void THD_mva_encode_role(const THD_sampleset *ss, const char *name, int **code, char ***labels,
                         int *count)
{
   char err[512];
   if (THD_datatable_column(ss->metadata, (char *)name) >= 0) {
      if (!THD_sampleset_encode_column(ss, name, code, labels, count, err, sizeof(err)))
         ERROR_exit("multivariate I/O"
                    ": %s",
                    err);
   } else {
      *code = THD_mva_allocate(ss->nsample, sizeof(int));
      *labels = THD_mva_allocate(1, sizeof(char *));
      (*labels)[0] = strdup("All");
      *count = 1;
      if (!(*labels)[0])
         ERROR_exit("multivariate I/O"
                    ": cannot THD_mva_allocate role label");
   }
}

/* Preflight both dataset files before any output is written, even when the
   user's global AFNI settings would normally allow overwrites. */
THD_3dim_dataset *THD_mva_new_map(const char *program, THD_3dim_dataset *ref, const char *name,
                                  int nbrick, int argc, char **argv)
{
   THD_3dim_dataset *out = EDIT_empty_copy(ref);
   char *compressed;
   if (!out)
      ERROR_exit("multivariate I/O"
                 ": cannot THD_mva_allocate output dataset");
   EDIT_dset_items(out, ADN_prefix, name, ADN_nvals, nbrick, ADN_ntt, 0, ADN_type, HEAD_FUNC_TYPE,
                   ADN_func_type, FUNC_BUCK_TYPE, ADN_none);
   if (THD_is_file(DSET_HEADNAME(out)) || THD_is_file(DSET_BRIKNAME(out)))
      ERROR_exit("multivariate I/O"
                 ": output already exists: %s",
                 name);
   compressed = THD_mva_path_name(DSET_BRIKNAME(out), ".gz", "");
   if (THD_is_file(compressed))
      ERROR_exit("multivariate I/O"
                 ": output already exists: %s",
                 compressed);
   free(compressed);
   tross_Copy_History(ref, out);
   tross_Make_History(program, argc, argv, out);
   return out;
}

/* Create a zero-filled float sub-brick with a label and no statistical intent. */
void THD_mva_map_brick(THD_3dim_dataset *out, int brick, const char *label)
{
   EDIT_substitute_brick(out, brick, MRI_float, NULL);
   if (!DSET_ARRAY(out, brick))
      ERROR_exit("multivariate I/O"
                 ": cannot THD_mva_allocate map brick");
   memset(DSET_ARRAY(out, brick), 0, (size_t)DSET_NVOX(out) * sizeof(float));
   EDIT_BRICK_LABEL(out, brick, (char *)label);
   EDIT_BRICK_FACTOR(out, brick, 0.0f);
   EDIT_BRICK_TO_NOSTAT(out, brick);
}

/* Check the written byte count because some underlying writers report success
   after short writes. Compressed outputs require a bounded-memory stream read. */
static void THD_mva_verify_map_bytes(THD_3dim_dataset *map, const char *name)
{
   char *path = COMPRESS_filename(DSET_BRIKNAME(map));
   long long expected = DSET_TOTALBYTES(map), actual;
   int compressed, compression;
   size_t length;
   if (!path)
      ERROR_exit("multivariate I/O"
                 ": failed writing %s: missing output",
                 name);
   compression = COMPRESS_filecode(path);
   length = strlen(path);
   compressed = length > 3 && !strcmp(path + length - 3, ".gz");
   if ((length > 4 && !strcmp(path + length - 4, ".nii")) ||
       (length > 7 && !strcmp(path + length - 7, ".nii.gz"))) {
      /* Let NIfTI interpret header versions and extension offsets; never
         reconstruct the on-disk header layout in the command frontend. */
      nifti_image *header = nifti_image_read(path, 0);
      if (!header || header->iname_offset < 0 || header->iname_offset > LLONG_MAX - expected)
         ERROR_exit("multivariate I/O"
                    ": failed writing %s: unreadable output header",
                    name);
      expected += header->iname_offset;
      nifti_image_free(header);
   }
   if (compressed) {
      char buffer[65536];
      size_t bytes;
      int failed = 0;
      znzFile stream = znzopen(path, "rb", 1);
      if (znz_isnull(stream))
         ERROR_exit("multivariate I/O"
                    ": failed writing %s: missing compressed output",
                    name);
      actual = 0;
      while ((bytes = znzread(buffer, 1, sizeof(buffer), stream)) > 0) {
         if (actual > LLONG_MAX - (long long)bytes) {
            failed = 1;
            break;
         }
         actual += (long long)bytes;
      }
#ifdef HAVE_ZLIB
      if (stream->withz) {
         int status;
         gzerror(stream->zfptr, &status);
         if (status != Z_OK && status != Z_STREAM_END)
            failed = 1;
      }
#endif
      if (znzclose(stream))
         failed = 1;
      if (failed)
         ERROR_exit("multivariate I/O"
                    ": failed writing %s: invalid compressed output",
                    name);
   } else if (compression >= 0) {
      /* Other AFNI BRIK compressors use the existing AFNI stream adapter. */
      char buffer[65536];
      size_t bytes;
      int failed = 0;
      FILE *stream = COMPRESS_fopen_read(path);
      if (!stream)
         ERROR_exit("multivariate I/O"
                    ": failed writing %s: unreadable output",
                    name);
      actual = 0;
      while ((bytes = fread(buffer, 1, sizeof(buffer), stream)) > 0) {
         if (actual > LLONG_MAX - (long long)bytes) {
            failed = 1;
            break;
         }
         actual += (long long)bytes;
      }
      if (ferror(stream))
         failed = 1;
      if (COMPRESS_fclose(stream))
         failed = 1;
      if (failed)
         ERROR_exit("multivariate I/O"
                    ": failed writing %s: invalid compressed output",
                    name);
   } else
      actual = THD_filesize(path);
   free(path);
   if (actual != expected)
      ERROR_exit("multivariate I/O"
                 ": failed writing %s: expected %lld bytes, found %lld",
                 name, expected, actual);
}

/* Finalize, write and verify a dataset before releasing its in-memory data. */
void THD_mva_write_map(THD_3dim_dataset *map, const char *name)
{
   THD_load_statistics(map);
   if (DSET_write(map) != True)
      ERROR_exit("multivariate I/O"
                 ": failed writing %s",
                 name);
   THD_mva_verify_map_bytes(map, name);
   DSET_delete(map);
}

/* Exclusively create an output stream so existing files are never overwritten. */
FILE *THD_mva_new_text(const char *name)
{
   int fd = open(name, O_WRONLY | O_CREAT | O_EXCL, 0666);
   FILE *fp;
   if (fd < 0)
      ERROR_exit("multivariate I/O"
                 ": cannot create %s: %s",
                 name, strerror(errno));
   fp = fdopen(fd, "w");
   if (!fp) {
      close(fd);
      ERROR_exit("multivariate I/O"
                 ": cannot open stream %s",
                 name);
   }
   return fp;
}

/* Close a text output and report buffered or final write failures. */
void THD_mva_close_text(FILE *fp, const char *name)
{
   int bad = ferror(fp);
   if (fclose(fp) != 0 || bad)
      ERROR_exit("multivariate I/O"
                 ": error writing %s",
                 name);
}

/* JSON strings preserve argument/identifier bytes and escape control chars. */
void THD_mva_json_string(FILE *fp, const char *s)
{
   const unsigned char *p = (const unsigned char *)(s ? s : "");
   fputc('"', fp);
   for (; *p; p++) {
      if (*p == '"' || *p == '\\') {
         fputc('\\', fp);
         fputc(*p, fp);
      } else if (*p < 32)
         fprintf(fp, "\\u%04x", *p);
      else
         fputc(*p, fp);
   }
   fputc('"', fp);
}

/* Write a numeric JSON array, representing undefined/nonfinite values as null. */
void THD_mva_json_doubles(FILE *fp, const double *v, size_t n)
{
   size_t i;
   fputc('[', fp);
   for (i = 0; i < n; i++) {
      if (i)
         fputc(',', fp);
      if (isfinite(v[i]))
         fprintf(fp, "%.17g", v[i]);
      else
         fputs("null", fp);
   }
   fputc(']', fp);
}

/* M4a stores only mappings, not inferential statistics. The generator version
   identifies the current thd_permute enumeration/RNG convention; change it if
   that convention changes. Replay deliberately compares identities and indices
   directly, with no hashes of input files or design metadata. */
/* Parse bounded nonnegative decimal controls without accepting overflow,
   fractional values, signs or platform-dependent long widths. */
int THD_mva_decimal_integer(const char *text, int minimum, const char *name)
{
   const unsigned char *p = (const unsigned char *)text;
   unsigned long value = 0;
   if (!p || !*p)
      ERROR_exit("multivariate I/O"
                 ": empty %s",
                 name);
   for (; *p; p++) {
      if (*p < '0' || *p > '9' || value > ((unsigned long)INT_MAX - (*p - '0')) / 10)
         ERROR_exit("multivariate I/O"
                    ": %s must be a decimal integer in %d..%d",
                    name, minimum, INT_MAX);
      value = value * 10 + (*p - '0');
   }
   if (value < (unsigned long)minimum)
      ERROR_exit("multivariate I/O"
                 ": %s must be >=%d",
                 name, minimum);
   return (int)value;
}

/* Read only the bounded generation header. All remaining bytes, including the
   header's canonical spelling, are verified against regenerated output below. */
void THD_mva_permutation_header(FILE *fp, THD_mva_permutations *p, int partial)
{
   char line[256], magic[32], version[32], mode[32], engine[32], kind[32], draws[32], seed[32],
       extra;
   if (!fgets(line, sizeof(line), fp) || !strchr(line, '\n') ||
       sscanf(line, "%31s %31s %31s %31s %31s %31s %31s %c", magic, version, mode, engine, kind,
              draws, seed, &extra) != 7 ||
       strcmp(magic, partial ? "3dPLS_CCA_RESIDUAL" : "3dPLS_PERMUTATIONS") ||
       strcmp(version, "1") || strcmp(engine, THD_MVA_PERM_ENGINE) ||
       (partial ? strcmp(mode, "residual") : (strcmp(mode, "behavior") && strcmp(mode, "task"))) ||
       (strcmp(kind, "auto") && strcmp(kind, "exact")))
      ERROR_exit("multivariate I/O"
                 ": invalid/unsupported permutation replay header");
   if ((!strcmp(mode, "task")) != (p->mode == THD_PLS_TASK))
      ERROR_exit("multivariate I/O"
                 ": permutation replay mode differs from current analysis");
   p->exact_requested = !strcmp(kind, "exact");
   p->draws = THD_mva_decimal_integer(draws, p->exact_requested ? 0 : 1, "recorded draws");
   p->seed = THD_mva_decimal_integer(seed, 0, "recorded seed");
   if (p->draws == INT_MAX || (p->exact_requested && (p->draws || p->seed)))
      ERROR_exit("multivariate I/O"
                 ": invalid permutation replay counts/seed");
   rewind(fp);
}

/* Construct the set once, serially, because thd_permute uses process-global
   drand48 state. Keep row maps immutable for future parallel statistic work.
   Check peak mapping storage before entering the materializing shared API. */
void THD_mva_permutation_build(THD_mva_permutations *p, const THD_pls_design *d, int residual)
{
   int nu = p->mode == THD_PLS_BEHAVIOR ? d->nsubject : d->nrow;
   int *blocks = p->mode == THD_PLS_BEHAVIOR ? d->subject_group : d->row_subject;
   int count;
   int nrow = residual ? residual : d->nrow;
   size_t bytes_per;
   char err[512];
   PERM_scheme *scheme;
   PERM_set *set;
   if (residual) {
      nu = residual;
      blocks = THD_mva_allocate(nu, sizeof(int));
   }
   scheme = THD_perm_scheme_new(nu);
   if (!scheme || !THD_perm_scheme_set_blocks(scheme, blocks))
      ERROR_exit("multivariate I/O"
                 ": cannot construct permutation scheme");
   if (residual)
      free(blocks);
   scheme->exchange = PERM_EE;
   scheme->blockmode = PERM_WITHIN_BLOCK;
   scheme->exact = p->exact_requested;
   scheme->nperm = p->draws + 1;
   scheme->seed = p->seed;
   p->group_size = THD_perm_group_size(scheme);
   if (p->group_size == 0 ||
       (p->exact_requested && (p->group_size < 0 || p->group_size > THD_MVA_PERM_MAX_EXACT)))
      ERROR_exit("multivariate I/O"
                 ": exact permutation group is invalid or exceeds %d arrangements",
                 THD_MVA_PERM_MAX_EXACT);
   count = scheme->nperm;
   if (p->group_size > 0 && p->group_size <= THD_MVA_PERM_MAX_EXACT &&
       (p->exact_requested || count >= p->group_size))
      count = (int)p->group_size;
   /* Bound shared unit indices/signs, expanded rows, and generous per-unit
      scratch for block lists, validation and the generator. */
   bytes_per = (size_t)nu * (sizeof(int) + sizeof(signed char)) + (size_t)nrow * sizeof(int);
   if ((size_t)nu > THD_MVA_PERM_MEMORY / 128 ||
       (size_t)count > (THD_MVA_PERM_MEMORY - (size_t)nu * 128) / bytes_per)
      ERROR_exit("multivariate I/O"
                 ": permutation mappings exceed 256 MiB budget; request fewer random draws");
   set = THD_perm_set_build(scheme);
   THD_perm_scheme_free(scheme);
   if (!set || set->nperm != count)
      ERROR_exit("multivariate I/O"
                 ": permutation generator failed/count mismatch");
   p->nperm = set->nperm;
   p->is_exact = set->is_exact;
   if (p->exact_requested && !p->is_exact)
      ERROR_exit("multivariate I/O"
                 ": exact permutation request was not fulfilled");
   p->rows = THD_mva_allocate((size_t)p->nperm * nrow, sizeof(int));
   if (residual)
      memcpy(p->rows, set->perm, (size_t)p->nperm * nrow * sizeof(int));
   else if (!THD_pls_permutation_rows(d, p->mode, p->nperm, set->perm, p->rows, err, sizeof(err)))
      ERROR_exit("multivariate I/O"
                 ": %s",
                 err);
   THD_perm_set_free(set);
}

/* One canonical text stream supports both writing and verification. Verification
   reads bounded chunks and requires byte-for-byte equality, so extra/truncated
   rows, altered metadata, arbitrary mappings and changed identity order fail. */
void THD_mva_permutation_piece(FILE *fp, int verify, const char *text)
{
   size_t n = strlen(text);
   char input[256];
   if (n >= sizeof(input))
      ERROR_exit("multivariate I/O"
                 ": internal resampling index text overflow");
   if (verify) {
      if (fread(input, 1, n, fp) != n || memcmp(input, text, n))
         ERROR_exit(
             "multivariate I/O"
             ": replay differs from recorded generation or current subject/group/condition rows");
   } else if (fwrite(text, 1, n, fp) != n)
      ERROR_exit("multivariate I/O"
                 ": cannot write resampling index file");
}

/* Percent-encode only token-unsafe bytes (including percent itself). Plain
   identifiers remain readable; spaces, quotes and UTF-8 bytes round-trip
   exactly without trusting a second table parser's quoting conventions. */
void THD_mva_permutation_label(FILE *fp, int verify, const char *label)
{
   const unsigned char *p = (const unsigned char *)label;
   char token[4];
   for (; *p; p++) {
      if ((*p >= 'a' && *p <= 'z') || (*p >= 'A' && *p <= 'Z') || (*p >= '0' && *p <= '9') ||
          *p == '_' || *p == '-' || *p == '.') {
         token[0] = (char)*p;
         token[1] = 0;
      } else
         snprintf(token, sizeof(token), "%%%02X", *p);
      THD_mva_permutation_piece(fp, verify, token);
   }
}

/* Row descriptors are the full design identity, not a file-content checksum.
   Original row order is intentional: reorder the table and replay must fail.
   Source-row indices and arrangement identifiers in the file are one-based. */
void THD_mva_permutation_text(FILE *fp, int verify, const THD_mva_permutations *p,
                              const THD_pls_design *d, const THD_sampleset *ss, char **groups,
                              char **conditions)
{
   int i, j;
   char line[256];
   snprintf(line, sizeof(line), "3dPLS_PERMUTATIONS 1 %s %s %s %d %d\n",
            p->mode == THD_PLS_TASK ? "task" : "behavior", THD_MVA_PERM_ENGINE,
            p->exact_requested ? "exact" : "auto", p->draws, p->seed);
   THD_mva_permutation_piece(fp, verify, line);
   snprintf(line, sizeof(line), "dimensions %d %d %d %d\nsampling %s %d %lld\n", d->nrow,
            d->nsubject, d->ngroup, d->ncondition, p->is_exact ? "exact" : "monte_carlo", p->nperm,
            p->group_size);
   THD_mva_permutation_piece(fp, verify, line);
   THD_mva_permutation_piece(fp, verify,
                             "direction destination_to_source\nlabels percent_encoded_utf8\n");
   for (i = 0; i < d->nrow; i++) {
      int cell = d->row_cell[i];
      snprintf(line, sizeof(line), "row %d ", i + 1);
      THD_mva_permutation_piece(fp, verify, line);
      THD_mva_permutation_label(fp, verify, ss->subject_label[d->row_subject[i]]);
      THD_mva_permutation_piece(fp, verify, " ");
      THD_mva_permutation_label(fp, verify, groups[cell / d->ncondition]);
      THD_mva_permutation_piece(fp, verify, " ");
      THD_mva_permutation_label(fp, verify, conditions[cell % d->ncondition]);
      THD_mva_permutation_piece(fp, verify, "\n");
   }
   for (i = 0; i < p->nperm; i++) {
      snprintf(line, sizeof(line), "map %d", i + 1);
      THD_mva_permutation_piece(fp, verify, line);
      for (j = 0; j < d->nrow; j++) {
         snprintf(line, sizeof(line), " %d", p->rows[(size_t)i * d->nrow + j] + 1);
         THD_mva_permutation_piece(fp, verify, line);
      }
      THD_mva_permutation_piece(fp, verify, "\n");
   }
   THD_mva_permutation_piece(fp, verify, "end\n");
   if (verify && (fgetc(fp) != EOF || ferror(fp)))
      ERROR_exit("multivariate I/O"
                 ": trailing/unreadable permutation replay data");
}

/* Compare prospective paths through their existing parent directories, so
   ./name and absolute/symlinked-directory aliases cannot evade preflight. */
int THD_mva_same_output(const char *a, const char *b)
{
   char *ac = strdup(a), *bc = strdup(b), *as, *bs, *ad, *bd;
   char ar[PATH_MAX], br[PATH_MAX];
   int same;
   if (!ac || !bc)
      ERROR_exit("multivariate I/O"
                 ": cannot THD_mva_allocate output path check");
   as = strrchr(ac, '/');
   bs = strrchr(bc, '/');
   ad = as ? ac : ".";
   bd = bs ? bc : ".";
   if (as) {
      *as++ = 0;
      if (!*ac)
         ad = "/";
   } else
      as = ac;
   if (bs) {
      *bs++ = 0;
      if (!*bc)
         bd = "/";
   } else
      bs = bc;
   same = !strcmp(a, b) ||
          (!strcmp(as, bs) && realpath(ad, ar) && realpath(bd, br) && !strcmp(ar, br));
   free(ac);
   free(bc);
   return same;
}

/* Check index-export aliases against every text and dataset output before
   creating any files, including AFNI HEAD/BRIK and compressed BRIK spellings. */
void THD_mva_check_index_output(const char *output, int ntext, char **names, int nmap,
                                char **mapnames, THD_3dim_dataset **maps)
{
   int index;
   if (!output)
      return;
   for (index = 0; index < ntext; index++)
      if (THD_mva_same_output(output, names[index]))
         ERROR_exit("multivariate I/O"
                    ": index output collides with %s",
                    names[index]);
   for (index = 0; index < nmap; index++) {
      int collision = THD_mva_same_output(output, mapnames[index]);
      if (maps[index]) {
         char *compressed = THD_mva_path_name(DSET_BRIKNAME(maps[index]), ".gz", "");
         collision = collision || THD_mva_same_output(output, DSET_HEADNAME(maps[index])) ||
                     THD_mva_same_output(output, DSET_BRIKNAME(maps[index])) ||
                     THD_mva_same_output(output, compressed);
         free(compressed);
      }
      if (collision)
         ERROR_exit("multivariate I/O"
                    ": index output collides with %s",
                    mapnames[index]);
   }
}

/* Load the validated common volume/mask inputs without changing feature order.
   Returns owned X[n][vox.nar]; the caller also owns mask, maskset and vox.ar. */
float *THD_mva_load_masked(const THD_sampleset *ss, const char *maskname, intvec *out_vox,
                           THD_3dim_dataset **out_maskset, byte **out_mask)
{
   int i, j, nvox;
   intvec vox;
   byte *mask;
   float *x;
   THD_3dim_dataset *maskset;
   for (i = 0; i < ss->ndset; i++)
      THD_mva_check_grid(ss->dset[i], ss->dset[0], ss->dset_name[i]);
   nvox = ss->nvox;
   {
      MRI_IMAGE *im;
      float *v;
      maskset = THD_open_dataset(maskname);
      if (!maskset || DSET_NVALS(maskset) != 1)
         ERROR_exit("multivariate I/O"
                    ": -mask must select one volume");
      THD_mva_check_grid(maskset, ss->dset[0], maskname);
      im = THD_mva_load_float_brick(maskset, 0);
      v = MRI_FLOAT_PTR(im);
      for (i = 0; i < nvox; i++)
         if (!isfinite(v[i]))
            ERROR_exit("multivariate I/O"
                       ": mask voxel %d is not finite",
                       i);
      mask = THD_mva_allocate(nvox, sizeof(byte));
      for (i = 0; i < nvox; i++)
         mask[i] = (v[i] != 0);
      mri_free(im);
   }
   /* X stores rows of observations and columns in original mask-voxel order.
      The shared PLSC fit may exclude constant features and returns that mapping. */
   vox.nar = THD_countmask(nvox, mask);
   if (!vox.nar)
      ERROR_exit("multivariate I/O"
                 ": empty analysis mask; supply a nonempty -mask");
   vox.ar = THD_mva_allocate(vox.nar, sizeof(int));
   for (i = j = 0; i < nvox; i++)
      if (mask[i])
         vox.ar[j++] = i;
   if ((size_t)ss->nsample > SIZE_MAX / sizeof(float) / (size_t)vox.nar)
      ERROR_exit("multivariate I/O"
                 ": X matrix size overflow");
   x = THD_mva_allocate((size_t)ss->nsample * vox.nar, sizeof(float));
   for (i = 0; i < ss->nsample; i++) {
      MRI_IMAGE *im = THD_mva_load_float_brick(ss->dset[ss->sample_dset[i]], ss->sample_brick[i]);
      float *v = MRI_FLOAT_PTR(im);
      for (j = 0; j < vox.nar; j++) {
         if (!isfinite(v[vox.ar[j]]))
            ERROR_exit("multivariate I/O"
                       ": sample row %d, voxel index %d is not finite",
                       i + 1, vox.ar[j]);
         x[(size_t)i * vox.nar + j] = v[vox.ar[j]];
      }
      mri_free(im);
   }
   *out_vox = vox;
   *out_maskset = maskset;
   *out_mask = mask;
   return x;
}
