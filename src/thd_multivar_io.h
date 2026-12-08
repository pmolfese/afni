/* Shared volume I/O and replay helpers for 3dPLS and 3dCCA.
   Frontend routines terminate with ERROR_exit on invalid input or I/O failure.
   Returned allocations/streams/datasets are caller-owned unless documented by
   the operation (write_map closes and deletes its dataset; close_text closes).
   Inputs are borrowed. Generator calls are serial because the RNG is global.
   The complete-profile design validator is shared from thd_pls; no CCA fitting
   or PLS fitting is performed here. See implementation comments for formats. */
#ifndef THD_MULTIVAR_IO_H
#define THD_MULTIVAR_IO_H
#include "mrilib.h"
#include "thd_sampleset.h"
#include "thd_pls.h"

#define THD_MVA_PERM_ENGINE "afni-perm-v1"
#define THD_MVA_PERM_MAX_EXACT 200000
#define THD_MVA_PERM_MEMORY ((size_t)256 * 1024 * 1024)
typedef struct {
   int mode, exact_requested, draws, seed, nperm, is_exact;
   long long group_size;
   int *rows;
} THD_mva_permutations;

void *THD_mva_allocate(size_t n, size_t size);
char *THD_mva_path_name(const char *stem, const char *suffix, const char *ext);
void THD_mva_output_prefix(const char *prefix, char **stem, const char **extension);
char **THD_mva_comma_items(const char *text, int *q, const char *option);
void THD_mva_check_grid(THD_3dim_dataset *d, THD_3dim_dataset *ref, const char *name);
MRI_IMAGE *THD_mva_load_float_brick(THD_3dim_dataset *d, int brick);
void THD_mva_encode_role(const THD_sampleset *ss, const char *name, int **code, char ***labels,
                         int *count);
THD_3dim_dataset *THD_mva_new_map(const char *program, THD_3dim_dataset *ref, const char *name,
                                  int nbrick, int argc, char **argv);
void THD_mva_map_brick(THD_3dim_dataset *out, int brick, const char *label);
void THD_mva_write_map(THD_3dim_dataset *map, const char *name);
FILE *THD_mva_new_text(const char *name);
void THD_mva_close_text(FILE *fp, const char *name);
void THD_mva_json_string(FILE *fp, const char *s);
void THD_mva_json_doubles(FILE *fp, const double *v, size_t n);
int THD_mva_decimal_integer(const char *text, int minimum, const char *name);
void THD_mva_permutation_header(FILE *fp, THD_mva_permutations *p, int partial);
void THD_mva_permutation_build(THD_mva_permutations *p, const THD_pls_design *d, int residual);
void THD_mva_permutation_piece(FILE *fp, int verify, const char *text);
void THD_mva_permutation_label(FILE *fp, int verify, const char *label);
void THD_mva_permutation_text(FILE *fp, int verify, const THD_mva_permutations *p,
                              const THD_pls_design *d, const THD_sampleset *ss, char **groups,
                              char **conditions);
int THD_mva_same_output(const char *a, const char *b);
void THD_mva_check_index_output(const char *output, int ntext, char **names, int nmap,
                                char **mapnames, THD_3dim_dataset **maps);
float *THD_mva_load_masked(const THD_sampleset *ss, const char *maskname, intvec *vox,
                           THD_3dim_dataset **maskset, byte **mask);
#endif
