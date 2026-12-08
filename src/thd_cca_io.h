/* CCA-specific row alignment and replay, built on the shared multivariate I/O.
   These frontend helpers use ERROR_exit on bad input/I/O, like thd_multivar_io.
   No command options or file-content checksums are defined here. */
#ifndef THD_CCA_IO_H
#define THD_CCA_IO_H
#include "thd_cca.h"
#include "thd_multivar_io.h"
#include "thd_crossval.h"

/* C2 labeled matrices carry explicit row IDs and ordered column identities.
   A caller must label its actual data honestly; labels cannot detect a numeric
   permutation performed without updating IDs. All arrays are borrowed. */
typedef struct {
   int n, p;
   const float *values;
   const char *const *row_ids;
   const char *const *names;
} THD_cca_labeled_matrix;
typedef struct {
   const THD_sampleset *samples;
   const char *unit_column, *fold_column;
   int nlevels, fixed; /* fixed: exactly two levels, "train", "test" */
   const char *const *levels;
   THD_cca_labeled_matrix x, y;
   int nz;
   const char *const *znames; /* numeric table columns; implicit intercept */
   int px, py, modes;
   double rank_tol;
} THD_cca_eval_spec;
#define THD_CCA_EVAL_PROTOCOL "c2_heldout_reference_v1"
#define THD_CCA_EVAL_FIT_FAILED 1
#define THD_CCA_EVAL_PROJECT_FAILED 2
typedef struct {
   THD_cca_train *fit;
   int train_units, test_units, status; /* status=0 includes undefined modes */
   char error[512];
   double *xs, *ys; /* [plan->ntest[f]][fit->model->k], NULL on failure */
} THD_cca_eval_fold;
/* Owned immutable evaluation and provenance snapshot. Full finite numeric inputs
   are copied to bind results to their actual values, not just file names. Source
   paths/bricks use sampleset identity resolution, with grid/affine snapshots,
   not image-content hashes. Require a common source grid/affine as in volume I/O.
   Do not modify any field/array. Models, identities, plans and scores survive
   freeing all caller data. Serialization below records this snapshot and its computed state. */
typedef struct {
   int n, p, q, nz, nlevels, fixed, px, py, modes;
   double rank_tol;
   char *protocol, *unit_column, *fold_column;
   char **sample, **subject, **source, **unit, **assignment, **levels;
   char **xnames, **ynames, **znames;
   int *table_row, *brick;
   int *shape; /* [n][3], source dataset grid dimensions */
   double *affine; /* [n][12], source voxel-to-DICOM affine */
   float *x, *y, *z;
   THD_foldplan *plan;
   THD_cca_eval_fold *fold;
   double *values, *mean; /* values[nfold][modes], mean[modes] */
   int *flags, *count; /* metric flags[nfold][modes], finite coverage[modes] */
} THD_cca_evaluation;
/* Unlike the legacy frontend helpers below, C2 returns NULL/0 with a bounded
   diagnostic on invalid input/allocation. Require aligned X/Y IDs, unique row
   and within-block schema names, explicit nonempty folds and whole units.
   Known subjects and equivalent resolved source selections cannot cross units,
   even inside one fold. At least two train/test units per fold. Unequal unit
   sizes are allowed (row-weighted fitting, equal-fold metrics). Fixed or
   complementary K-fold only, no exclusions. No inference or tuning.
   Failed fits/projections remain in the result with status/error, NaN metrics
   and EVAL_FAILED flags; incomplete coverage makes the aggregate NaN. Fatal
   metadata/input/result-workspace errors return NULL. Each dense allocation
   and fold-index budget is bounded to 256 MiB. Free is NULL-safe. */
THD_cca_evaluation *THD_cca_evaluate(const THD_cca_eval_spec *spec, char *err, int nerr);
void THD_cca_evaluation_free(THD_cca_evaluation *result);
/* Verify the complete current input binding: row/table order, subjects, resolved
   sources/bricks/grids/affines, units/folds, ordered schemas, controls and all numeric inputs.
   Builds no fits and never changes result. Caller may use this before reuse;
   changed values are rejected even when labels are unchanged. */
int THD_cca_evaluation_check(const THD_cca_evaluation *result,
   const THD_cca_eval_spec *spec, char *err, int nerr);
/* Reproject one bound held-out fold, with exactly its ordered row IDs/schema.
   Optional Z is also labeled and row-aligned. New values are permitted, but
   stored evaluation scores/metrics remain unchanged. Use evaluation_check to
   certify reuse of the original result. Caller owns scores[ntest][k]. */
int THD_cca_evaluation_project(const THD_cca_evaluation *result, int fold, int block,
   const THD_cca_labeled_matrix *value, const THD_cca_labeled_matrix *z,
   double *scores, char *err, int nerr);

/* Version 1 JSON evaluation record, including finite input values, provenance,
   transforms, scores and metrics. Streams are borrowed; caller closes/checks
   close errors. write returns 0 on I/O failure (partial output invalid).
   replay recomputes the serialized representation of an already freshly
   evaluated result and byte-verifies the input through EOF. No cached model is
   loaded. Reject changed inputs/state, edited JSON and cross-build roundoff.
   Replay requires the original controls and inputs; not a standalone model
   importer or a permutation stream. Both return 0 with bounded diagnostics. */
int THD_cca_evaluation_write(const THD_cca_evaluation *result, FILE *fp, char *err, int nerr);
int THD_cca_evaluation_replay(const THD_cca_evaluation *result, FILE *fp, char *err, int nerr);

/* M9a declares one complementary inner K-fold plan for EACH outer-training
   parent, in outer-fold order. row_ids must equal that parent's training rows
   in their original sample order; no outer-test/excluded/duplicate rows. Inner
   units/subjects/sources inherit the outer binding, never a second labeling.
   All spec arrays are borrowed; grid is ordered [ncandidate][2], alpha_X/Y. */
typedef struct {
   const char *parent;
   int n, nlevels;
   const char *const *row_ids, *const *assignment, *const *levels;
} THD_cca_ridge_inner_spec;
typedef struct {
   THD_cca_eval_spec outer;
   int nparent, ncandidate;
   const THD_cca_ridge_inner_spec *inner;
   const double *grid;
} THD_cca_ridge_nested_spec;
#define THD_CCA_RIDGE_PROTOCOL "m9a_ridge_nested_reference_v1"
#define THD_CCA_RIDGE_NO_CANDIDATE 3
/* Each trial owns its model, raw test scores and metric arrays. Fit/project
   failures retain status/error and NaN/EVAL_FAILED metrics; projection failure
   retains its fitted model. Inner metrics have one mode, outer metrics the
   requested count. Undefined metrics alone leave status=0. */
typedef struct {
   THD_cca_ridge *fit;
   int status;
   char error[512];
   double *xs, *ys, *values;
   int *flags;
} THD_cca_ridge_trial;
typedef struct {
   char *parent;
   int n, nlevels;
   char **row_ids, **assignment, **levels;
   THD_foldplan *plan; /* LOCAL indices into input->plan->train[parent] */
   int *train_units, *test_units;
   THD_cca_ridge_trial *trial; /* candidate-major [ncandidate][nlevels] */
   double *selection_mean;
   int *selection_count;
   int selected; /* -1 if no complete eligible candidate */
   THD_cca_ridge_trial outer; /* fresh refit, never borrowed from an inner trial */
} THD_cca_ridge_parent;
/* Entire owned immutable result. input is a C2 provenance snapshot with no C2
   fits/metrics; it binds finite input values, identities, controls and the outer
   plan. Inner-local -> global rows map through input->plan->train[f]. Grid and
   all inner metadata are copied before ANY fitting. All caller storage may be
   freed. No standalone deployment model, serialization, CLI or inference. */
typedef struct {
   char *protocol;
   THD_cca_evaluation *input;
   int ncandidate;
   double *grid;
   THD_cca_ridge_parent *parent;
   double *values, *mean; /* outer [nfold][modes], complete equal-fold mean[modes] */
   int *flags, *count;
} THD_cca_ridge_nested;
/* Fit each candidate independently in each inner training fold; select by the
   complete signed leading-mode mean, using THD_cca_ridge_select. Refit only the
   selected pair on ALL outer training rows; never fall back after failed refit
   or outer projection. No eligible candidate is a retained outer failure.
   Invalid metadata/inputs, or orchestration allocation errors return NULL with
   a bounded diagnostic. Numerical fit/projection errors remain trial failures.
   Each dense array and total inner-index/trial-record budget is <=256 MiB.
   Free is NULL-safe, including partial construction. */
THD_cca_ridge_nested *THD_cca_ridge_nested_evaluate(const THD_cca_ridge_nested_spec *spec,
   char *err, int nerr);
void THD_cca_ridge_nested_free(THD_cca_ridge_nested *result);
/* Exact full input/row/schema/source/outer/parent/inner/grid/control binding;
   builds no fits, changes no state. Renaming or reordering a grid/plan rejects
   reuse even if it happens to produce equivalent scores. */
int THD_cca_ridge_nested_check(const THD_cca_ridge_nested *result,
   const THD_cca_ridge_nested_spec *spec, char *err, int nerr);
/* Project a bound outer test (candidate=inner=-1) or inner validation fold
   (candidate>=0, inner>=0). Row IDs/schema/Z must exactly match that fold in
   order. New finite values are permitted without mutating stored results.
   Caller owns scores[ntest][fit->k]; no implicit candidate/parent fallback. */
int THD_cca_ridge_nested_project(const THD_cca_ridge_nested *result,
   int outer, int candidate, int inner, int block,
   const THD_cca_labeled_matrix *value, const THD_cca_labeled_matrix *z,
   double *scores, char *err, int nerr);

/* Owned immutable snapshot after preparation (except the one-time permutation
   setup). row_of[canonical] gives the original sample index; canonical_of is its
   inverse. table_row preserves original metadata-row identity. No source table,
   sample set or input array is reordered or retained by reference. */
typedef struct {
   int n, g, m, nc;
   THD_datatable_index *index;
   int *row_of, *canonical_of, *table_row, *brick;
   char **sample, **subject, **source, **xnames, **ynames, **cnames;
   double *c; /* original, unnormalized cluster C, including explicit intercept */
   THD_cca_cluster *fit;
   THD_mva_permutations permutations;
} THD_cca_rows;

/* Require exactly one sample for each explicitly ordered (cluster, role) pair.
   X[n][p], Y[n][q] are finite floats in sample order; feature names are unique
   and nonempty within each block. Sample IDs must be unique/nonempty. Metadata
   is accessed through ss->table_row, never by assuming sample==table row.
   nc=0 is ordinary CCA with cnames=NULL. Otherwise cnames[0] must be
   "(Intercept)"; remaining names identify finite DOUBLE-valued table columns
   constant within each cluster. nc=1 means role-specific intercepts only.
   Explicit dropped indices refer to the declared cluster order; NULL/0 uses
   the design-only selection rule. All other fit contracts are thd_cca's.
   This layer does not decide whether cluster independence is scientifically
   justified. Caller supplies aligned X/Y, stable feature identities and an
   already validated sample set. Free the result with THD_cca_rows_free. */
THD_cca_rows *THD_cca_rows_prepare(const THD_sampleset *ss,
   const char *cluster_column, const char *role_column,
   int g, char **clusters, int m, char **roles,
   const float *x, int p, char **xnames, const float *y, int q, char **ynames,
   int nc, char **cnames, const int *dropped, int ndropped,
   int px, int py, double tol);
void THD_cca_rows_free(THD_cca_rows *rows);
/* Return owned original-sample-order training scores [n][k] in both outputs. */
void THD_cca_rows_scores(const THD_cca_rows *rows, double **xs, double **ys);
/* Generate once, serially using AFNI's global permutation RNG. exact requires
   draws=seed=0; Monte Carlo uses draws>=1, seed>=0, includes identity, and may
   become exhaustive for a small group. Arrays use canonical/residual roles. */
void THD_cca_rows_generate(THD_cca_rows *rows, int draws, int seed, int exact);
/* Caller owns binary-mode streams. Save binds original sample/table order,
   sample/subject IDs, resolved dataset paths/bricks, declared cluster/role order, features,
   raw/normalized C, selector, full Q, fit ranks/PCA/tolerance, engine and maps.
   Load regenerates and byte-verifies the entire stream including EOF before
   returning maps. Changed source order, basis (even harmless compiler rounding),
   unsupported format, tampering or trailing bytes fail. This is design/mapping
   provenance, NOT a checksum of image contents or a cached inferential result.
   A fresh prepared object is required for loading; no maps are accepted from
   untrusted text directly. A stream cannot be reused as an unrestricted map. */
void THD_cca_rows_save(const THD_cca_rows *rows, FILE *fp);
void THD_cca_rows_load(THD_cca_rows *rows, FILE *fp);
/* Write version-1 ridge JSON from an owned result. Replay serializes a freshly
   evaluated result and compares canonical bytes through EOF (same build/input).
   It verifies every input, ordered plan/grid, failed trial and fitted transform;
   it does not deserialize a model or permit cross-build numeric tolerances. */
int THD_cca_ridge_nested_write(const THD_cca_ridge_nested *r, FILE *fp, char *err, int nerr);
int THD_cca_ridge_nested_replay(const THD_cca_ridge_nested *r, FILE *fp, char *err, int nerr);

#endif
