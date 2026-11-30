#ifndef THD_PLS_H
#define THD_PLS_H

#include "thd_linalg.h"

#define THD_PLS_CORRELATION 0
#define THD_PLS_COVARIANCE  1
#define THD_PLS_RANK_TOL 1.e-10
#define THD_PLS_BEHAVIOR 0
#define THD_PLS_TASK     1

/* Complete subject-by-condition design, with subjects nested within groups.
   Codes are zero-based, dense, and in the caller's desired label order.
   Cells are group*ncondition+condition. Every group needs >=2 subjects.
   Rows may be arbitrarily interleaved. Construction copies all needed state;
   inputs remain caller-owned. Results are read-only and owned by the caller.
   Invalid, duplicate, missing, or inconsistent observations return NULL with
   a bounded diagnostic (row numbers in diagnostics are one-based). */
typedef struct {
   int nrow, nsubject, ngroup, ncondition, ncell;
   int *row_cell, *count, *offset, *rows;
   int *row_subject, *subject_group, *subject_rows; /* [row], [subject], [subject][condition] */
} THD_pls_design;

THD_pls_design *THD_pls_design_create(int nrow, int nsubject, int ngroup,
   int ncondition, const int *subject, const int *group, const int *condition,
   char *err, int nerr);
void THD_pls_design_free(THD_pls_design *d);

/* Expand and validate identity-first permutation sets into original-row indices.
   Borrowed units[nperm][nunit] maps destination to source, zero-based: behavior
   uses nunit=nsubject and moves complete Y profiles within group; task uses
   nunit=nrow and moves X rows within subject. No sign flips. Each mapping must
   be bijective and slot zero must be literal identity. Repeated arrangements
   after slot zero are permitted (Monte Carlo sampling with replacement).
   Caller owns output rows[nperm][nrow], which must not alias units. Return 1
   on success, 0 with diagnostic on failure; discard partial output on failure.
   This validates restrictions, not randomness or completeness of an exact set.
   Designs/inputs are unmodified; calls have independent scratch storage. */
int THD_pls_permutation_rows(const THD_pls_design *d, int mode, int nperm,
   const int *units, int *rows, char *err, int nerr);

/* PLSC model. Behavioral fits take finite row-major float X[nrow][ninput]
   and Y[nrow][q]; means, sample SDs, cross-products and SVD use doubles.
   Equal-weight cell blocks are Yc'Xc/(ncell_rows-1), after within-cell
   centering and (for correlation) sample-SD scaling of both blocks.
   Constant Y columns fail. X features constant in any cell are excluded.
   Reject an empty feature set; zero cross-covariance succeeds with rank=0.

   Model owns all arrays and does not borrow design or training data.
   feature[p] maps retained feature columns to original X columns. Means and
   scales are compact [cell][p] or [cell][q]; scales are 1 in covariance mode.
   svd decomposes cross[ncell*q][p] with U indexing cell/Y and V indexing
   retained X. fraction[r] is the fraction of squared cross-block matrix norm
   (NaN if zero). All thin factors are kept; only the first svd->rank are
   interpretable/returned by project. No fitting or inference uses randomness.
   On failure return NULL and release partial state. Read models without
   mutation; *_free functions accept NULL. */
typedef struct {
   int nrow, ninput, p, q, ncell, normalization, mode, ncondition;
   int *feature;
   double *xmean, *xscale, *ymean, *yscale, *cross, *fraction;
   double *cell_mean;          /* task only: original means [ncell][p] */
   double rank_tol;
   THD_svd *svd;
} THD_pls_model;

THD_pls_model *THD_pls_behavior_fit(const THD_pls_design *design,
   const float *x, int ninput, const float *y, int q, int normalization,
   double rank_tol, char *err, int nerr);

/* Task PLS: at least two conditions, equal-weight cell means centered across
   conditions within each group. Retain ALL finite input features, including
   features constant within cells. No subject-wise standardization. q=0 and
   no Y transforms; cross[ncell][p] contains centered means. xmean[cell][p]
   repeats the group's grand condition mean; xscale is all ones. Projected
   scores are (X - fitted group mean) V; svd->u indexes cells. No group-main-
   effect or alternative interaction centering is implied. Ownership, rank,
   sign, zero-matrix and failure contracts match behavioral fitting. */
THD_pls_model *THD_pls_task_fit(const THD_pls_design *design,
   const float *x, int ninput, double rank_tol, char *err, int nerr);
void THD_pls_free(THD_pls_model *m);

/* Global permutation results. statistics[nperm][2] holds sum(s^2) over the
   FULL spectrum and the unrotated leading singular value, in that order.
   Slot zero is observed identity. count includes identity exactly once;
   p=count/nperm for exact sets or (1+random_exceedances)/(B+1) for B=nperm-1.
   Inclusive ties use 64*DBL_EPSILON*max(observed,null), with no absolute floor.
   mc_tail and mc_low/high describe the underlying exceedance probability from
   the B random draws: k/B and a pointwise 95% Wilson interval (not an interval
   for an effect, and not a multiplicity adjustment). They are NaN for exact
   enumeration. Omnibus is primary; leading LV is secondary/exploratory.
   Output owns its arrays, free with THD_pls_null_free (NULL-safe). */
typedef struct {
   int nperm, is_exact, count[2];
   double *statistics, p[2], mc_tail[2], mc_low[2], mc_high[2];
} THD_pls_null;

/* Evaluate verified M4a row mappings on the SAME design/data used to fit m.
   X[nrow][m->ninput], Y[nrow][m->q] (NULL for task) and zero-based
   rows[nperm][nrow] are borrowed and unmodified. Refit each relabeling with
   the original definitions and fixed feature set; display rank_tol does not
   truncate either statistic. All row restrictions/bijections/identity are
   validated here; caller must certify random sampling or exact completeness
   (e.g. M4a generation/verified replay), which restrictions alone cannot prove.
   Serial, no RNG, no Procrustes, no redraw/drop of failed fits. Return NULL
   with the failing arrangement number on error; no partial inference result.
   No calibration, later-LV, voxelwise or fixed-contrast claim is implied. */
THD_pls_null *THD_pls_permutation_test(const THD_pls_design *d,
   const THD_pls_model *m, const float *x, const float *y, int nperm,
   const int *rows, int is_exact, char *err, int nerr);
void THD_pls_null_free(THD_pls_null *result);

/* Apply stored transforms/weights to new rows, without learning from them.
   X uses the original ninput columns; cell[n] maps each row to a fitted cell.
   Y may be NULL to project X alone. Caller owns output doubles [n][rank].
   Rank-zero models write no scores and allow NULL outputs. Otherwise X/output
   are required; Y/output must both be supplied or both NULL. Returns 1 on
   success, 0 on failure; partial output is invalid on failure. Each call has
   private scratch and does not modify the model or input. Task models require
   both Y and yscore to be NULL, including at rank zero. */
int THD_pls_project(const THD_pls_model *m, const float *x, const float *y,
   int n, const int *cell, double *xscore, double *yscore, char *err, int nerr);

/* Prespecified task contrasts. Input C[ncell][k] is finite double, in the
   model's cell order. Columns are independently normalized to unit L2 norm,
   must sum to zero within EACH group (absolute tolerance 1e-12 after
   normalization), and must be independent under the fitted SVD rank tolerance.
   Nonorthogonal contrasts are allowed. Input signs/order are preserved; the
   SVD only checks coefficient rank and never rotates coefficients or patterns.
   pattern[p][k] = cross' C uses the full centered matrix, including discarded
   task LVs. norm[k] is the pattern L2 norm. Zero patterns are valid; contrasts
   are never filtered by task rank. Results own their arrays; inputs unmodified.
   On failure return NULL with a diagnostic; *_free accepts NULL. */
typedef struct {
   int p, ncell, k;
   double *coefficient, *pattern, *norm;
} THD_pls_contrasts;

THD_pls_contrasts *THD_pls_contrast_fit(const THD_pls_model *model,
   const double *coefficient, int k, char *err, int nerr);
void THD_pls_contrasts_free(THD_pls_contrasts *contrasts);

/* Project new rows onto RAW contrast patterns using the task model's stored
   group centering. Caller must pair contrasts with the model used to fit them.
   X[n][ninput], cell[n], and output double scores[n][k] are caller-owned.
   No normalization by pattern norm: zero patterns give zero scores. Return
   1 on success, 0 on failure; partial output is invalid. No state is mutated. */
int THD_pls_contrast_project(const THD_pls_model *model,
   const THD_pls_contrasts *contrasts, const float *x, int n, const int *cell,
   double *scores, char *err, int nerr);

#endif
