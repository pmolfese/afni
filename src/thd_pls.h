#ifndef THD_PLS_H
#define THD_PLS_H

#include "thd_linalg.h"
#include <stddef.h>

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

/* Fit only selected SUBJECTS, preserving complete profiles and original cell
   coordinates. selected[nsubject] contains 0/1; every group must retain >=2
   subjects. Feature selection, centering, scaling and orientation are learned
   solely from selected rows, with no full-data model as input. Excluded rows
   are not inspected for finite values. Borrow input matrices in original row
   order; result owns its fitted state. NULL on invalid selection or fit error. */
THD_pls_model *THD_pls_subject_fit(const THD_pls_design *design,
   int mode, int normalization, const float *x, int p, const float *y, int q,
   double rank_tol, const unsigned char *selected, char *err, int nerr);

/* Subject-cluster bootstrap expansion. subjects[nboot][nsubject] gives a
   zero-based source subject for each destination slot, within the SAME group.
   Sources may repeat; no identity slot is inserted or required. Each source's
   complete condition profile is copied into destination rows in original row
   order. Caller owns rows[nboot][nrow]; buffers must not overlap. Return 1 on
   success, 0 on invalid dimensions/indices/strata. Validate all inputs before
   writing output. No allocation, RNG, mutation of the design, or fitting. */
int THD_pls_bootstrap_rows(const THD_pls_design *design, int nboot,
   const int *subjects, int *rows, char *err, int nerr);

#define THD_PLS_BOOT_ERROR     (-1)
#define THD_PLS_BOOT_OK          0
#define THD_PLS_BOOT_CONSTANT_X  1
#define THD_PLS_BOOT_CONSTANT_Y  2
#define THD_PLS_BOOT_RANK_LOSS   3

/* Refit ONE paired subject bootstrap draw from the SAME design/data as model.
   Borrow X[nrow][ninput], Y[nrow][q] (NULL for task), source[nsubject]. Both
   blocks move together, preserving condition pairing; duplicate source IDs
   occupy distinct destination subject slots. Re-estimate means/scales in the
   draw, keeping the observed structural feature set fixed. Behavioral draws
   with constant retained X or Y in any cell return a degeneracy code (also in
   covariance mode, following the observed-fit constant-variable contract).
   Task retains constant features. Rank below the observed retained rank is
   a separate degeneracy; a rank-zero reference is an error.
   *fit is set to NULL on entry. Only BOOT_OK returns an owned, UNALIGNED model
   via *fit, freed with THD_pls_free. ERROR covers invalid inputs, allocation or
   numerical failure; err identifies the reason for every non-OK result.
   No redraw, filtering, RNG, mode matching, BSR or interval calculation here.
   Callers must retain/count degeneracy statuses, not silently condition their
   bootstrap summaries on successful fits. No inputs or reference state mutate.
   Calls have independent scratch and may evaluate immutable mappings in any
   order. Model/design pairing is the caller's responsibility. */
int THD_pls_bootstrap_fit(const THD_pls_design *design,
   const THD_pls_model *model, const float *x, const float *y,
   const int *source, THD_pls_model **fit, char *err, int nerr);

#define THD_PLS_ALIGN_GAP_TOL 1.e-6
#define THD_PLS_ALIGN_MATCH_TOL 1.e-8
#define THD_PLS_ALIGN_REFERENCE_GAP 1
#define THD_PLS_ALIGN_DRAW_GAP      2
#define THD_PLS_ALIGN_AMBIGUOUS     4
#define THD_PLS_ALIGN_REFIT_FAILED  8

/* Match reference retained modes to distinct retained draw modes by maximizing
   sum(abs((Uref' Udraw + Vref' Vdraw)/2)). Both factors have unit columns;
   neither block dominates by its dimension. Joint sign is sign of that same
   inner product and MUST multiply both U and V (and their scores). No rotation
   or singular-value scaling. Models/factors are borrowed, unmodified, and must
   share feature/cell coordinates. Draw rank must be >= reference rank.

   source[k] and sign[k] define aligned column i = sign[i]*draw[:,source[i]].
   similarity is the absolute joint cosine; margin is the optimum total minus
   the best total excluding that edge (+infinity if no alternative exists).
   flags[k] is a bitmask: reference/draw relative singular gap <= gap_tol*s_max
   to ANY other thin mode (including discarded modes), or ambiguous matching.
   A match is ambiguous if its joint similarity <= match_tol or forbidding its
   assigned edge permits an assignment within match_tol of the optimum total.
   Tolerances are finite in [0,1); defaults above are numerical diagnostics,
   not confidence thresholds. All thin factors must be finite and canonical
   (nonnegative descending s). Nonzero flags forbid individual-mode BSRs.

   subspace_u/v are mean squared principal-angle cosines for the k-dimensional
   reference and matched draw spaces, invariant to signs/internal rotations.
   They are NaN when a spectral cluster crosses either selected-space boundary
   or an equally good assignment changes the selected draw space. Interior
   tied modes can therefore have valid subspace diagnostics but invalid BSRs.
   Owned result; free with THD_pls_alignment_free. NULL on invalid input or
   allocation failure. No RNG, input mutation or permutation-test use. */
typedef struct {
   int k, *source, *sign, *flags, subspace_valid;
   double *similarity, *margin, subspace_u, subspace_v;
} THD_pls_alignment;
THD_pls_alignment *THD_pls_align(const THD_pls_model *reference,
   const THD_pls_model *draw, double gap_tol, double match_tol,
   char *err, int nerr);
void THD_pls_alignment_free(THD_pls_alignment *alignment);

/* As THD_pls_align, but permit independently selected feature subsets of the
   SAME original feature axis. Expand missing V entries to zero for matching,
   preserving each column's norm. No intersection-based reselection/refitting.
   Reference rank must not exceed draw rank; all other alignment contracts
   apply. Intended for independently fitted split halves, never test-driven
   alignment of held-out evaluation. Inputs are borrowed and unchanged. */
THD_pls_alignment *THD_pls_align_features(const THD_pls_model *reference,
   const THD_pls_model *draw, double gap_tol, double match_tol,
   char *err, int nerr);

/* Streaming unit-V salience bootstrap over explicit subject mappings
   subjects[nboot][nsubject]; no inserted identity. nboot >= 2. Refit each draw,
   match/sign both sides, and accumulate double Welford moments of aligned V.
   mean/se/bsr[p][k] use retained-feature order; se is sample SD (B-1), NOT the
   standard error of the Monte Carlo mean. bsr = observed unit V / se, without
   singular-value scaling. Zero se gives NaN BSR and valid=0, never infinity.

   Strict policy: a mode needs a valid alignment in ALL requested draws.
   Any constant-X/Y or rank-loss draw invalidates all individual-mode summaries;
   an alignment flag invalidates the affected mode across the entire ensemble.
   Invalid modes have NaN mean/se/bsr. No success-conditioned estimates, redraw,
   or silent dropout. Per-draw refit statuses and per-mode flags/counts remain
   available. refit_count indexes OK, CONSTANT_X, CONSTANT_Y, RANK_LOSS;
   mode_count counts individually usable draws even when the final strict
   summary is invalid. Invalid input, allocation or numerical error aborts with NULL
   and the draw number; there is no partial usable result.

   subspace_u/v average only explicitly valid subspace diagnostics, with
   subspace_count reported (not coverage or an unconditional stability claim).
   Serial, no RNG; reference/data/design must be the same as for the fit API.
   u_low/u_high/u_valid[u_rows][k] summarize aligned UNIT U saliences in
   cell/Y order (behavior: cell*q+y; task: cell). Nominal pointwise 95%
   percentile bounds use sorted samples, h=(nboot-1)*probability and linear
   interpolation at probabilities .025 and .975. No singular-value scaling,
   bias correction, multiplicity adjustment or coverage claim. The SAME
   all-draw mode flags/counts govern these intervals: invalid modes have NaN
   bounds and u_valid=0. Constant identified saliences give valid zero-width
   intervals, unlike the undefined BSR when its denominator is zero.
   U samples are temporary, occupy nboot*u_rows*k doubles (capped at 256 MiB),
   and are freed before return. Exceeding the cap aborts before refits.
   Additional summary memory is O(p*k+nboot*u_rows*k), plus one ordinary refit and
   O(k*draw_rank) alignment workspace at a time; never O(nboot*p*k) maps.
   Results own arrays, freed by THD_pls_bootstrap_free. No statistic tags,
   p-values or coverage claim are attached. */
#define THD_PLS_INTERVAL_PERCENTILE 0
#define THD_PLS_INTERVAL_CONE       1
#define THD_PLS_INTERVAL_NESTED     2

typedef struct {
   int nboot, p, k, *status, *mode_count, *mode_flags, refit_count[4];
   int subspace_count, u_rows, interval_method;
   double *mean, *se, *bsr, subspace_u, subspace_v;
   double *u_low, *u_high, *u_cosine;
   unsigned char *valid, *u_valid;
   /* Nested-only: BSR fields above still describe the outer ensemble.
      u_flags[k] combines both levels; tail_unresolved[k] is separate.
      inner_flags/inner_count[nboot][k] use observed-mode order;
      inner_status[nboot][4] counts every requested inner fit's local status.
      A failed outer parent gives inner_flags=8 and inner_count=0.
      Numerically invalid modes have calibrated_level=NaN and tail_unresolved=0
      (tail not assessed). Otherwise an unresolved level is infinity. */
   int ninner, *u_flags, *tail_unresolved, *inner_flags, *inner_count, *inner_status;
   double *calibrated_level;
} THD_pls_bootstrap;
THD_pls_bootstrap *THD_pls_bootstrap_run(const THD_pls_design *design,
   const THD_pls_model *model, const float *x, const float *y,
   int nboot, const int *subjects, double gap_tol, double match_tol,
   char *err, int nerr);
/* Explicit interval choice; the entry point above preserves percentile output.
   CONE uses the .05 type-7 quantile c of jointly aligned unit-U cosines, then
   projects {u: ||u||=1, observed_U'u >= c} onto each coordinate. These are
   bounds for a nominal 95% whole-U-vector region PER mode, not pointwise
   percentiles or a familywise region across modes. See Fisher et al. (2016),
   doi:10.1080/01621459.2015.1062383 for PCA confidence cones; PLS coverage is
   separately audited. u_cosine[k] contains c (NaN for invalid modes) for CONE
   and is NULL for PERCENTILE. Both methods use exactly the same all-draw
   degeneracy flags/counts and joint signs; no absolute cosine or rotation.
   CONE temporarily stores nboot*k doubles, with the same 256 MiB sample cap.
   Both methods have failed a frozen Gaussian coverage audit and remain
   exploratory; these nominal regions are not calibrated confidence claims.
   No additional RNG draws or changes to V moments/BSRs. Inputs borrowed;
   result owned as above; invalid method/allocation/numerical errors fail. */
THD_pls_bootstrap *THD_pls_bootstrap_run_interval(const THD_pls_design *design,
   const THD_pls_model *model, const float *x, const float *y,
   int nboot, const int *subjects, double gap_tol, double match_tol,
   int interval_method, char *err, int nerr);
void THD_pls_bootstrap_free(THD_pls_bootstrap *result);

/* Nested unit-U cone calibration, with explicit borrowed subject mappings:
   outer[nboot][nsubject], inner[nboot][ninner][nsubject], ninner>=2.
   Inner indices address positions in their outer sample, NOT original data;
   both levels preserve groups and whole condition profiles. Every refit is
   evaluated. Align inner fits to their immediate parent's full retained rank,
   map flags back through the outer assignment, and require all fits valid per
   mode. Rank loss invalidates all parent modes; no redraw, rotation or dropout.
   Invert each inner type-7 squared-chord quantile to cover its outer error.
   Select ordered level ceil(.95*nboot), then apply that level to the outer
   type-7 squared errors and project the directed unit-U cap. Unattainable
   levels are infinity; a selected infinity yields NaN bounds/u_valid=0 with
   tail_unresolved=1. Numerical flags and unresolved tails remain distinct.
   No clipping/extrapolation of levels. Zero error may yield level=0/width=0.
   Outer BSRs/SDs retain their existing flags and values. This calibration does
   not turn BSRs into z scores. Owned result, NULL on invalid input/allocation/
   numerical failure. Temporary scalar samples/diagnostics capped at 256 MiB;
   one parent data matrix and one inner refit at a time, never B*I voxel maps.
   Verified research coverage concerns two nonzero population modes in six
   Gaussian designs only; it is not a universal or across-mode guarantee. */
THD_pls_bootstrap *THD_pls_bootstrap_run_nested(const THD_pls_design *design,
   const THD_pls_model *model, const float *x, const float *y,
   int nboot, const int *outer, int ninner, const int *inner,
   double gap_tol, double match_tol, char *err, int nerr);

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

/* Evaluation primitives over validated fitted designs and projection arrays.
   Inputs are borrowed, unchanged and must have compatible axes: rows[n] index
   d's original rows; scores[n][k] use active rank k; cell/group/component and
   contrast-column indices must be in range. Callers supply non-NULL outputs.
   Correlation returns NaN for fewer than two rows or zero variance; task
   effects flag missing conditions through complete. Apply LV flags before reporting.
   Cosines require the same models used to create match; NULL/flagged matches
   yield NaNs. Reference flags compare against all r singular values, not only
   retained ones. No fitting, test-driven alignment or allocation occurs here. */
int THD_pls_singular_gap(const THD_svd *svd, int component, int other,
   double tolerance);
void THD_pls_reference_flags(const THD_svd *svd, double tolerance, int *flags);
double THD_pls_score_correlation(const THD_pls_design *d, int n,
   const int *rows, int k, const double *xs, const double *ys,
   int cell, int component, int *count);
double THD_pls_score_contrast(const THD_pls_design *d,
   const THD_pls_contrasts *contrast, int n, const int *rows, int k,
   const double *xs, int group, int column, int component, int *complete);
void THD_pls_aligned_cosines(const THD_pls_model *reference,
   const THD_pls_model *draw, const THD_pls_alignment *match,
   int component, double *u_cosine, double *v_cosine);

#endif
