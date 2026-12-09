#ifndef THD_CCA_H
#define THD_CCA_H
#include "thd_linalg.h"
#include <stddef.h>

#define THD_CCA_RANK_TOL 1.e-10

/* Classical CCA: center pooled rows, whiten retained block
   singular spaces, and return all k=min(rx,ry) canonical pairs. Inputs are
   borrowed float X[n][p], Y[n][q]; result owns all arrays. Means and SDs use
   training rows, sample covariance denominator n-1, no feature standardization.
   pca_x/y=0 keeps numerical rank, otherwise caps it (never pads missing rank).
   A cap splitting a tied PCA space is rejected; a zero-rank block also fails.
   rank_tol is relative within each centered block, finite in (0,1).

   Weights/loadings are row-major [p or q][k]. Scores from these weights have
   training sample variance one. Loadings correlate each original feature with
   its own block's score; constant features have NaN loadings and zero weights.
   Zero/tied correlations flag nonidentified individual directions; returned
   bases are descriptive only, with no inference/uncertainty implied. forced
   counts structural unit correlations from intersecting retained row spaces.
   Neither projection nor fitting removes nuisance or models repeated rows.
   Fit returns NULL with diagnostic on failure; free is NULL-safe. */
#define THD_CCA_ZERO 1
#define THD_CCA_TIED 2
#define THD_CCA_GAP_TOL 1.e-6
typedef struct {
   int n, p, q, k, rank_x, rank_y, rx, ry, pca_x, pca_y, forced;
   int residual, df; /* already-residualized double input; covariance denominator */
   double rank_tol;
   double *xmean, *ymean, *xsd, *ysd, *xweight, *yweight;
   double *xloading, *yloading, *rho;
   int *flags;
} THD_cca_model;
THD_cca_model *THD_cca_fit(const float *x, const float *y, int n, int p, int q,
   int pca_x, int pca_y, double rank_tol, char *err, int nerr);
void THD_cca_free(THD_cca_model *model);

/* Apply frozen training means/weights to finite new rows. Either block may be
   omitted; each supplied block needs its caller-owned double output [n][k].
   At least one block and n>=1 are required. No fitting or mutation occurs;
   return 1 on success, 0 with diagnostic on failure (partial output invalid).
   Inputs/outputs must not overlap each other or model storage. */
int THD_cca_project(const THD_cca_model *model, const float *x, const float *y,
   int n, double *xscore, double *yscore, char *err, int nerr);

/* C2 frozen training/new-row transforms (cca_heldout_reference_v1).
   Borrow finite row-major float X[n][p], Y[n][q], optional Z[n][nz]. nz=0
   requires Z=NULL. Ordinary/common-nuisance only, not M8d role designs.
   Fit receives TRAINING ROWS ONLY: caller supplies grouped partitions and a
   prespecified feature/nuisance column order and PCA caps. No split generation,
   tuning, identity binding, evaluation metric or inference is implied here.

   Save training means, centered unit-norm nuisance scales (constant scale=1),
   coefficients for D=[1/sqrt(n),(Z-zmean)/zscale], and its row-space projector.
   Residualize centered features using the SVD pseudoinverse, zero columns whose
   residual norm <= rank_tol * centered norm, and freeze residual PCA/CCA state.
   Covariance df=n-rank(D)>=2 (n-1 without Z); no feature standardization.
   Rank/PCA/sign/tie policies match THD_cca_fit. Model means are zero residual
   offsets, NOT raw means; use ONLY THD_cca_train_project with this object.

   Result owns every array; read as immutable, free is NULL-safe, NULL on failure.
   No training input or row basis is retained. Each dense array/workspace is
   limited to 256 MiB; no voxel-square covariance is constructed. SVD temporary
   factors use O(n*(p+q)+min(n,p)^2+min(n,q)^2) storage during fitting. */
typedef struct {
   int p, nsingular, retained;
   double *mean;       /* [p] original training feature means */
   double *beta;       /* [nz+1][p], zero for ordinary fits */
   double *singular;   /* [min(n,p)] training residual singular values */
   double *pca;        /* [p][retained] retained right singular vectors */
   unsigned char *excluded; /* [p], frozen constant/explained features */
} THD_cca_transform;
typedef struct {
   int n, nz, nuisance_rank, df;
   double *zmean, *zscale; /* [nz], NULL without nuisance */
   double *design_projector; /* [nz+1][nz+1], onto training design row space */
   THD_cca_transform x, y;
   THD_cca_model *model;
} THD_cca_train;
THD_cca_train *THD_cca_train_fit(const float *x, const float *y, const float *z,
   int n, int p, int q, int nz, int pca_x, int pca_y, double rank_tol,
   char *err, int nerr);
void THD_cca_train_free(THD_cca_train *fit);
#define THD_CCA_BLOCK_X 0
#define THD_CCA_BLOCK_Y 1
/* Project ONE finite block value[n][p], plus Z[n][nz] when trained with Z.
   Caller supplies actual column counts p/nz in unchanged training order; numeric
   code checks counts, not semantic labels. Output scores[n][k] is caller-owned.
   Reject missing/unexpected Z, schema sizes, or any normalized new design row
   outside the training row space by rank_tol*max(1,row_norm). Constant/duplicate
   training Z therefore requires consistent new values. Estimable extrapolation
   is permitted. Apply frozen exclusions even if new features vary; no refitting
   or held-out centering. Inputs/outputs/model storage must not overlap.
   Returns 1 on success, 0 with diagnostic (partial output invalid). All scratch
   is local; concurrent projections through one immutable fit are supported. */
int THD_cca_train_project(const THD_cca_train *fit, int block, const float *value,
   int n, int p, const float *z, int nz, double *scores, char *err, int nerr);

/* M9a fixed-penalty ridge CCA, m9a_ridge_nested_reference_v1. This distinct
   owned type cannot be passed to classical inference. Inputs/PCA/nuisance and
   covariance df follow THD_cca_train_fit. On each retained support use
   S=R'R/df, tau=trace(S)/retained_rank, lambda=alpha*tau, alpha>=0 finite.
   Weights have unit PENALIZED covariance norm, not unit raw score variance.
   objective_roots are singular values of penalized-whitened cross covariance;
   training_correlations are actual Pearson score correlations. Keep them distinct.
   Flags use THD_CCA_ZERO/TIED on roots/identifiability_scale, where the scale is
   the product of the maximum shrinkage factors of the two retained blocks.
   support_intersection is the unregularized support intersection, not forced
   unit ridge roots. No tuning, grouped evaluation, inference or serialization.

   All arrays owned; read as immutable. x/yweight and loadings are [p/q][k];
   loadings correlate residual features with their own raw training scores.
   x/yscore_sd are raw covariance SDs (divisor df). No training rows retained.
   Dense-array bounds, NULL/diagnostic failure and NULL-safe free follow C2. */
typedef struct {
   int n, p, q, k, nz, nuisance_rank, df, rank_x, rank_y, px, py, support_intersection;
   double rank_tol, alpha_x, alpha_y, tau_x, tau_y, lambda_x, lambda_y, identifiability_scale;
   THD_cca_transform x, y;
   double *zmean, *zscale, *design_projector;
   double *xsd, *ysd, *xweight, *yweight, *xloading, *yloading;
   double *objective_roots, *training_correlations, *xscore_sd, *yscore_sd;
   int *flags;
} THD_cca_ridge;
THD_cca_ridge *THD_cca_ridge_fit(const float *x, const float *y, const float *z,
   int n, int p, int q, int nz, int px, int py, double alpha_x, double alpha_y,
   double rank_tol, char *err, int nerr);
void THD_cca_ridge_free(THD_cca_ridge *fit);
/* Same row-local, single-block shape/estimability/ownership contract as C2.
   Borrow fit/value/Z; caller owns scores[n][k]. No mutation or refit, local
   scratch only; return 0 with diagnostic (partial output invalid) on failure. */
int THD_cca_ridge_project(const THD_cca_ridge *fit, int block, const float *value,
   int n, int p, const float *z, int nz, double *scores, char *err, int nerr);

/* C2 signed foldwise Pearson metrics of frozen scores [n][fit->model->k].
   Outputs [modes] are caller-owned; inputs/outputs must not overlap. Training
   zero/tied modes, missing ordinals, <3 rows/<2 units and constant scores are
   NaN with explicit bits below. A unit training root alone is not a failure.
   Center only inside the scalar metric; never mutate or realign scores.
   Returns 0 for invalid/nonfinite inputs, 1 including defined/undefined metrics.
   No inference, cross-fold mode matching, or X-to-Y prediction is implied. */
#define THD_CCA_EVAL_MISSING 1
#define THD_CCA_EVAL_ZERO 2
#define THD_CCA_EVAL_TIED 4
#define THD_CCA_EVAL_SMALL 8
#define THD_CCA_EVAL_CONSTANT 16
#define THD_CCA_EVAL_FAILED 32 /* grouped layer: fit/projection failed */
int THD_cca_score_metrics(const THD_cca_train *fit, const double *xs, const double *ys,
   int n, int test_units, int modes, double *values, int *flags, char *err, int nerr);
/* Equal-fold mean of values[nfold][modes], only with COMPLETE finite coverage.
   NaNs contribute no coverage and force a NaN mean; never drop a planned fold.
   Reject infinities/out-of-range correlations. Caller owns mean/count[modes].
   No allocations; return 0 on invalid input (partial output invalid). */
int THD_cca_score_aggregate(const double *values, int nfold, int modes,
   double *mean, int *count, char *err, int nerr);

/* M9a signed score metrics use the ridge fit's scale-adjusted identification
   flags and raw projected scores. Same shapes, flags and failures as C2. */
int THD_cca_ridge_metrics(const THD_cca_ridge *fit, const double *xs, const double *ys,
   int n, int test_units, int modes, double *values, int *flags, char *err, int nerr);
#define THD_CCA_RIDGE_SELECTION_TOL 1e-12
/* Candidate-major leading-mode correlations [ncandidate][nfold]. Require all
   folds finite; NaNs retain incomplete coverage and make the mean NaN. Select
   the FIRST declared candidate within absolute 1e-12 of the greatest signed
   mean. selected=-1 is successful all-ineligible selection, with no fallback.
   Caller owns mean/count[ncandidate] and selected; inputs/outputs disjoint.
   No allocation or fitting. Return 0 for invalid dimensions/values. */
int THD_cca_ridge_select(const double *values, int ncandidate, int nfold,
   double *mean, int *count, int *selected, char *err, int nerr);

/* Unrestricted sequential CCA, with the same fitting/PCA arguments as above.
   Caller guarantees independent exchangeable rows; no nuisance or blocks.
   rows[nperm][n] permutes Y, destination-to-source, zero-based; first is identity.
   Every row map is validated as a bijection. is_exact certifies that the caller
   supplied the exhaustive group; otherwise nperm>=2 includes B random + identity.
   Results own statistics[nperm][k] and other arrays[k]. count=-1 and NaN denote
   undefined tests, never discarded arrangements. Flags describe tail tests,
   separately from the unchanged fitted direction flags. A tied cut is undefined;
   a missing predecessor also makes later closed tests undefined. A structural
   or near-unit observed correlation makes the entire inferential family undefined.
   Failed fits/rank/SVD/allocation abort with NULL; free is NULL-safe.
   Memory is O(n*(rx+ry)+nperm*k+rx*rx+ry*ry), not voxel-square. */
#define THD_CCA_TEST_TIED_CUT 1
#define THD_CCA_TEST_UNIT 2
#define THD_CCA_TEST_CLOSURE 4
#define THD_CCA_TEST_LIMIT ((size_t)256*1024*1024)
typedef struct {
   int k, nperm, is_exact, rx, ry;
   double *rho, *statistics, *p, *p_fwer;
   int *mode_flags, *test_flags, *count;
} THD_cca_null;
THD_cca_null *THD_cca_permutation_test(const float *x, const float *y,
   int n, int p, int q, int pca_x, int pca_y, double rank_tol,
   int nperm, const int *rows, int is_exact, char *err, int nerr);
void THD_cca_null_free(THD_cca_null *result);

/* Common-nuisance partial CCA for independent observations. All inputs are
   borrowed row-major floats: X[n][p], Y[n][q], Z[n][nz], nz>=1. An intercept
   is always removed. Center/unit-normalize nonconstant Z columns, determine
   rank at rank_tol, then form Q[n][d], d=n-rank([1,Z]) >=2. Duplicate/constant
   nuisance columns do not consume extra df. The owned double x[d][p],y[d][q]
   are Q'X,Q'Y, never recentered. Numerically explained columns (residual norm
   <= rank_tol * original centered norm) are zeroed before residual PCA.
   model uses residual coordinates, covariance denominator d and capacity d;
   do not pass it to THD_cca_project. New-row nuisance transforms require a
   separate THD_cca_train_fit; this permutation object cannot project new rows.
   Returned object owns model and all arrays; NULL on failure, free NULL-safe.
   Dense basis storage is capped at 256 MiB; no voxel-by-voxel matrix is built. */
typedef struct {
   int n, nz, nuisance_rank, d;
   double *basis, *x, *y;
   THD_cca_model *model;
} THD_cca_partial;
THD_cca_partial *THD_cca_partial_fit(const float *x, const float *y, const float *z,
   int n, int p, int q, int nz, int pca_x, int pca_y, double rank_tol,
   char *err, int nerr);
void THD_cca_partial_free(THD_cca_partial *fit);
/* Original-row residual scores Q*(Q'X*weights), outputs owned by caller [n][k].
   Requires both arrays, disjoint from one another and fit storage; no new rows
   or refitting. Returns 0 on invalid input/allocation failure. */
int THD_cca_partial_scores(const THD_cca_partial *fit, double *xs, double *ys,
   char *err, int nerr);
/* Maps index d residual coordinates (NOT subject rows); otherwise the same
   identity, counting, degeneracy and failure contracts as the full CCA test.
   Exchangeability must hold in this basis; independent Gaussian errors are
   sufficient. General independent non-Gaussian errors need not remain
   exchangeable under rotation. Restricted blocks are not supported. */
THD_cca_null *THD_cca_partial_test(const THD_cca_partial *fit, int nperm,
   const int *rows, int is_exact, char *err, int nerr);

/* C1 separate-space classical fit (c1_separate_nuisance_reference_v1).
   Borrow finite row-major float X[n][p], Y[n][q], Zx[n][nzx], Zy[n][nzy].
   Each nz>=0; nz=0 requires NULL and means intercept-only on that side.
   Independently normalize D=[1/sqrt(n), centered unit-norm Z] and retain its
   SVD rank at rank_tol. Constants/duplicates consume no extra dimension.
   Q is the Householder complement of retained D, d=n-rank(D)>=2. Coordinates
   are Q' centered(input), with numerically explained columns zeroed as in
   partial CCA. Fit Ux' Qx' Qy Uy after separate rank/PCA truncation; never
   pair, pad or truncate residual rows. Rank/PCA/sign/flag policies are the
   classical policies above. Each side's weights use its own sqrt(d), SDs use
   d, and loadings correlate original-row residual features with own scores.
   The ambient union dimension is rank([Qx,Qy]); forced is the lower bound
   max(0,rx+ry-union_dimension), not a bound using min(dx,dy).

   Result owns all arrays; treat as immutable. NULL plus diagnostic on failure;
   free is NULL-safe. Each dense allocation/workspace is bounded to 256 MiB;
   retained bases/coordinates cost O(n*(dx+dy)+dx*p+dy*q). No voxel-square
   covariance. This distinct type has no new-row projection, ridge,
   restricted-design or serialization API. Existing APIs are unchanged. */
#define THD_CCA_SEPARATE_BASIS "normalized_design_svd_householder_v1"
typedef struct {
   int p, nz, nuisance_rank, d, rank, retained, pca;
   double *basis;       /* [n][d], Householder complement, algorithm v1 */
   double *coordinates; /* [d][p], owned residual coordinates */
   double *sd;          /* [p], norm(coordinates column)/sqrt(d) */
   double *weight, *loading; /* [p][k]; explained features: zero/NaN */
} THD_cca_separate_block;
typedef struct {
   int n, k, union_dimension, forced;
   double rank_tol;
   THD_cca_separate_block x, y;
   double *rho; /* [k], descending canonical correlations */
   int *flags;  /* [k], THD_CCA_ZERO / THD_CCA_TIED */
} THD_cca_separate;
THD_cca_separate *THD_cca_separate_fit(const float *x, const float *y,
   const float *zx, const float *zy, int n, int p, int q, int nzx, int nzy,
   int pca_x, int pca_y, double rank_tol, char *err, int nerr);
void THD_cca_separate_free(THD_cca_separate *fit);
/* Original-row scores Qx*Cx*A and Qy*Cy*B; self-crossproducts dx*I and dy*I.
   Both caller-owned [n][k] outputs are required and must be disjoint from each
   other and fit storage. No input is borrowed after fitting, no refitting or
   mutation; scratch is local so concurrent calls on one fit are supported.
   Return 1 on success, 0 with diagnostic on invalid input/allocation failure
   (both outputs invalid on failure). */
int THD_cca_separate_scores(const THD_cca_separate *fit, double *xs, double *ys,
   char *err, int nerr);

/* C1 candidate sequential inference API: calibration is still required before
   scientific/CLI enablement. Borrow an unmodified THD_cca_separate_fit result
   and integer maps [nperm][fit->x.d], destination-to-source on X residual
   coordinates ONLY; Y is fixed. Identity must be first. Monte Carlo requires
   nperm>=2 and allows duplicates; exact requires every dx! distinct map once,
   with dx!<=100000. Subject rows/common-nuisance maps are different contracts.
   Complete coefficients in each retained PCA support, QR each tail without
   recentering, and evaluate (P Ux)' Qx' Qy Uy. Never pair/truncate coordinates
   or whiten Qx'Qy Uy. Same log-Wilks/count/zero/tied/unit/closure rules as above.
   Each dense array, map input and statistics output is bounded to 256 MiB.
   Returns owned THD_cca_null, freed with THD_cca_null_free; NULL on any invalid
   configuration, allocation, rank or SVD failure (no dropped/redrawn maps).
   Does not mutate/borrow fit or maps after return, and has no RNG/global scratch.
   Fixed-design independent Gaussian block errors justify the global-null
   action; later-mode assumptions and fresh null/FWER calibration remain gates.
   Restricted designs, ridge and adaptive nuisance/PCA selection are unsupported. */
THD_cca_null *THD_cca_separate_test(const THD_cca_separate *fit, int nperm,
   const int *rows, int is_exact, char *err, int nerr);

/* Equal-size whole-cluster CCA, in canonical (cluster, member-role) row order.
   X[G*m][p], Y[G*m][q] are finite floats. nc=0 means ordinary centered CCA:
   C and dropped must be NULL and ndropped=0. Otherwise C[G][nc] is double,
   starts with ones, and specifies role-saturated nuisance D=C kron I_m.
   Non-intercept C columns are centered/unit-normalized; redundant columns fail.
   Require G-nc>=2. dropped[ndropped=nc] selects distinct complete clusters
   with full-rank C rows; NULL/0 uses a deterministic greedy design-only scan.
   No within-cluster, unequal-size, nested or arbitrary row-nuisance support.

   Theil Q=A kron I_m uses the principal SPD inverse square root; residual
   coordinates have dimension (G-nc)*m and are NOT recentered. This preserves
   identical independent Gaussian cluster-error vectors, with arbitrary common
   within-cluster covariance. It does not establish general non-Gaussian or
   sequential partial-null validity. See the M8d plan/calibration scope.
   All inputs are copied or transformed; result owns its arrays. model aliases
   partial->model when partial!=NULL. Treat the returned structure as immutable.
   Each dense basis/workspace and the mapping input is limited to 256 MiB.
   NULL on failure, free is NULL-safe; failed fits/arrangements are never dropped. */
typedef struct {
   int clusters, members, nc, effective_clusters;
   double *design; /* normalized C, or NULL for ordinary fits */
   int *dropped, *retained; /* original cluster indices, not individual roles */
   float *x, *y; /* owned ordinary data; NULL for residual-coordinate fits */
   THD_cca_partial *partial;
   THD_cca_model *model;
} THD_cca_cluster;
THD_cca_cluster *THD_cca_cluster_fit(const float *x, const float *y, const double *c,
   int clusters, int members, int p, int q, int nc, const int *dropped, int ndropped,
   int pca_x, int pca_y, double rank_tol, char *err, int nerr);
void THD_cca_cluster_free(THD_cca_cluster *fit);
/* Training scores in original canonical row order; caller owns [G*m][k]. */
int THD_cca_cluster_scores(const THD_cca_cluster *fit, double *xs, double *ys,
   char *err, int nerr);
/* Full row maps [nperm][effective_clusters*members], destination-to-source.
   Enforce whole-cluster bijections, fixed roles and identity first. Exact sets
   must contain ALL h! distinct arrangements (cap 200000); Monte Carlo allows
   duplicates and includes identity (nperm=B+1>=2). Result uses the unchanged
   tail/count/undefined conventions. No permutation RNG or CLI is added here. */
THD_cca_null *THD_cca_cluster_test(const THD_cca_cluster *fit, int nperm,
   const int *rows, int is_exact, char *err, int nerr);

#endif
