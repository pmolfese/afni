/* Whole-mask classical CCA frontend. Numerical fitting and inference live in
   thd_cca; validated volume/table/output helpers are shared with 3dPLS. */
#include "thd_cca_io.h"
#include "thd_multivar_io.h"
#include "thd_datatable.h"
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <ctype.h>
#define PROGRAM "3dCCA"
#define CCA_VERSION "M9a"
/* Preserve the established classical output/replay schema marker. */
#define CCA_CLASSICAL_VERSION "C2"
static char *options[] = {"-help",
                          "-h",
                          "-ver",
                          "-behav",
                          "-mask",
                          "-prefix",
                          "-dataTable",
                          "-dataTableFile",
                          "-rank_tol",
                          "-cca_pca_x",
                          "-cca_pca_y",
                          "-nuisance",
                          "-nuisance_x", "-nuisance_y",
                          "-eval_unit", "-eval_fold", "-eval_order", "-eval_fixed",
                          "-eval_modes", "-eval_load", "-ridge_plan", "-ridge_load",
                          "-cluster", "-cluster_order", "-member_role", "-role_order", "-row_id",
                          "-cluster_nuisance", "-cluster_intercepts", "-cluster_drop",
                          "-permute",
                          "-permute_exact",
                          "-permute_seed",
                          "-permute_save",
                          "-permute_load",
                          "-permute_test",
                          "-method",
                          "-mode",
                          NULL};

/* Explain the supported design, residual-coordinate inference and undefined tests. */
static void help(void)
{
   printf(
       "3dCCA: classical and ridge canonical correlation analysis ~1~\n"
       "\n"
       "Find paired brain/behavior scores with maximal sample correlation across\n"
       "observations. Classical fits are descriptive unless -permute_test is requested.\n"
       "For grouped held-out evaluation see Example 5; for nested ridge see Example 6.\n"
       "\n"
       "QUICK START ~1~\n"
       "  3dCCA -behav Memory,RT -cca_pca_x 10 \\\n"
       "        -dataTableFile behavior.txt -mask group_mask.nii.gz \\\n"
       "        -prefix association.nii.gz\n"
       "\n"
       "INPUT AND OUTPUT OPTIONS ~1~\n"
       "  -behav COL1,COL2,...\n"
       "    Required ordered numeric table columns forming the behavior block Y.\n"
       "    Masked image values form X. Column names match case-insensitively; labels exactly.\n"
       "  -dataTableFile FILE / -dataTable ...\n"
       "    Supply exactly one whitespace-delimited table, from a file or inline.\n"
       "    Required columns: Subj and InputFile, plus the selected behavior/nuisance\n"
       "    columns. Each row selects one image volume; use dataset[brick] selectors.\n"
       "    Optional Group/Condition labels are metadata, not adjustments or group tests.\n"
       "    Missing labels default to All. Complete subject-condition profiles and\n"
       "    at least two subjects per group are required. Independent single rows,\n"
       "    one Group and one Condition are required for unrestricted inference or pooled -nuisance.\n"
       "    Cluster and -eval_* paths instead use their own grouped designs below.\n"
       "    See WORKED EXAMPLES for complete tables and commands. No missing-value\n"
       "    imputation is performed.\n"
       "  -mask DSET\n"
       "    Required nonempty, finite, single-volume mask. Nonzero voxels are included.\n"
       "    All inputs and mask must share the same volume grid/affine. No resampling,\n"
       "    automatic masking or surface input is performed.\n"
       "  -prefix PREFIX\n"
       "    Required output prefix; .nii or .nii.gz selects NIfTI output, otherwise\n"
       "    AFNI HEAD/BRIK. Existing outputs are never overwritten.\n"
       "  -permute B / -permute_exact\n"
       "    B positive random draws plus identity, or exhaustive enumeration.\n"
       "    Requires -permute_save FILE. Exact enumeration is capped at 200000\n"
       "    arrangements; mapping storage is capped at 256 MiB. A small group may\n"
       "    be enumerated automatically when the requested draw budget reaches it.\n"
       "  -permute_seed S\n"
       "    Nonnegative integer; default 1. Only with generated -permute draws.\n"
       "  -permute_save FILE / -permute_load FILE\n"
       "    Save or replay verified mappings. Replay supplies the recorded seed/count;\n"
       "    do not also specify generation options. Legacy 3dPLS mapping identifiers\n"
       "    are retained, so previously exported CCA maps can be replayed unchanged.\n"
       "  -permute_test\n"
       "    Compute the sequential CCA tests described below. Without this option,\n"
       "    generating/replaying mappings does not request inference.\n"
       "  -help / -h / -ver\n"
       "    Show help or implementation/AFNI versions.\n"
       "\n"
       "MIGRATING FROM 3dPLS ~1~\n"
       "  Replace the executable name with 3dCCA. The old -method cca -mode behavior\n"
       "  selectors are accepted but optional. Other methods/modes are rejected.\n"
       "  Existing .cca output suffixes, rank/degeneracy policies and replay formats\n"
       "  are preserved. Use 3dPLS for PLS correlation or PLS regression.\n"
       "\n"
       "------------------------------------------------------------------------\n"
       "FITTING AND INFERENCE ~1~\n"
       "------------------------------------------------------------------------\n"
       "\n"
       "CCA finds paired brain/behavior scores with maximal sample correlation.\n"
       "Use -behav COL,..., -mask DSET, a data table and -prefix as above. Unlike\n"
       "PLSC, CCA whitens each block before finding paired directions. All rows\n"
       "receive equal weight and are centered together; Group/Condition labels do\n"
       "not adjust the fit or test group differences. Repeated rows remain dependent.\n"
       "\n"
       "  -cca_pca_x K / -cca_pca_y K ~2~\n"
       "    Optional positive integer limits for brain/behavior PCA dimensions.\n"
       "    Default: all numerical rank in each block, capped at nrows-1. A request\n"
       "    above available rank keeps only that rank; requested/retained ranks are\n"
       "    recorded. PCA uses centered, unscaled training features: measurement\n"
       "    units affect a truncated PCA fit. A cap splitting a tied PCA subspace\n"
       "    (relative singular gap <=1e-6) is an error; retain the entire tied space.\n"
       "\n"
       "  -nuisance COL1,COL2,... (CCA only) ~2~\n"
       "    Partial CCA: remove the same numeric table columns from brain and behavior,\n"
       "    with an intercept always included. Requires one independent row per subject,\n"
       "    one Group and one Condition, even for fitting without inference.\n"
       "    Constants/duplicates do not consume extra nuisance rank. Nonconstant columns\n"
       "    are centered and unit-normalized before rank determination. Write d = nrows\n"
       "    minus nuisance rank INCLUDING intercept. Fitting/PCA uses d-dimensional\n"
       "    Huh-Jhun residual coordinates without centering them again. Covariance and\n"
       "    score normalization use denominator d; retained ranks are capped at d.\n"
       "    Columns with residual norm <= rank_tol * original centered norm are treated\n"
       "    as explained by nuisance: zero weights, undefined loadings. A zero residual\n"
       "    block or fewer than two residual dimensions is an error.\n"
       "    Scores are residual scores in original input-row order; loadings correlate\n"
       "    residualized features with those scores. JSON means are zero coordinate\n"
       "    offsets, not a reusable held-out nuisance model. PCA uses residual features.\n"
       "    The structural-unit count becomes max(0,rank_X+rank_Y-d). All other zero,\n"
       "    tied-cut and undefined-closure rules below are unchanged.\n"
       "    Permutations shuffle d residual coordinates, NEVER residualized subject rows.\n"
       "    Index files bind the nuisance columns/values, row labels, rank tolerance and\n"
       "    full residual basis. Subject-row index files are incompatible; a changed\n"
       "    basis (including across numerical builds) is rejected, not silently reused.\n"
       "    Even constant-only nuisance columns select this residual-coordinate test.\n"
       "    Independent Gaussian errors support exchangeability in this rotated basis;\n"
       "    arbitrary non-Gaussian errors need not. No family/repeated-row blocks\n"
       "    or CCA bootstrap intervals. Held-out projection\n"
       "    uses the separate -eval_* path, with training-only nuisance transforms.\n"
       "\n"
       "  -nuisance_x COL1,COL2,... / -nuisance_y COL1,COL2,... ~2~\n"
       "    C1 descriptive part/bipartial CCA: adjust imaging X and behavior Y with\n"
       "    separate numeric designs. Either option selects this path; an omitted\n"
       "    side has only an intercept. Each supplied design also includes an\n"
       "    intercept. Constants/duplicates consume only their effective rank.\n"
       "    Do not combine with -nuisance. Require one Group, one Condition and one\n"
       "    independent row per subject. Cluster, -eval_* and ridge combinations\n"
       "    are not supported. -permute_test is DISABLED pending validation and\n"
       "    calibration, even when the two supplied designs are identical.\n"
       "    Fit each residual space separately (dx/dy >= 2), with PCA after nuisance\n"
       "    removal; solve using Ux' Qx' Qy Uy. Never pair, pad or truncate residual\n"
       "    rows to equalize dimensions. Scores return to original input-row order.\n"
       "    Score Grams are dx*I and dy*I; XX/YY covariance denominators are dx/dy,\n"
       "    and XY uses sqrt(dx*dy). Loadings correlate each residualized feature\n"
       "    with its own scores. Explained features have zero weights/NaN loadings.\n"
       "    Standard .cca* maps/tables are written; JSON records both nuisance\n"
       "    ranks, dimensions, columns, union dimension and separate denominators.\n"
       "    The structural unit-root lower bound uses max(0,retained_x+retained_y\n"
       "    -rank([Qx,Qy])), not the smaller residual dimension.\n"
       "    These are in-sample transforms, not held-out projection parameters.\n"
       "    Optional -permute/-permute_exact with -permute_save writes DESCRIPTIVE\n"
       "    candidate mappings of X residual coordinates, keeping Y fixed. No null\n"
       "    statistics or p-values are calculated. -permute_load verifies the new\n"
       "    3dCCA_SEPARATE_RESIDUAL v1 stream against both designs, full bases, row/\n"
       "    feature identities, ranks, PCA and tolerances. Old subject/common/cluster\n"
       "    streams are incompatible. A changed basis across builds rejects replay.\n"
       "    Image/behavior contents are not checksummed. Replay verifies mapping\n"
       "    provenance, not an archived fit or permission to perform inference.\n"
       "    Example: 3dCCA -behav Memory,RT -nuisance_x Age,Motion -nuisance_y Age \\\n"
       "      -mask mask.nii.gz -dataTableFile subjects.txt -prefix separate.nii.gz\n"
       "\n"
       "  -rank_tol TOL (CCA meaning) ~2~\n"
       "    Default 1e-10. Retain singular values > TOL times the largest value in\n"
       "    EACH centered block. Zero-rank blocks fail. Constant features remain in\n"
       "    the output with zero weights and undefined structure loadings. CCA does\n"
       "    not accept -normalization; sample covariance uses denominator nrows-1\n"
       "    without nuisance, residual dimension d with -nuisance, or separate\n"
       "    dx/dy denominators with -nuisance_x/-nuisance_y as described above.\n"
       "\n"
       "  Degeneracy and interpretation ~2~\n"
       "    Retain min(rank_X,rank_Y) canonical pairs, even at zero correlation.\n"
       "    Scores have unit variance under the stated covariance denominator. Original-feature\n"
       "    weights generate scores; structure loadings correlate each input feature\n"
       "    with its OWN block's score. Both blocks share a sign chosen from the first\n"
       "    largest-magnitude brain weight. This sign does not resolve tied directions.\n"
       "    Mode flags: 1=correlation <= rank_tol; 2=another correlation is within\n"
       "    absolute 1e-6; flags add. Zero/tied pairs have nonidentified individual\n"
       "    directions. Their returned basis is descriptive, not an uncertainty result.\n"
       "    Without nuisance, if ranks sum above nrows-1, their subspaces must intersect:\n"
       "    at least rank_X+rank_Y-(nrows-1) correlations are structurally one. This\n"
       "    count is reported with a warning; high training correlation is not evidence\n"
       "    of generalization. Consider prespecified dimension limits on BOTH blocks.\n"
       "\n"
       "  CCA outputs ~2~\n"
       "    PREFIX.cca.1D                component canonical_correlation mode_flags\n"
       "    PREFIX.cca_scores.1D         row X1...Xk Y1...Yk (input row order)\n"
       "    PREFIX.cca_y.1D              behavior_index component weight loading valid\n"
       "    PREFIX.cca_weight            Float original-feature brain weights per pair.\n"
       "    PREFIX.cca_loading           Float brain structure correlations per pair.\n"
       "    PREFIX.cca_loading_valid     1=defined structure correlation, 0=undefined.\n"
       "    PREFIX.cca_mask              Input analysis mask, including constant voxels.\n"
       "    PREFIX.cca.json              Training means/SDs, weights/loadings, ranks,\n"
       "                                PCA requests, mode flags and row provenance.\n"
       "    Arrays in JSON use original feature order, then component; behavior order\n"
       "    follows -behav. Undefined loadings are null in JSON, NaN in text, and zero\n"
       "    in maps with validity=0. A validity value of 1 does not identify a tied mode.\n"
       "    Maps preserve input geometry and carry no statistical intent. Fitting is\n"
       "    descriptive unless -permute_test is requested (see below). Bootstrap,\n"
       "    contrasts, split-half, -cv_fold and regression options are rejected.\n"
       "    Grouped held-out evaluation uses the separate -eval_* path below.\n"
       "    No CCA intervals or BSRs are provided.\n"
       "\n"
       "  Unrestricted sequential inference: -permute_test ~2~\n"
       "    Requires independent exchangeable rows: one row per subject, one Group and\n"
       "    one Condition. Multiple groups, repeated observations, separate nuisance\n"
       "    designs and restricted exchangeability need the separate scope below. Choose dimension limits\n"
       "    before examining association/p-values; data-driven tuning is not tested.\n"
       "    Index generation/replay syntax:\n"
       "      -permute_test -permute B -permute_save indices.txt [-permute_seed S]\n"
       "      -permute_test -permute_exact -permute_save indices.txt\n"
       "      -permute_test -permute_load indices.txt\n"
       "    Without -permute_test, these options save/replay mappings only. Existing\n"
       "    memory/exact-enumeration limits apply. Y rows move; both blocks retain their\n"
       "    full selected dimensions, including the larger block's null-space complement.\n"
       "\n"
       "    H_k tests whether population canonical correlations k..K are all zero.\n"
       "    Each step removes earlier canonical variates and refits the remaining\n"
       "    completed spaces under permutation, following PermCCA. The statistic is\n"
       "    -sum(log(1-rho_j^2)). Inclusive upper-tail counts divided by all arrangements\n"
       "    give raw p-values. B random draws plus identity give B+1 arrangements;\n"
       "    exact enumeration adds no extra identity. The reported p_fwer is the\n"
       "    cumulative maximum of raw p-values across H_1..H_k (closed testing).\n"
       "    Use p_fwer for the ordered family, not uncorrected tests or voxel weights.\n"
       "    The null requires independence of the remaining blocks: zero correlation\n"
       "    alone is insufficient for arbitrary nonlinear/non-Gaussian dependence.\n"
       "    Calibration covers Gaussian partial nulls and independent global nulls,\n"
       "    not every distribution or dimension.\n"
       "\n"
       "    Direction flags above remain unchanged. The first joint tail is valid for\n"
       "    tied modes, but a later test splitting an observed tied cluster is undefined\n"
       "    (absolute adjacent gap <=1e-6). Later raw tests may exist; their closed tests\n"
       "    are undefined if an earlier required test is missing. Numerically zero\n"
       "    observed tails have statistic zero and p=1. Structural unit correlations,\n"
       "    or observed rho >=1-1e-6, make all inferential results undefined. No modes\n"
       "    or failed permutations are dropped/redrawn. Permuted unit correlations\n"
       "    count in the upper tail with infinite statistic. Numerical failures abort.\n"
       "\n"
       "    Adds PREFIX.cca_inference.1D: hypothesis, rho, log_Wilks, count, raw p,\n"
       "      p_fwer, raw_valid, closed_valid, test_flags. Undefined p/statistic values\n"
       "      are NaN (JSON null); undefined counts are -1. Test flags add: 1=tied cut,\n"
       "      2=structural/near-unit observed root, 4=earlier undefined test blocks closure.\n"
       "    Adds PREFIX.cca_permutation.1D: arrangement and every tested tail statistic.\n"
       "    PREFIX.cca.json records the hypothesis family, counts, p-values and flags.\n"
       "    These are association tests, not group comparisons or voxelwise significance.\n"
       "\n"
       "  Equal-size clusters: restricted inference (M8d) ~2~\n"
       "    -cluster COLUMN -cluster_order L1,L2,...\n"
       "    -member_role COLUMN -role_order R1,R2,... -row_id COLUMN\n"
       "    Supply all five options together, including for a descriptive cluster fit.\n"
       "    Declare independent, equal-size clusters with identical ordered member roles.\n"
       "    Exactly one row per (cluster,role) pair and unique nonempty row IDs are\n"
       "    required. Orders are explicit, not inferred from first appearance. Labels\n"
       "    containing spaces may be quoted as a single comma-list argument; commas\n"
       "    cannot be part of a list label. Row IDs may differ from Subj: repeated Subj\n"
       "    rows must stay in one cluster. Multiple Group levels are rejected. Condition\n"
       "    must be constant/absent unless it is the declared member-role column.\n"
       "    Both blocks are aligned together; scores return to the original table order.\n"
       "    Ordinary cluster fits still use global centering and denominator nrows-1.\n"
       "    Permutations move whole clusters in Y while preserving member roles.\n"
       "\n"
       "    -cluster_intercepts\n"
       "      Remove role-specific intercepts using the Theil construction below.\n"
       "    -cluster_nuisance COL1,COL2,...\n"
       "      Include role-specific intercepts AND role-specific slopes for these\n"
       "      cluster-level covariates. Values must be finite doubles and constant\n"
       "      within each cluster. Do not combine with -cluster_intercepts or -nuisance.\n"
       "      This defines D=C kron I_m, where C includes an intercept, m is cluster\n"
       "      size and r is the number of C columns including intercept. Redundant C\n"
       "      columns fail; this scope does not accept arbitrary row-varying nuisance.\n"
       "    -cluster_drop L1,L2,...\n"
       "      Optional complete-cluster labels specifying the Theil selector. Requires\n"
       "      cluster nuisance and exactly r distinct labels with full-rank C rows.\n"
       "      Default: greedy full-rank selection from declared cluster order, using\n"
       "      C alone. Decide the selector before examining outcomes: another valid\n"
       "      selector can change p-values. Dropped labels define residual coordinates;\n"
       "      those observations are NOT deleted from the analysis.\n"
       "\n"
       "    With cluster nuisance, require G-r >= 2. Theil Q=A kron I_m creates\n"
       "    (G-r)*m residual coordinates without recentering; their count is the\n"
       "    covariance denominator. Residual PCA and explained-feature policies apply.\n"
       "    Permutations move G-r WHOLE RESIDUAL CLUSTERS, not original subject rows.\n"
       "    Use the existing -permute/-permute_exact/-permute_seed/-permute_save/\n"
       "    -permute_load controls. Inference still requires -permute_test. Exact groups\n"
       "    have G! arrangements without nuisance, or (G-r)! with nuisance.\n"
       "    All sequential, undefined-mode and closure policies remain unchanged.\n"
       "\n"
       "    Assumptions: ordinary tests require identically distributed independent\n"
       "    cluster vectors. Within-cluster dependence and unequal role variances are\n"
       "    allowed. The sequential null concerns the remaining X/Y cluster vectors,\n"
       "    including cross-role associations, not just same-row correlations. Nuisance\n"
       "    inference assumes iid Gaussian cluster-error vectors with common covariance.\n"
       "    The frozen calibration covers a limited set of Gaussian ordinary/partial\n"
       "    nulls, residual PCA global nulls and an ordinary t5 global null. Observed\n"
       "    false-positive rates were 4.4%%-6.4%%; passing its prespecified inflation\n"
       "    screen does not establish universal FWER control. Unequal clusters, arbitrary\n"
       "    nested families, within-cluster shuffles and separate X/Y nuisance are NOT\n"
       "    supported. These options do not establish that your clusters are independent.\n"
       "\n"
       "    Cluster outputs add PREFIX.cca_rows.1D, linking score rows to Sample/Subj,\n"
       "    Cluster/Role, canonical row, resolved InputFile and zero-based Brick.\n"
       "    JSON adds declared orders, raw/normalized C, selected/retained cluster\n"
       "    indices, full row-major basis, ranks, coordinate axis and assumptions.\n"
       "    Row/cluster indices in provenance are one-based; brick/voxel indices are\n"
       "    zero-based. Residual scores remain in original table order; loadings are\n"
       "    correlations with residualized features, not held-out prediction parameters.\n"
       "    Cluster replay uses 3dCCA_CLUSTERS 1. It binds identities, source paths/bricks,\n"
       "    feature IDs, C, selector, basis, PCA/ranks/tolerance and regenerated maps.\n"
       "    Changed input order, basis or metadata fails strict replay, including basis\n"
       "    roundoff across builds. Old independent-row streams cannot be loaded here.\n"
       "    Replay is design/mapping verification, not a checksum of image contents.\n"
       "\n"
       "WORKED EXAMPLES ~1~\n"
       "\n"
       "The first three examples use independent rows; Example 4 uses clusters. All behavioral\n"
       "values are invented; image paths stand for your own preprocessed subject-level\n"
       "maps. The small tables demonstrate syntax, not an adequate study sample size\n"
       "or a validated scientific finding. Run from the directory containing the named\n"
       "images and mask. Every image must match the nonempty mask's grid and affine;\n"
       "use one independent subject per row for Examples 2 and 3. Omitted Group and\n"
       "Condition columns default to All.\n"
       "\n"
       "The PCA limits below are illustrative, prespecified dimension choices. With\n"
       "whole-mask images, leaving X at its full rank can force unit correlations.\n"
       "Choose dimensions before looking at associations or p-values; this command\n"
       "does not tune them. Example 5 evaluates held-out performance. A tied PCA cutoff is an\n"
       "error. Existing output files are not overwritten; use fresh prefixes and index\n"
       "filenames when rerunning.\n"
       "\n"
       "1. Descriptive brain-behavior CCA from a table file ~2~\n"
       "\n"
       "Save this complete whitespace-delimited table as behavior.txt. Each InputFile\n"
       "is one subject's contrast map; Memory is a score and RT is in milliseconds.\n"
       "Paths in these examples are relative to the working directory.\n"
       "\n"
       "Subj Memory RT  InputFile\n"
       "s01  12     620 s01_contrast.nii.gz\n"
       "s02  15     580 s02_contrast.nii.gz\n"
       "s03  11     650 s03_contrast.nii.gz\n"
       "s04  18     540 s04_contrast.nii.gz\n"
       "s05  14     610 s05_contrast.nii.gz\n"
       "s06  16     590 s06_contrast.nii.gz\n"
       "s07  10     630 s07_contrast.nii.gz\n"
       "s08  17     560 s08_contrast.nii.gz\n"
       "s09  13     600 s09_contrast.nii.gz\n"
       "s10  19     570 s10_contrast.nii.gz\n"
       "s11  15     640 s11_contrast.nii.gz\n"
       "s12  12     550 s12_contrast.nii.gz\n"
       "\n"
       "3dCCA -behav Memory,RT -cca_pca_x 2 \\\n"
       "      -dataTableFile behavior.txt -mask group_mask.nii.gz \\\n"
       "      -prefix descriptive.nii.gz\n"
       "\n"
       "This retains at most two brain dimensions and both behavior dimensions, giving\n"
       "at most two canonical pairs. Their rank sum is at most 4, below the centered\n"
       "observation-space dimension of 11. This avoids forced intersections but does\n"
       "not guarantee identifiable directions or useful generalization.\n"
       "\n"
       "Inspect descriptive.cca.1D for fitted correlations and mode flags,\n"
       "descriptive.cca_y.1D for behavior weights/loadings, and\n"
       "descriptive.cca_loading.nii.gz with descriptive.cca_loading_valid.nii.gz\n"
       "for brain loadings and their validity. descriptive.cca_scores.1D follows table\n"
       "row order; descriptive.cca.json records ranks, PCA requests and provenance.\n"
       "No p-values are computed. Loadings describe association with the fitted scores;\n"
       "they are not voxelwise significance maps.\n"
       "\n"
       "2. Unrestricted permutation inference with an inline table ~2~\n"
       "\n"
       "Here subjects.nii.gz contains eight subject maps, ordered s01 through s08.\n"
       "Sub-brick selectors are zero-based. Quote selectors in shell commands so that\n"
       "shell globbing does not interpret the brackets. The complete table is included\n"
       "inline; the backslashes continue one command across lines.\n"
       "\n"
       "3dCCA -behav Memory,RT -cca_pca_x 2 \\\n"
       "      -mask group_mask.nii.gz -prefix association.nii.gz \\\n"
       "      -permute_test -permute 4999 -permute_seed 17 \\\n"
       "      -permute_save association.idx \\\n"
       "      -dataTable \\\n"
       "      Subj Memory RT  InputFile \\\n"
       "      s01  12     620 'subjects.nii.gz[0]' \\\n"
       "      s02  15     580 'subjects.nii.gz[1]' \\\n"
       "      s03  11     650 'subjects.nii.gz[2]' \\\n"
       "      s04  18     540 'subjects.nii.gz[3]' \\\n"
       "      s05  14     610 'subjects.nii.gz[4]' \\\n"
       "      s06  16     590 'subjects.nii.gz[5]' \\\n"
       "      s07  10     630 'subjects.nii.gz[6]' \\\n"
       "      s08  17     560 'subjects.nii.gz[7]'\n"
       "\n"
       "This tests the ordered canonical-correlation family using 4,999 random\n"
       "arrangements plus identity. The rank sum is at most 4, below n-1 = 7.\n"
       "Read association.cca_inference.1D: use p_fwer for the ordered family and\n"
       "check raw_valid, closed_valid and test_flags before interpreting a result.\n"
       "The first hypothesis tests all retained canonical correlations jointly; the\n"
       "second tests the remaining correlation after accounting for the first.\n"
       "Individual voxel loadings are not tested.\n"
       "\n"
       "To replay, rerun this command with a new prefix, replace the three generation\n"
       "options (-permute 4999, -permute_seed 17, and\n"
       "-permute_save association.idx) with -permute_load association.idx, and keep\n"
       "-permute_test, the same table, images, mask and PCA choices. Saving or loading\n"
       "indices alone does not compute p-values. Repeated visits, related subjects and\n"
       "other designs needing restricted exchangeability are not supported for inference.\n"
       "\n"
       "3. Common-nuisance partial CCA with a written-out table ~2~\n"
       "\n"
       "Save this as partial_behavior.txt. Age (years) and Motion (here, mean framewise\n"
       "displacement in millimeters) are numeric nuisance columns. The same columns\n"
       "plus an automatically included intercept are removed from both blocks.\n"
       "\n"
       "Subj Memory RT  Age Motion InputFile\n"
       "s01  12     620 31  0.10   s01_contrast.nii.gz\n"
       "s02  15     580 28  0.12   s02_contrast.nii.gz\n"
       "s03  11     650 35  0.08   s03_contrast.nii.gz\n"
       "s04  18     540 26  0.15   s04_contrast.nii.gz\n"
       "s05  14     610 42  0.09   s05_contrast.nii.gz\n"
       "s06  16     590 38  0.11   s06_contrast.nii.gz\n"
       "s07  10     630 29  0.18   s07_contrast.nii.gz\n"
       "s08  17     560 45  0.07   s08_contrast.nii.gz\n"
       "s09  13     600 33  0.14   s09_contrast.nii.gz\n"
       "s10  19     570 40  0.13   s10_contrast.nii.gz\n"
       "s11  15     640 24  0.06   s11_contrast.nii.gz\n"
       "s12  12     550 36  0.16   s12_contrast.nii.gz\n"
       "\n"
       "3dCCA -behav Memory,RT -nuisance Age,Motion -cca_pca_x 2 \\\n"
       "      -dataTableFile partial_behavior.txt -mask group_mask.nii.gz \\\n"
       "      -permute_test -permute 4999 -permute_seed 17 \\\n"
       "      -permute_save partial.idx -prefix partial.nii.gz\n"
       "\n"
       "For this table, [intercept, Age, Motion] has rank 3, leaving d = 12-3 = 9\n"
       "residual dimensions. The retained rank sum is at most 4. PCA is fitted after\n"
       "nuisance removal, and the output scores/loadings describe residual association.\n"
       "Read partial.cca_inference.1D with the same validity and p_fwer checks as\n"
       "Example 2. To fit descriptively, omit all four permutation options.\n"
       "\n"
       "The saved partial.idx permutes nine residual coordinates, not twelve subject\n"
       "rows. It is bound to the nuisance design and residual basis; do not reuse the\n"
       "subject-row stream from Example 2. Independent Gaussian errors support this\n"
       "rotated-basis inference; arbitrary non-Gaussian errors need not. Separate\n"
       "nuisance inference and general repeated-subject inference remain future\n"
       "work. Separate descriptive fits use -nuisance_x/-nuisance_y above.\n"
       "Held-out common-nuisance evaluation is in Example 5.\n"
       "\n"
       "Implementation version: %s; AFNI: %s\n",
       CCA_VERSION, AFNI_VERSION_LABEL);
   printf(
       "\n"
       "4. Matched two-visit clusters, with optional cluster nuisance ~2~\n"
       "\n"
       "Save this complete illustrative table as visits.txt. Visit roles are matched\n"
       "across six independent subjects; Age is baseline age, repeated within subject.\n"
       "These 12 rows demonstrate syntax, not an adequate calibration or study size.\n"
       "\n"
       "Subj Observation Visit Age Memory RT InputFile\n"
       "s01  s01_b       base  22  12 620 s01_base.nii.gz\n"
       "s01  s01_f       follow 22 14 590 s01_follow.nii.gz\n"
       "s02  s02_b       base  27  15 580 s02_base.nii.gz\n"
       "s02  s02_f       follow 27 16 570 s02_follow.nii.gz\n"
       "s03  s03_b       base  31  11 650 s03_base.nii.gz\n"
       "s03  s03_f       follow 31 13 610 s03_follow.nii.gz\n"
       "s04  s04_b       base  36  18 540 s04_base.nii.gz\n"
       "s04  s04_f       follow 36 17 550 s04_follow.nii.gz\n"
       "s05  s05_b       base  42  14 610 s05_base.nii.gz\n"
       "s05  s05_f       follow 42 15 580 s05_follow.nii.gz\n"
       "s06  s06_b       base  48  16 590 s06_base.nii.gz\n"
       "s06  s06_f       follow 48 18 560 s06_follow.nii.gz\n"
       "\n"
       "3dCCA -behav Memory,RT -cca_pca_x 2 \\\n"
       "      -cluster Subj -cluster_order s01,s02,s03,s04,s05,s06 \\\n"
       "      -member_role Visit -role_order base,follow -row_id Observation \\\n"
       "      -dataTableFile visits.txt -mask group_mask.nii.gz \\\n"
       "      -permute_test -permute_exact -permute_save visits.idx \\\n"
       "      -prefix visits.nii.gz\n"
       "\n"
       "This enumerates 6! = 720 whole-subject arrangements. Add\n"
       "  -cluster_nuisance Age -cluster_drop s01,s06\n"
       "and change the prefix/index paths to fit role-specific intercepts and age\n"
       "slopes with the Gaussian cluster-error assumption. Here r=2, the residual\n"
       "dimension is (6-2)*2=8 and the exact group has 4!=24 arrangements, giving very\n"
       "coarse p-values. For role intercepts alone, use -cluster_intercepts instead.\n"
       "These models have different nuisance assumptions; choose before viewing results.\n"
       "\n"
       "Replay with the same cluster/nuisance/selection/PCA/table options and a fresh\n"
       "prefix, replacing -permute_exact -permute_save visits.idx with\n"
       "-permute_load visits.idx. Keep -permute_test to request inference. Read\n"
       ".cca_rows.1D alongside .cca_scores.1D and inspect the JSON coordinate/selection\n"
       "provenance. Use the same validity flags as the independent-row examples.\n");
   printf(
       "\n"
       "  Grouped held-out evaluation (C2): -eval_unit COL ~2~\n"
       "    Required together: -row_id COL -eval_unit COL -eval_fold COL -eval_modes K\n"
       "    and exactly one of -eval_order F1,F2,... or -eval_fixed.\n"
       "    -eval_order declares complementary K-fold test partitions in that order.\n"
       "    -eval_fixed requires table assignments train/test and evaluates test once.\n"
       "    Row IDs must be unique; every grouping unit belongs to one partition. Declare\n"
       "    a unit covering ALL known dependence (subject, family, site as appropriate).\n"
       "    Subjects and resolved source selections cannot cross units. Each split needs\n"
       "    at least two train and two test units. Unequal unit sizes are allowed.\n"
       "    Group/Condition are metadata here; no complete repeated profile is required.\n"
       "    Missing/unknown/empty folds, duplicate labels or split units are errors.\n"
       "\n"
       "    Freeze -behav, mask, -nuisance, PCA caps and -eval_modes before evaluation.\n"
       "    Means, common numeric nuisance regression, feature exclusion, PCA and CCA\n"
       "    weights/order/sign are learned ONLY from each training partition. Test Z\n"
       "    must be estimable in the training design row space. No residual-row Q is\n"
       "    applied to new observations. -nuisance includes an implicit intercept.\n"
       "    No cluster/permutation controls may be combined with evaluation; keeping\n"
       "    units together in folds does not establish permutation exchangeability.\n"
       "    No split search, tuning, prediction of Y from X, confidence intervals or\n"
       "    p-values are produced. These are signed held-out canonical-score correlations.\n"
       "\n"
       "    Output: PREFIX.cca_eval.json (a .nii/.nii.gz prefix extension is stripped).\n"
       "    This path emits the evaluation record only, without a pooled fit or maps.\n"
       "    JSON format 3dCCA_EVALUATION version 1 contains protocol/controls, ordered\n"
       "    row/subject/unit/fold IDs, resolved sources/bricks, grid/affines, feature\n"
       "    schemas and actual float32 X/Y/Z values, plus every fold's frozen model,\n"
       "    scores, metrics, flags and status. It can be large and contains input data.\n"
       "    Arrays are flattened row-major. Voxel IDs, table_row, brick and train/test\n"
       "    indices are zero-based; indices refer to the ordered sample array. Within\n"
       "    each fold xs/ys have ntest rows and model.k columns, in test index order.\n"
       "    Model transforms include means, nuisance scales/coefficients/projector,\n"
       "    excluded features, PCA factors, weights, ranks, training roots and flags.\n"
       "    Score columns retain training order/sign, with no held-out sign selection.\n"
       "    values has K signed Pearson correlations (K=-eval_modes). mean is their\n"
       "    equal-fold arithmetic mean; count is finite fold coverage. Fits and each\n"
       "    fold's correlation weight rows equally. Scores are never pooled over folds.\n"
       "    Any undefined fold makes that mode's mean null; no silent fold dropping.\n"
       "    Metric bit flags: 1 missing, 2 zero training root, 4 tied training root,\n"
       "    8 too few test rows (<3), 16 constant score, 32 failed fit/projection.\n"
       "    Fold status: 0 evaluated (may contain undefined modes), 1 fit failure,\n"
       "    2 projection failure. Failed folds retain diagnostics and null scores.\n"
       "    Model flags separately use 1=zero, 2=tied. A structural training unit root\n"
       "    alone does not invalidate held-out correlation; inspect model.forced.\n"
       "\n"
       "    -eval_load FILE verifies an existing .cca_eval.json against a fresh run\n"
       "    with the SAME table/data/mask and all evaluation/nuisance/PCA controls.\n"
       "    Use a fresh prefix. Replay regenerates all fits and verifies every byte\n"
       "    through EOF before creating output. It is not a standalone model import.\n"
       "    Changed values, row/schema/order/geometry, edited JSON, unsupported versions,\n"
       "    trailing bytes and even harmless cross-build numerical roundoff fail.\n"
       "    Canonical source aliases may agree; relocated sources do not. This binds\n"
       "    analyzed float32 values, not raw file checksums. AFNI image loading applies\n"
       "    its normal scaling/invalid-float handling (including zero replacement);\n"
       "    C2 binds those delivered values, not raw NaN payloads. Old permutation streams\n"
       "    remain supported in their own paths and cannot be used with -eval_load.\n"
       "\n"
       "5. Grouped evaluation with a written-out table ~2~\n"
       "\n"
       "The following invented table has eight subjects, two rows each, and four\n"
       "prespecified folds. Use preprocessed, geometrically matching maps and a mask\n"
       "chosen independently of these held-out outcomes. Repeated rows of each subject\n"
       "stay together. Real studies need adequately sized independent training/test units.\n"
       "\n"
       "cat > evaluation.txt <<'EOF'\n"
       "ID   Subj Unit Fold Holdout Memory RT  Age InputFile\n"
       "s01a s01  s01  f1   test    12     510 24  s01a.nii.gz\n"
       "s01b s01  s01  f1   test    13     495 24  s01b.nii.gz\n"
       "s02a s02  s02  f1   test    15     470 31  s02a.nii.gz\n"
       "s02b s02  s02  f1   test    14     480 31  s02b.nii.gz\n"
       "s03a s03  s03  f2   train   10     540 27  s03a.nii.gz\n"
       "s03b s03  s03  f2   train   11     520 27  s03b.nii.gz\n"
       "s04a s04  s04  f2   train   17     445 40  s04a.nii.gz\n"
       "s04b s04  s04  f2   train   16     460 40  s04b.nii.gz\n"
       "s05a s05  s05  f3   train   14     490 35  s05a.nii.gz\n"
       "s05b s05  s05  f3   train   15     475 35  s05b.nii.gz\n"
       "s06a s06  s06  f3   train   19     420 29  s06a.nii.gz\n"
       "s06b s06  s06  f3   train   18     435 29  s06b.nii.gz\n"
       "s07a s07  s07  f4   train   11     530 44  s07a.nii.gz\n"
       "s07b s07  s07  f4   train   12     515 44  s07b.nii.gz\n"
       "s08a s08  s08  f4   train   16     455 38  s08a.nii.gz\n"
       "s08b s08  s08  f4   train   17     440 38  s08b.nii.gz\n"
       "EOF\n"
       "\n"
       "5a. Prespecified grouped four-fold evaluation, without nuisance:\n"
       "  3dCCA -dataTableFile evaluation.txt -behav Memory,RT -mask group_mask.nii.gz \\\n"
       "    -row_id ID -eval_unit Unit -eval_fold Fold -eval_order f1,f2,f3,f4 \\\n"
       "    -eval_modes 2 -cca_pca_x 2 -prefix grouped\n"
       "\n"
       "Read grouped.cca_eval.json: folds[].test identifies held-out rows, folds[].values\n"
       "contains signed correlations, and mean/count reports complete-fold aggregation.\n"
       "Do not compare fold scores as if their axes were fitted jointly.\n"
       "\n"
       "5b. Fixed holdout with train-only common-nuisance adjustment:\n"
       "  3dCCA -dataTableFile evaluation.txt -behav Memory,RT -mask group_mask.nii.gz \\\n"
       "    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed \\\n"
       "    -eval_modes 2 -cca_pca_x 2 -nuisance Age -prefix holdout\n"
       "\n"
       "All transforms are fitted on the six train subjects. The two test subjects are\n"
       "projected with those frozen transforms. Inspect status and flags before values.\n"
       "Do not pick between 5a/5b or PCA choices using their held-out results.\n"
       "\n"
       "5c. Verify the serialized fixed-holdout result with the same inputs:\n"
       "  3dCCA -dataTableFile evaluation.txt -behav Memory,RT -mask group_mask.nii.gz \\\n"
       "    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed \\\n"
       "    -eval_modes 2 -cca_pca_x 2 -nuisance Age \\\n"
       "    -eval_load holdout.cca_eval.json -prefix holdout_replay\n"
       "\n"
       "Successful replay writes an identical holdout_replay.cca_eval.json. Keep the\n"
       "original record unchanged, including formatting, for strict verification.\n"
   );
   printf(
       "\n"
       "  Ridge CCA with nested grouped evaluation (M9a) ~2~\n"
       "    -ridge_plan FILE selects ridge evaluation; requires all C2 outer-fold controls.\n"
       "    -ridge_load FILE verifies an unchanged .cca_ridge.json record with the same\n"
       "    inputs, plan and options. Do not combine it with -eval_load.\n"
       "\n"
       "    Ridge maximizes a' Sxy b subject to a'(Sxx+lambda_x I)a=1 and\n"
       "    b'(Syy+lambda_y I)b=1 on retained training support. S=R'R/df,\n"
       "    df=n-rank(nuisance plus intercept). For each block lambda=alpha*tau,\n"
       "    tau=trace(retained covariance)/retained rank; alpha is dimensionless.\n"
       "    Cross-product penalty units are df*lambda. Zero/zero recovers classical\n"
       "    CCA on the same support; one-sided zero is allowed. No standardization.\n"
       "    All means, nuisance fits, exclusions, PCA, tau and penalties are trained\n"
       "    separately inside each inner split, then freshly on outer training rows.\n"
       "    Objective roots are NOT raw training or signed held-out correlations.\n"
       "\n"
       "    Selection uses complete equal-inner-fold mean signed leading-mode Pearson\n"
       "    correlation. First declared candidate within 1e-12 of the actual maximum\n"
       "    wins. Failed/undefined candidates are ineligible; none eligible gives -1.\n"
       "    The selected pair is freshly refitted; a failed refit/projection stays failed,\n"
       "    with no fallback. Requested outer modes do not influence selection. Aggregate\n"
       "    each outer mode only with complete coverage and equal fold weights. Inspect\n"
       "    flags/status/count before interpretation. No pooled scores, deployment model,\n"
       "    permutation tests, p-values or automatic mask/PCA/mode tuning are produced.\n"
       "\n"
       "    Plan FILE is whitespace-delimited, versioned, and has no comments/quoting:\n"
       "      3dCCA_RIDGE_PLAN 1\n"
       "      N_PARENT N_CANDIDATE\n"
       "      ALPHA_X ALPHA_Y                 (one pair per candidate, in order)\n"
       "      PARENT_NAME N_ROW N_INNER_FOLD  (one block per outer parent, in order)\n"
       "      INNER_LEVEL_1 INNER_LEVEL_2 ...\n"
       "      ROW_ID INNER_LEVEL             (every parent-training row, in table order)\n"
       "    Parent names are outer test-fold labels (test for -eval_fixed). Inner row\n"
       "    IDs must exactly match that parent's training rows; units inherit from the\n"
       "    outer table and must remain whole. Inner folds are complementary K-fold,\n"
       "    with at least two train and two test units. Never include outer-test rows.\n"
       "    Unique nonnegative finite pairs only. Limits: 128 parents/candidates/inner\n"
       "    folds, 255 bytes per token, 262144 total parent rows; dense C API allocations\n"
       "    have separate bounds. Retained models/scores may use substantial memory.\n"
       "    Predeclare grid/folds/features; never revise them using outer-test results.\n"
       "\n"
       "    Output PREFIX.cca_ridge.json version 1 records float32 analysis inputs,\n"
       "    row/schema/source/geometry identities, controls, ordered grid/parents, every\n"
       "    candidate's model/scores/flags/errors, selection and fresh outer results.\n"
       "    Undefined numbers are null with flags. Status 0=fit/project completed (metrics\n"
       "    may still be undefined), 1=fit failure, 2=projection failure, 3=no candidate.\n"
       "    Metric flags: 1=missing mode, 2=zero mode, 4=tied mode,\n"
       "    8=too few test units, 16=constant score, 32=fit/project failure. Bits may be combined.\n"
       "    Replay recomputes and compares exact bytes through EOF, including failures.\n"
       "    Use the same build and inputs; cross-build roundoff can reject replay.\n"
       "    This is verification, not loading a model for new subjects. Classical C2 and\n"
       "    cluster/permutation replay formats remain separate and unchanged.\n"
       "\n"
       "6a. Single prespecified penalty pair, fixed held-out evaluation ~2~\n"
       "Create ridge_table.txt (each image is a subject map on the same grid):\n"
       "  ID Subj Unit Holdout Memory RT InputFile\n"
       "  r01 s01 s01 train 11 505 s01.nii.gz\n"
       "  r02 s02 s02 train 15 480 s02.nii.gz\n"
       "  r03 s03 s03 train 12 521 s03.nii.gz\n"
       "  r04 s04 s04 train 18 467 s04.nii.gz\n"
       "  r05 s05 s05 train 14 492 s05.nii.gz\n"
       "  r06 s06 s06 train 20 451 s06.nii.gz\n"
       "  r07 s07 s07 train 16 509 s07.nii.gz\n"
       "  r08 s08 s08 train 22 438 s08.nii.gz\n"
       "  r09 s09 s09 test  13 499 s09.nii.gz\n"
       "  r10 s10 s10 test  21 460 s10.nii.gz\n"
       "  r11 s11 s11 test  17 486 s11.nii.gz\n"
       "  r12 s12 s12 test  19 472 s12.nii.gz\n"
       "Create ridge_one.txt:\n"
       "  3dCCA_RIDGE_PLAN 1\n"
       "  1 1\n"
       "  1 1\n"
       "  test 8 2\n"
       "  innerA innerB\n"
       "  r01 innerA\n"
       "  r02 innerA\n"
       "  r03 innerA\n"
       "  r04 innerA\n"
       "  r05 innerB\n"
       "  r06 innerB\n"
       "  r07 innerB\n"
       "  r08 innerB\n"
       "Run:\n"
       "  3dCCA -dataTableFile ridge_table.txt -behav Memory,RT -mask group_mask.nii.gz \\\n"
       "    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed -eval_modes 1 \\\n"
       "    -cca_pca_x 2 -cca_pca_y 2 -ridge_plan ridge_one.txt -prefix ridge_one\n"
       "A single candidate still needs valid inner coverage in this nested protocol.\n"
       "With repeated rows, use a grouping unit containing all dependent observations.\n"
       "These small tables illustrate syntax, not recommended sample sizes.\n"
       "\n"
       "6b. Tune a predeclared grid using only the eight training subjects ~2~\n"
       "Use ridge_table.txt above. Create ridge_grid.txt with the same parent rows:\n"
       "  3dCCA_RIDGE_PLAN 1\n"
       "  1 3\n"
       "  0.01 0.1\n"
       "  0.1 0.01\n"
       "  1 1\n"
       "  test 8 2\n"
       "  innerA innerB\n"
       "  r01 innerA\n"
       "  r02 innerA\n"
       "  r03 innerA\n"
       "  r04 innerA\n"
       "  r05 innerB\n"
       "  r06 innerB\n"
       "  r07 innerB\n"
       "  r08 innerB\n"
       "Run:\n"
       "  3dCCA -dataTableFile ridge_table.txt -behav Memory,RT -mask group_mask.nii.gz \\\n"
       "    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed -eval_modes 1 \\\n"
       "    -cca_pca_x 2 -cca_pca_y 2 -ridge_plan ridge_grid.txt -prefix ridge_tuned\n"
       "Read parents[0].selection_mean/count and selected (zero-based grid index),\n"
       "then parents[0].outer.values/flags. Outer results did not choose the penalty.\n"
       "For grouped outer K-fold, use -eval_order and supply a separate explicit inner\n"
       "plan block for each outer test-fold name, excluding its held-out rows.\n"
       "\n"
       "6c. Verify the complete tuned result ~2~\n"
       "  3dCCA -dataTableFile ridge_table.txt -behav Memory,RT -mask group_mask.nii.gz \\\n"
       "    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed -eval_modes 1 \\\n"
       "    -cca_pca_x 2 -cca_pca_y 2 -ridge_plan ridge_grid.txt \\\n"
       "    -ridge_load ridge_tuned.cca_ridge.json -prefix ridge_verified\n"
       "Success writes identical ridge_verified.cca_ridge.json. Keep the original JSON\n"
       "unchanged, including formatting. Changed inputs, parent rows, grid order,\n"
       "computed state, truncated files or appended bytes reject replay before output.\n"
   );
}

/* Cluster controls are distinct from unrestricted nuisance. Orders are declared
   explicitly so table sorting cannot silently choose a different Theil selector. */
typedef struct {
   char *column, *order, *role, *role_order, *row_id, *nuisance, *drop;
   int intercepts;
} cca_cluster_options;

/* Prepare both blocks in canonical order through the validated M8d frontend.
   Dropped labels refer to complete clusters, never row numbers or member roles. */
static THD_cca_rows *cca_cluster_prepare(const THD_sampleset *ss, const float *x,
   const float *y, const intvec *vox, char **behav, int q, int px, int py, double tol,
   const cca_cluster_options *opt)
{
   char **clusters, **roles, **xnames, **cnames = NULL, **covariates = NULL, **dropnames = NULL;
   int g, m, i, j, nz = 0, nc = 0, ndrop = 0, *drop = NULL;
   THD_cca_rows *rows;
   clusters = THD_mva_comma_items(opt->order, &g, "-cluster_order");
   roles = THD_mva_comma_items(opt->role_order, &m, "-role_order");
   xnames = THD_mva_allocate(vox->nar, sizeof(char *));
   for (i = 0; i < vox->nar; i++) {
      char name[48];
      snprintf(name,sizeof(name),"voxel_%d",vox->ar[i]);
      xnames[i] = strdup(name);
      if (!xnames[i]) ERROR_exit(PROGRAM ": cannot copy feature identity");
   }
   if (opt->nuisance) covariates = THD_mva_comma_items(opt->nuisance, &nz, "-cluster_nuisance");
   if (opt->intercepts || opt->nuisance) {
      nc = nz+1;
      cnames = THD_mva_allocate(nc,sizeof(char *));
      cnames[0] = "(Intercept)";
      for (i = 0; i < nz; i++) cnames[i+1] = covariates[i];
   }
   if (opt->drop) {
      dropnames = THD_mva_comma_items(opt->drop,&ndrop,"-cluster_drop");
      if (!nc || ndrop != nc) ERROR_exit(PROGRAM ": -cluster_drop requires one label per C column including intercept");
      drop = THD_mva_allocate(ndrop,sizeof(int));
      for (i = 0; i < ndrop; i++) {
         for (j = 0; j < g && strcmp(dropnames[i],clusters[j]); j++) {}
         if (j == g) ERROR_exit(PROGRAM ": unknown dropped cluster %s",dropnames[i]);
         drop[i] = j;
      }
   }
   rows = THD_cca_rows_prepare(ss,opt->column,opt->role,g,clusters,m,roles,
                             x,vox->nar,xnames,y,q,behav,nc,cnames,drop,ndrop,px,py,tol);
   THD_sampleset_free_levels(clusters,g); THD_sampleset_free_levels(roles,m);
   THD_sampleset_free_levels(xnames,vox->nar); THD_sampleset_free_levels(covariates,nz);
   THD_sampleset_free_levels(dropnames,ndrop); free(drop); free(cnames);
   return rows;
}

/* JSON labels are arrays, preserving the explicitly declared order. */
static void cca_json_labels(FILE *fp, char **names, int n)
{
   int i;
   fputc('[',fp);
   for (i = 0; i < n; i++) {
      if (i) fputc(',',fp);
      THD_mva_json_string(fp,names[i]);
   }
   fputc(']',fp);
}

/* Descriptive fits also record the full basis/selection, even without an index
   stream. Indices are one-based here except dataset bricks/voxel indices. */
static void cca_cluster_json(FILE *fp, const THD_cca_rows *r, const cca_cluster_options *opt)
{
   int i;
   const THD_cca_cluster *fit = r->fit;
   fprintf(fp,",\"clusters\":{\"replay_format\":\"3dCCA_CLUSTERS 1\",\"count\":%d,\"members\":%d,"
           "\"effective_clusters\":%d,\"cluster_column\":",r->g,r->m,fit->effective_clusters);
   THD_mva_json_string(fp,r->index->column[0]);
   fputs(",\"role_column\":",fp); THD_mva_json_string(fp,r->index->column[1]);
   fputs(",\"row_id_column\":",fp); THD_mva_json_string(fp,opt->row_id);
   fputs(",\"cluster_order\":",fp); cca_json_labels(fp,r->index->level[0],r->g);
   fputs(",\"role_order\":",fp); cca_json_labels(fp,r->index->level[1],r->m);
   fprintf(fp,",\"method\":\"%s\",\"basis_algorithm\":\"%s\",\"permutation_axis\":\"%s\","
           "\"nuisance_rank\":%d,\"residual_dimension\":%d,\"selection\":\"%s\",\"C_columns\":",
           r->nc ? "role_saturated_common_nuisance" : "ordinary",
           r->nc ? "theil_cluster_spd_v1" : "original_rows_v1",
           r->nc ? "whole_residual_clusters_fixed_roles" : "whole_original_clusters_fixed_roles",
           r->nc*r->m,fit->effective_clusters*r->m,
           r->nc ? (opt->drop ? "explicit" : "greedy_design_only") : "none");
   cca_json_labels(fp,r->cnames,r->nc);
   fprintf(fp,",\"C_shape\":[%d,%d],\"C\":",r->g,r->nc);
   THD_mva_json_doubles(fp,r->c,(size_t)r->g*r->nc);
   fputs(",\"C_normalized\":",fp); THD_mva_json_doubles(fp,fit->design,(size_t)r->g*r->nc);
   fputs(",\"dropped_clusters\":[",fp);
   for (i=0;i<r->nc;i++) fprintf(fp,"%s%d",i ? "," : "",fit->dropped[i]+1);
   fputs("],\"retained_clusters\":[",fp);
   for (i=0;i<fit->effective_clusters;i++) fprintf(fp,"%s%d",i ? "," : "",r->nc ? fit->retained[i]+1 : i+1);
   fputs("],\"canonical_to_input_rows\":[",fp);
   for (i=0;i<r->n;i++) fprintf(fp,"%s%d",i ? "," : "",r->row_of[i]+1);
   fprintf(fp,"],\"basis_shape\":[%d,%d],\"basis_row_major\":",r->n,r->nc ? fit->partial->d : 0);
   if (r->nc) THD_mva_json_doubles(fp,fit->partial->basis,(size_t)r->n*fit->partial->d);
   else fputs("null",fp);
   fputs(",\"scores\":",fp);
   THD_mva_json_string(fp,r->nc ? "original_row_residuals" : "original_row_centered");
   fputs(",\"loadings\":",fp);
   THD_mva_json_string(fp,r->nc ? "residual_feature_correlations" : "feature_correlations");
   fputs(",\"assumptions\":",fp);
   THD_mva_json_string(fp,r->nc ? "iid Gaussian cluster-error vectors with common covariance; D=C kron I_m"
                                              : "independent identically distributed cluster vectors; fixed roles");
   fputs(",\"calibration\":\"m8d_equal_clusters_calibration_v1; bounded scenarios, not universal FWER proof\","
         "\"image_content_checksum\":false}",fp);
}

/* A label table links existing numerical score rows to canonical cluster/role
   coordinates. Quote identities with the ordinary AFNI table token writer. */
static void cca_cluster_table(FILE *fp, const THD_cca_rows *r)
{
   int i;
   fputs("# Columns: row canonical_row Sample Subj Cluster Role InputFile Brick\n",fp);
   for (i=0;i<r->n;i++) {
      int c=r->canonical_of[i];
      fprintf(fp,"%d %d ",i+1,c+1);
      THD_1D_print_token(fp,r->sample[i]); fputc(' ',fp);
      THD_1D_print_token(fp,r->subject[i]); fputc(' ',fp);
      THD_1D_print_token(fp,r->index->level[0][c/r->m]); fputc(' ',fp);
      THD_1D_print_token(fp,r->index->level[1][c%r->m]); fputc(' ',fp);
      THD_1D_print_token(fp,r->source[i]); fprintf(fp," %d\n",r->brick[i]);
   }
}

/* A residual-coordinate stream binds maps to the nuisance design AND basis.
   Exact text verification rejects subject maps, rotated bases and stale designs. */
static void cca_residual_text(FILE *fp, int verify, const THD_mva_permutations *p,
                              const THD_cca_partial *fit, const float *z, char **znames,
                              const THD_sampleset *ss, char **groups, char **conditions)
{
   char line[256];
   int i, j;
   snprintf(line, sizeof(line), "3dPLS_CCA_RESIDUAL 1 residual %s %s %d %d\n", THD_MVA_PERM_ENGINE,
            p->exact_requested ? "exact" : "auto", p->draws, p->seed);
   THD_mva_permutation_piece(fp, verify, line);
   snprintf(line, sizeof(line), "basis householder_v1\ndimensions %d %d %d %d\nrank_tol %.17g\n",
            fit->n, fit->nz, fit->nuisance_rank, fit->d, fit->model->rank_tol);
   THD_mva_permutation_piece(fp, verify, line);
   snprintf(line, sizeof(line), "sampling %s %d %lld\ndirection destination_to_source\n",
            p->is_exact ? "exact" : "monte_carlo", p->nperm, p->group_size);
   THD_mva_permutation_piece(fp, verify, line);
   THD_mva_permutation_piece(fp, verify, "columns");
   for (j = 0; j < fit->nz; j++) {
      THD_mva_permutation_piece(fp, verify, " ");
      THD_mva_permutation_label(fp, verify, znames[j]);
   }
   THD_mva_permutation_piece(fp, verify, "\n");
   for (i = 0; i < fit->n; i++) {
      snprintf(line, sizeof(line), "row %d ", i + 1);
      THD_mva_permutation_piece(fp, verify, line);
      THD_mva_permutation_label(fp, verify, ss->subject_label[ss->subject[i]]);
      THD_mva_permutation_piece(fp, verify, " ");
      THD_mva_permutation_label(fp, verify, groups[0]);
      THD_mva_permutation_piece(fp, verify, " ");
      THD_mva_permutation_label(fp, verify, conditions[0]);
      for (j = 0; j < fit->nz; j++) {
         snprintf(line, sizeof(line), " %.9g", z[(size_t)i * fit->nz + j]);
         THD_mva_permutation_piece(fp, verify, line);
      }
      THD_mva_permutation_piece(fp, verify, "\n");
   }
   for (i = 0; i < fit->n; i++) {
      snprintf(line, sizeof(line), "basis_row %d", i + 1);
      THD_mva_permutation_piece(fp, verify, line);
      for (j = 0; j < fit->d; j++) {
         snprintf(line, sizeof(line), " %.17g", fit->basis[(size_t)i * fit->d + j]);
         THD_mva_permutation_piece(fp, verify, line);
      }
      THD_mva_permutation_piece(fp, verify, "\n");
   }
   for (i = 0; i < p->nperm; i++) {
      snprintf(line, sizeof(line), "map %d", i + 1);
      THD_mva_permutation_piece(fp, verify, line);
      for (j = 0; j < fit->d; j++) {
         snprintf(line, sizeof(line), " %d", p->rows[(size_t)i * fit->d + j] + 1);
         THD_mva_permutation_piece(fp, verify, line);
      }
      THD_mva_permutation_piece(fp, verify, "\n");
   }
   THD_mva_permutation_piece(fp, verify, "end\n");
   if (verify && (fgetc(fp) != EOF || ferror(fp)))
      ERROR_exit(PROGRAM ": trailing/invalid residual-coordinate replay data");
}

/* Read the bounded C1 generation header only. Full canonical verification is
   performed after fitting both spaces and regenerating the candidate maps. */
static void cca_separate_header(FILE *fp, THD_mva_permutations *p)
{
   char line[256], magic[32], version[32], axis[32], engine[32], kind[32], draws[32], seed[32], extra;
   if (!fgets(line,sizeof(line),fp) || !strchr(line,'\n') ||
       sscanf(line,"%31s %31s %31s %31s %31s %31s %31s %c",
              magic,version,axis,engine,kind,draws,seed,&extra)!=7 ||
       strcmp(magic,"3dCCA_SEPARATE_RESIDUAL") || strcmp(version,"1") ||
       strcmp(axis,"x_residual_y_fixed") || strcmp(engine,THD_MVA_PERM_ENGINE) ||
       (strcmp(kind,"exact") && strcmp(kind,"auto")))
      ERROR_exit(PROGRAM ": invalid/unsupported separate nuisance replay header");
   p->exact_requested = !strcmp(kind,"exact");
   p->draws = THD_mva_decimal_integer(draws,p->exact_requested ? 0 : 1,"recorded draws");
   p->seed = THD_mva_decimal_integer(seed,0,"recorded seed");
   if (p->draws==INT_MAX || (p->exact_requested && (p->draws || p->seed)))
      ERROR_exit(PROGRAM ": invalid separate nuisance replay counts/seed");
   rewind(fp);
}

/* C1 candidate maps have no inference interpretation yet. Bind BOTH designs,
   bases and feature/row identities to a distinct format; never reinterpret a
   subject/common/cluster stream. Raw image/behavior contents are not archived.
   The generator metadata and every regenerated map are verified byte-for-byte. */
static void cca_separate_text(FILE *fp, int verify, const THD_mva_permutations *p,
   const THD_cca_separate *fit, float **z, char ***znames, const THD_sampleset *ss,
   const intvec *vox, char **behav, char **groups, char **conditions)
{
   char line[256];
   int b,i,j;
   snprintf(line,sizeof(line),"3dCCA_SEPARATE_RESIDUAL 1 x_residual_y_fixed %s %s %d %d\n",
            THD_MVA_PERM_ENGINE,p->exact_requested ? "exact" : "auto",p->draws,p->seed);
   THD_mva_permutation_piece(fp,verify,line);
   snprintf(line,sizeof(line),"basis %s\ninference disabled\ndimensions %d %d %d %d %d %d\nrank_tol %.17g\ngap_tol %.17g\n",
            THD_CCA_SEPARATE_BASIS,fit->n,fit->x.p,fit->y.p,fit->k,fit->union_dimension,
            fit->forced,fit->rank_tol,THD_CCA_GAP_TOL);
   THD_mva_permutation_piece(fp,verify,line);
   snprintf(line,sizeof(line),"sampling %s %d %lld\ndirection destination_to_source\n",
            p->is_exact ? "exact" : "monte_carlo",p->nperm,p->group_size);
   THD_mva_permutation_piece(fp,verify,line);
   for (i=0;i<fit->x.p;i++) {
      snprintf(line,sizeof(line),"voxel %d %d\n",i+1,vox->ar[i]);
      THD_mva_permutation_piece(fp,verify,line);
   }
   for (i=0;i<fit->y.p;i++) {
      THD_mva_permutation_piece(fp,verify,"behavior ");
      THD_mva_permutation_label(fp,verify,behav[i]);
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   for (i=0;i<fit->n;i++) {
      snprintf(line,sizeof(line),"row %d %d ",i+1,ss->sample_brick[i]);
      THD_mva_permutation_piece(fp,verify,line);
      THD_mva_permutation_label(fp,verify,ss->subject_label[ss->subject[i]]);
      THD_mva_permutation_piece(fp,verify," ");
      THD_mva_permutation_label(fp,verify,DSET_HEADNAME(ss->dset[ss->sample_dset[i]]));
      THD_mva_permutation_piece(fp,verify," ");
      THD_mva_permutation_label(fp,verify,groups[0]);
      THD_mva_permutation_piece(fp,verify," ");
      THD_mva_permutation_label(fp,verify,conditions[0]);
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   for (b=0;b<2;b++) {
      const THD_cca_separate_block *s = b ? &fit->y : &fit->x;
      snprintf(line,sizeof(line),"block %s %d %d %d %d %d %d\ncolumns",
               b ? "y" : "x",s->nz,s->nuisance_rank,s->d,s->rank,s->retained,s->pca);
      THD_mva_permutation_piece(fp,verify,line);
      for (j=0;j<s->nz;j++) {
         THD_mva_permutation_piece(fp,verify," ");
         THD_mva_permutation_label(fp,verify,znames[b][j]);
      }
      THD_mva_permutation_piece(fp,verify,"\n");
      for (i=0;i<fit->n;i++) {
         snprintf(line,sizeof(line),"design_row %d",i+1);
         THD_mva_permutation_piece(fp,verify,line);
         for (j=0;j<s->nz;j++) {
            snprintf(line,sizeof(line)," %.9g",z[b][(size_t)i*s->nz+j]);
            THD_mva_permutation_piece(fp,verify,line);
         }
         THD_mva_permutation_piece(fp,verify,"\n");
         snprintf(line,sizeof(line),"basis_row %d",i+1);
         THD_mva_permutation_piece(fp,verify,line);
         for (j=0;j<s->d;j++) {
            snprintf(line,sizeof(line)," %.17g",s->basis[(size_t)i*s->d+j]);
            THD_mva_permutation_piece(fp,verify,line);
         }
         THD_mva_permutation_piece(fp,verify,"\n");
      }
   }
   for (i=0;i<p->nperm;i++) {
      snprintf(line,sizeof(line),"map %d",i+1);
      THD_mva_permutation_piece(fp,verify,line);
      for (j=0;j<fit->x.d;j++) {
         snprintf(line,sizeof(line)," %d",p->rows[(size_t)i*fit->x.d+j]+1);
         THD_mva_permutation_piece(fp,verify,line);
      }
      THD_mva_permutation_piece(fp,verify,"\n");
   }
   THD_mva_permutation_piece(fp,verify,"end\n");
   if (verify && (fgetc(fp)!=EOF || ferror(fp)))
      ERROR_exit(PROGRAM ": trailing/invalid separate nuisance replay data");
}

/* Write side-specific C1 nuisance provenance. No fitted transform for new
   observations exists; means/coefficients for held-out prediction are absent. */
static void cca_separate_json(FILE *fp, const THD_cca_separate *fit, char ***znames)
{
   int b,j;
   fprintf(fp,",\"covariance_denominator_x\":%d,\"covariance_denominator_y\":%d,"
           "\"covariance_denominator_xy\":%.17g,\"union_dimension\":%d,"
           "\"inference_status\":\"disabled_pending_validation_and_calibration\","
           "\"nuisance\":{\"method\":\"separate_space_cca\",\"basis_algorithm\":\"%s\","
           "\"scores\":\"original_row_residuals\",\"loadings\":\"residual_feature_correlations\","
           "\"permutation_axis\":\"x_residual_y_fixed\"",
           fit->x.d,fit->y.d,sqrt((double)fit->x.d*fit->y.d),fit->union_dimension,
           THD_CCA_SEPARATE_BASIS);
   for (b=0;b<2;b++) {
      const THD_cca_separate_block *s=b ? &fit->y : &fit->x;
      fprintf(fp,",\"%s\":{\"intercept\":true,\"rank_including_intercept\":%d,"
              "\"residual_dimension\":%d,\"columns\":[",b ? "y" : "x",s->nuisance_rank,s->d);
      for (j=0;j<s->nz;j++) {
         if (j) fputc(',',fp);
         THD_mva_json_string(fp,znames[b][j]);
      }
      fputs("]}",fp);
   }
   fputc('}',fp);
}

/* Distinguish nested-hypothesis validity from identifiability of CCA directions.
   A missing predecessor prevents closure even when a later raw test is defined. */
static void cca_inference_json(FILE *fp, const THD_cca_null *r)
{
   int j;
   if (!r) {
      fputs("null", fp);
      return;
   }
   fprintf(fp,
           "{\"method\":\"unrestricted_sequential_cca\",\"statistic\":\"log_wilks\","
           "\"hypothesis\":\"rho_k_through_K_are_zero\",\"correction\":\"closed_testing_cumulative_"
           "max\","
           "\"n_arrangements\":%d,\"is_exact\":%s,\"observed_statistics\":",
           r->nperm, r->is_exact ? "true" : "false");
   THD_mva_json_doubles(fp, r->statistics, r->k);
   fputs(",\"p_uncorrected\":", fp);
   THD_mva_json_doubles(fp, r->p, r->k);
   fputs(",\"p_fwer\":", fp);
   THD_mva_json_doubles(fp, r->p_fwer, r->k);
   fputs(",\"exceedance_counts\":[", fp);
   for (j = 0; j < r->k; j++)
      fprintf(fp, "%s%d", j ? "," : "", r->count[j]);
   fputs("],\"test_flags\":[", fp);
   for (j = 0; j < r->k; j++)
      fprintf(fp, "%s%d", j ? "," : "", r->test_flags[j]);
   fputs("],\"test_flag_meanings\":{\"1\":\"tail splits observed tied cluster\","
         "\"2\":\"observed structural or near-unit correlation\",\"4\":\"closure blocked by "
         "earlier undefined test\"}}",
         fp);
}

/* Write the full tested family and every null statistic, retaining undefined
   entries. Counts include identity; tables never imply voxelwise significance. */
static void cca_inference_tables(FILE *summary, FILE *nulls, const THD_cca_null *r)
{
   int j, ip;
   fputs("# H_k: population correlations k..K are zero; use p_fwer for the ordered family.\n"
         "# Columns: hypothesis rho log_wilks count p_uncorrected p_fwer raw_valid closed_valid "
         "test_flags\n",
         summary);
   for (j = 0; j < r->k; j++)
      fprintf(summary, "%d %.17g %.17g %d %.17g %.17g %d %d %d\n", j + 1, r->rho[j],
              r->statistics[j], r->count[j], r->p[j], r->p_fwer[j], isfinite(r->p[j]) ? 1 : 0,
              isfinite(r->p_fwer[j]) ? 1 : 0, r->test_flags[j]);
   fputs("# Columns: arrangement", nulls);
   for (j = 0; j < r->k; j++)
      fprintf(nulls, " H%d_log_wilks", j + 1);
   fputc('\n', nulls);
   for (ip = 0; ip < r->nperm; ip++) {
      fprintf(nulls, "%d", ip + 1);
      for (j = 0; j < r->k; j++)
         fprintf(nulls, " %.17g", r->statistics[(size_t)ip * r->k + j]);
      fputc('\n', nulls);
   }
}

/* Record CCA's training transforms and original-feature coordinates. Group and
   Condition labels are metadata only: this estimator pools rows equally. */
static void cca_provenance(FILE *fp, const THD_cca_model *m, const THD_sampleset *ss,
                           const THD_pls_design *design, const intvec *vox, char **behav,
                           char **groups, char **conditions, const THD_mva_permutations *perm,
                           const THD_cca_null *test, const THD_cca_partial *partial, char **znames,
                           const THD_cca_rows *cluster, const cca_cluster_options *cluster_opt,
                           const THD_cca_separate *separate, char ***separate_names,
                           int argc, char **argv)
{
   int i;
   fputs("{\"method\":\"cca\",\"inference\":", fp);
   cca_inference_json(fp, test);
   if (perm)
      fprintf(fp,
              ",\"permutation\":{\"engine\":\"%s\",\"n_arrangements\":%d,"
              "\"is_exact\":%s,\"draws_requested\":%d,\"seed\":%d,\"group_size\":%lld,"
              "\"exchangeability\":\"%s\"}",
              THD_MVA_PERM_ENGINE, perm->nperm, perm->is_exact ? "true" : "false", perm->draws,
              perm->seed, perm->group_size,
              cluster ? (cluster->nc ? "whole residual clusters, fixed roles" : "whole original clusters, fixed roles")
                      : separate ? "unvalidated X residual coordinates; Y fixed"
                      : partial ? "unrestricted residual coordinates" : "unrestricted independent rows");
   fprintf(fp,",\"centering\":\"%s\",\"row_weighting\":\"equal\",\"covariance_denominator\":",
           separate ? "separate_nuisance_residual_spaces" : partial ? "common_nuisance_residual_coordinates" : "pooled");
   if (separate) fputs("null",fp);
   else fprintf(fp,"%d",m->df);
   fprintf(fp,
           ",\"n\":%d,\"p\":%d,\"q\":%d,\"components\":%d,"
           "\"rank_x\":%d,\"rank_y\":%d,\"retained_x\":%d,\"retained_y\":%d,"
           "\"pca_x_requested\":%d,\"pca_y_requested\":%d,\"forced_unit_correlations\":%d,"
           "\"rank_tol\":%.17g,\"gap_tol\":%.17g,\"program_version\":\"%s\",\"afni_version\":",
           ss->nsample, m->p,
           m->q, m->k, m->rank_x, m->rank_y, m->rx, m->ry, m->pca_x, m->pca_y, m->forced,
           m->rank_tol, THD_CCA_GAP_TOL, separate ? "C1" : CCA_CLASSICAL_VERSION);
   THD_mva_json_string(fp, AFNI_VERSION_LABEL);
   if (separate) cca_separate_json(fp,separate,separate_names);
   if (cluster) cca_cluster_json(fp,cluster,cluster_opt);
   if (partial && !cluster) {
      fprintf(
          fp,
          ",\"nuisance\":{\"method\":\"partial_cca_huh_jhun\",\"basis_algorithm\":\"householder_"
          "v1\","
          "\"intercept\":true,\"rank_including_intercept\":%d,\"residual_dimension\":%d,"
          "\"scores\":\"original_row_residuals\",\"loadings\":\"residual_feature_correlations\","
          "\"permutation_axis\":\"residual_coordinates\",\"columns\":[",
          partial->nuisance_rank, partial->d);
      for (i = 0; i < partial->nz; i++) {
         if (i)
            fputc(',', fp);
         THD_mva_json_string(fp, znames[i]);
      }
      fputs("]}", fp);
   }
   fputs(",\"rho\":", fp);
   THD_mva_json_doubles(fp, m->rho, m->k);
   fputs(",\"mode_flags\":[", fp);
   for (i = 0; i < m->k; i++)
      fprintf(fp, "%s%d", i ? "," : "", m->flags[i]);
   fputs("],\"flag_meanings\":{\"1\":\"zero correlation\",\"2\":\"tied correlation\"}", fp);
   fputs(",\"x_mean\":", fp);
   if (separate) fputs("null",fp);
   else THD_mva_json_doubles(fp, m->xmean, m->p);
   fputs(",\"y_mean\":", fp);
   if (separate) fputs("null",fp);
   else THD_mva_json_doubles(fp, m->ymean, m->q);
   fputs(",\"x_sd\":", fp);
   THD_mva_json_doubles(fp, m->xsd, m->p);
   fputs(",\"y_sd\":", fp);
   THD_mva_json_doubles(fp, m->ysd, m->q);
   fputs(",\"x_weights\":", fp);
   THD_mva_json_doubles(fp, m->xweight, m->p * m->k);
   fputs(",\"y_weights\":", fp);
   THD_mva_json_doubles(fp, m->yweight, m->q * m->k);
   fputs(",\"x_loadings\":", fp);
   THD_mva_json_doubles(fp, m->xloading, m->p * m->k);
   fputs(",\"y_loadings\":", fp);
   THD_mva_json_doubles(fp, m->yloading, m->q * m->k);
   fputs(",\"feature_voxel_indices\":[", fp);
   for (i = 0; i < m->p; i++)
      fprintf(fp, "%s%d", i ? "," : "", vox->ar[i]);
   fputs("],\"behaviors\":[", fp);
   for (i = 0; i < m->q; i++) {
      if (i)
         fputc(',', fp);
      THD_mva_json_string(fp, behav[i]);
   }
   fputs("],\"inputs\":[", fp);
   for (i = 0; i < ss->nsample; i++) {
      int cell = design ? design->row_cell[i] : 0;
      if (i)
         fputc(',', fp);
      fprintf(fp, "{\"row\":%d,\"brick\":%d,\"dataset\":", i + 1, ss->sample_brick[i]);
      THD_mva_json_string(fp, cluster ? cluster->source[i] : DSET_HEADNAME(ss->dset[ss->sample_dset[i]]));
      fputs(",\"subject\":", fp);
      THD_mva_json_string(fp, ss->subject_label[ss->subject[i]]);
      fputs(",\"group\":", fp);
      THD_mva_json_string(fp, groups[design ? cell / design->ncondition : 0]);
      fputs(",\"condition\":", fp);
      if (cluster) {
         int column = THD_datatable_column(ss->metadata,"Condition");
         THD_mva_json_string(fp,column < 0 ? "All" : DT_CELL(ss->metadata,ss->table_row[i],column));
         fputs(",\"sample\":",fp); THD_mva_json_string(fp,cluster->sample[i]);
         fprintf(fp,",\"table_row\":%d,\"canonical_row\":%d,\"cluster\":",
                 cluster->table_row[i]+1,cluster->canonical_of[i]+1);
         THD_mva_json_string(fp,cluster->index->level[0][cluster->canonical_of[i]/cluster->m]);
         fputs(",\"member_role\":",fp);
         THD_mva_json_string(fp,cluster->index->level[1][cluster->canonical_of[i]%cluster->m]);
      } else THD_mva_json_string(fp, conditions[cell % design->ncondition]);
      fputc('}', fp);
   }
   fputs("],\"command\":[", fp);
   for (i = 0; i < argc; i++) {
      if (i)
         fputc(',', fp);
      THD_mva_json_string(fp, argv[i]);
   }
   fputs("]}\n", fp);
}

/* Write descriptive CCA correlations, both score blocks and behavioral weights.
   Undefined structure loadings remain NaN in text, with explicit validity. */
static void cca_tables(FILE **fp, const THD_cca_model *m, int nscore, const double *xs,
                       const double *ys)
{
   int i, j, k;
   fputs("# Columns: component canonical_correlation mode_flags\n", fp[1]);
   for (k = 0; k < m->k; k++)
      fprintf(fp[1], "%d %.17g %d\n", k + 1, m->rho[k], m->flags[k]);
   fputs("# Columns: row", fp[2]);
   for (k = 0; k < m->k; k++)
      fprintf(fp[2], " X%d", k + 1);
   for (k = 0; k < m->k; k++)
      fprintf(fp[2], " Y%d", k + 1);
   fputc('\n', fp[2]);
   for (i = 0; i < nscore; i++) {
      fprintf(fp[2], "%d", i + 1);
      for (k = 0; k < m->k; k++)
         fprintf(fp[2], " %.17g", xs[(size_t)i * m->k + k]);
      for (k = 0; k < m->k; k++)
         fprintf(fp[2], " %.17g", ys[(size_t)i * m->k + k]);
      fputc('\n', fp[2]);
   }
   fputs("# Columns: behavior_index component weight structure_loading loading_valid\n", fp[3]);
   for (j = 0; j < m->q; j++)
      for (k = 0; k < m->k; k++) {
         size_t a = (size_t)j * m->k + k;
         fprintf(fp[3], "%d %d %.17g %.17g %d\n", j + 1, k + 1, m->yweight[a], m->yloading[a],
                 isfinite(m->yloading[a]) ? 1 : 0);
      }
}

/* Prepare CCA maps in input geometry. The loading validity mask identifies
   constant features; mode identifiability is reported separately in the tables. */
static void cca_maps(const THD_cca_model *m, THD_3dim_dataset *ref, const intvec *vox,
                     const char *stem, const char *ext, char **names, THD_3dim_dataset **maps,
                     int argc, char **argv)
{
   const char *suffix[] = {".cca_weight", ".cca_loading", ".cca_loading_valid", ".cca_mask"};
   const char *label[] = {"weight", "loading", "loading_valid", "mask"};
   int index, k, j;
   char bricklabel[64];
   for (index = 0; index < 4; index++) {
      int count = index == 3 ? 1 : m->k;
      names[index] = THD_mva_path_name(stem, suffix[index], ext);
      maps[index] = THD_mva_new_map(PROGRAM, ref, names[index], count, argc, argv);
      for (k = 0; k < count; k++) {
         snprintf(bricklabel, sizeof(bricklabel), "CCA%d_%s", k + 1, label[index]);
         THD_mva_map_brick(maps[index], k, bricklabel);
         for (j = 0; j < m->p; j++) {
            size_t a = (size_t)j * m->k + k;
            double value;
            if (index == 0)
               value = m->xweight[a];
            else if (index == 1)
               value = isfinite(m->xloading[a]) ? m->xloading[a] : 0;
            else if (index == 2)
               value = isfinite(m->xloading[a]);
            else
               value = 1;
            if (!isfinite(value) || fabs(value) > FLT_MAX)
               ERROR_exit(PROGRAM ": CCA output exceeds float range");
            ((float *)DSET_ARRAY(maps[index], k))[vox->ar[j]] = (float)value;
         }
      }
   }
}

/* Fit CCA with optional independent-row or whole-cluster inference and preflight outputs. Numerical
   work and frozen training projections live in the shared CCA API. */
static void cca_run(const THD_sampleset *ss, const THD_pls_design *design, const float *x,
                    const float *y, const intvec *vox, char **behav, int q, const char *prefix,
                    const char *pca_x, const char *pca_y, double tol, char **groups,
                    char **conditions, THD_mva_permutations *perm, int perm_test,
                    const char *perm_save, const char *perm_load, const char *nuisance,
                    const char *nuisance_x, const char *nuisance_y,
                    const cca_cluster_options *cluster_opt, int argc, char **argv)
{
   char err[512], *stem, *names[7], *mapnames[4];
   const char *ext, *suffix[] = {".cca.json", ".cca.1D",           ".cca_scores.1D",
                                 ".cca_y.1D", ".cca_inference.1D", ".cca_permutation.1D"};
   THD_3dim_dataset *maps[4];
   FILE *fp[7];
   double *xs, *ys;
   int i, ntext = (perm_test ? 6 : 4) + (cluster_opt != NULL);
   THD_cca_rows *cluster = NULL;
   THD_cca_null *test = NULL;
   THD_cca_partial *partial = NULL;
   THD_cca_separate *separate = NULL;
   /* Borrowed rendering view ONLY: no common df or reusable projection model.
      Never pass this view to a numerical fit/project/test/free API. */
   THD_cca_model separate_view = {0};
   float *sz[2] = {NULL,NULL};
   char **snames[2] = {NULL,NULL};
   int snz[2] = {0,0};
   THD_cca_model *m;
   float *z = NULL;
   char **znames = NULL;
   int nz = 0, px = pca_x ? THD_mva_decimal_integer(pca_x, 1, "-cca_pca_x") : 0;
   int py = pca_y ? THD_mva_decimal_integer(pca_y, 1, "-cca_pca_y") : 0;
   if (nuisance_x || nuisance_y) {
      const char *spec[2] = {nuisance_x,nuisance_y};
      if (perm_test || cluster_opt || nuisance)
         ERROR_exit(PROGRAM ": separate nuisance supports descriptive independent-row fitting only");
      for (i=0;i<2;i++) if (spec[i]) {
         snames[i] = THD_mva_comma_items(spec[i],&snz[i],i ? "-nuisance_y" : "-nuisance_x");
         sz[i] = THD_sampleset_numeric_columns(ss,(const char *const *)snames[i],snz[i],err,sizeof(err));
         if (!sz[i]) ERROR_exit(PROGRAM ": %s",err);
      }
      separate = THD_cca_separate_fit(x,y,sz[0],sz[1],ss->nsample,vox->nar,q,snz[0],snz[1],px,py,tol,err,sizeof(err));
      if (!separate) ERROR_exit(PROGRAM ": %s",err);
      m = &separate_view;
      m->n=separate->n; m->p=separate->x.p; m->q=separate->y.p; m->k=separate->k;
      m->rank_x=separate->x.rank; m->rank_y=separate->y.rank;
      m->rx=separate->x.retained; m->ry=separate->y.retained;
      m->pca_x=px; m->pca_y=py; m->forced=separate->forced; m->rank_tol=tol;
      m->rho=separate->rho; m->flags=separate->flags;
      m->xsd=separate->x.sd; m->ysd=separate->y.sd;
      m->xweight=separate->x.weight; m->yweight=separate->y.weight;
      m->xloading=separate->x.loading; m->yloading=separate->y.loading;
      if (perm) {
         THD_mva_permutation_build(perm,design,separate->x.d);
         if (perm_load) {
            FILE *input=fopen(perm_load,"rb");
            if (!input) ERROR_exit(PROGRAM ": cannot reopen separate nuisance replay");
            cca_separate_text(input,1,perm,separate,sz,snames,ss,vox,behav,groups,conditions);
            if (fclose(input)) ERROR_exit(PROGRAM ": cannot close separate nuisance replay");
         }
         INFO_message(PROGRAM ": candidate X residual maps only; separate nuisance inference is disabled");
      }
   } else if (cluster_opt) {
      cluster = cca_cluster_prepare(ss,x,y,vox,behav,q,px,py,tol,cluster_opt);
      m = cluster->fit->model;
      partial = cluster->fit->partial; /* borrowed; cluster owns the fit */
      if (perm) {
         if (perm_load) {
            FILE *input = fopen(perm_load,"rb");
            if (!input) ERROR_exit(PROGRAM ": cannot open cluster replay %s",perm_load);
            THD_cca_rows_load(cluster,input);
            if (fclose(input)) ERROR_exit(PROGRAM ": cannot close cluster replay");
         } else THD_cca_rows_generate(cluster,perm->draws,perm->seed,perm->exact_requested);
         perm = &cluster->permutations;
      }
   } else if (nuisance) {
      znames = THD_mva_comma_items(nuisance, &nz, "-nuisance");
      z = THD_sampleset_numeric_columns(ss, (const char *const *)znames, nz, err, sizeof(err));
      if (!z)
         ERROR_exit(PROGRAM ": %s", err);
      partial =
          THD_cca_partial_fit(x, y, z, ss->nsample, vox->nar, q, nz, px, py, tol, err, sizeof(err));
      if (!partial)
         ERROR_exit(PROGRAM ": %s", err);
      m = partial->model;
      if (perm) {
         THD_mva_permutation_build(perm, design, partial->d);
         if (perm_load) {
            FILE *input = fopen(perm_load, "rb");
            if (!input)
               ERROR_exit(PROGRAM ": cannot reopen residual-coordinate replay");
            cca_residual_text(input, 1, perm, partial, z, znames, ss, groups, conditions);
            if (fclose(input))
               ERROR_exit(PROGRAM ": cannot close residual-coordinate replay");
         }
         INFO_message(PROGRAM ": %d residual dimensions; %d %s arrangements including identity",
                      partial->d, perm->nperm, perm->is_exact ? "exact" : "Monte Carlo");
      }
   } else
      m = THD_cca_fit(x, y, ss->nsample, vox->nar, q, px, py, tol, err, sizeof(err));
   if (!m)
      ERROR_exit(PROGRAM ": %s", err);
   if (m->k > 32760 || m->p > INT_MAX / m->k || m->q > INT_MAX / m->k)
      ERROR_exit(PROGRAM ": CCA dimensions exceed output limits");
   if (m->forced)
      WARNING_message(
          PROGRAM
          ": CCA retained ranks force at least %d unit correlations; "
          "these are structural, not evidence of association. Consider prespecified PCA caps.",
          m->forced);
   if (cluster) THD_cca_rows_scores(cluster,&xs,&ys);
   else {
      xs = THD_mva_allocate((size_t)ss->nsample * m->k, sizeof(double));
      ys = THD_mva_allocate((size_t)ss->nsample * m->k, sizeof(double));
      if (!(separate ? THD_cca_separate_scores(separate,xs,ys,err,sizeof(err))
                    : partial ? THD_cca_partial_scores(partial, xs, ys, err, sizeof(err))
                    : THD_cca_project(m, x, y, m->n, xs, ys, err, sizeof(err))))
         ERROR_exit(PROGRAM ": %s", err);
   }
   if (perm_test) {
      test = cluster ? THD_cca_cluster_test(cluster->fit,perm->nperm,perm->rows,perm->is_exact,err,sizeof(err))
             : partial ? THD_cca_partial_test(partial, perm->nperm, perm->rows, perm->is_exact, err,
                                            sizeof(err))
                     : THD_cca_permutation_test(x, y, m->n, m->p, m->q, m->pca_x, m->pca_y, tol,
                                                perm->nperm, perm->rows, perm->is_exact, err,
                                                sizeof(err));
      if (!test)
         ERROR_exit(PROGRAM ": %s", err);
      for (i = 0; i < test->k; i++)
         if (test->test_flags[i])
            WARNING_message(PROGRAM
                            ": CCA hypothesis %d has undefined inference (flags=%d); see -help",
                            i + 1, test->test_flags[i]);
   }
   THD_mva_output_prefix(prefix, &stem, &ext);
   for (i = 0; i < ntext; i++) {
      names[i] = THD_mva_path_name(stem, cluster && i == ntext-1 ? ".cca_rows.1D" : suffix[i], "");
      if (THD_is_file(names[i]))
         ERROR_exit(PROGRAM ": output already exists: %s", names[i]);
   }
   cca_maps(m, ss->dset[0], vox, stem, ext, mapnames, maps, argc, argv);
   THD_mva_check_index_output(perm_save, ntext, names, 4, mapnames, maps);
   if (perm_save) {
      FILE *out = THD_mva_new_text(perm_save);
      if (cluster) THD_cca_rows_save(cluster,out);
      else if (separate)
         cca_separate_text(out,0,perm,separate,sz,snames,ss,vox,behav,groups,conditions);
      else if (partial)
         cca_residual_text(out, 0, perm, partial, z, znames, ss, groups, conditions);
      else
         THD_mva_permutation_text(out, 0, perm, design, ss, groups, conditions);
      THD_mva_close_text(out, perm_save);
   }
   for (i = 0; i < ntext; i++)
      fp[i] = THD_mva_new_text(names[i]);
   cca_provenance(fp[0], m, ss, design, vox, behav, groups, conditions, perm, test, partial, znames,
                  cluster, cluster_opt, separate, snames, argc, argv);
   if (cluster) cca_cluster_table(fp[ntext-1],cluster);
   cca_tables(fp, m, ss->nsample, xs, ys);
   if (test)
      cca_inference_tables(fp[4], fp[5], test);
   for (i = 0; i < ntext; i++) {
      THD_mva_close_text(fp[i], names[i]);
      free(names[i]);
   }
   for (i = 0; i < 4; i++) {
      THD_mva_write_map(maps[i], mapnames[i]);
      free(mapnames[i]);
   }
   INFO_message(PROGRAM ": CCA: %d rows, retained ranks %d/%d, %d pairs; %s", ss->nsample, m->rx,
                m->ry, m->k, test ? (cluster ? "whole-cluster sequential tests" : "unrestricted sequential tests") : "descriptive fit only");
   THD_cca_null_free(test);
   free(stem);
   free(xs);
   free(ys);
   if (cluster) THD_cca_rows_free(cluster);
   else if (separate) THD_cca_separate_free(separate);
   else if (partial)
      THD_cca_partial_free(partial);
   else
      THD_cca_free(m);
   free(z);
   for (i = 0; i < nz; i++)
      free(znames[i]);
   free(znames);
   for (i=0;i<2;i++) {
      free(sz[i]);
      THD_sampleset_free_levels(snames[i],snz[i]);
   }
}
/* Read one bounded whitespace-delimited token. No comments, quoting or ignored
   suffixes: an overlong token or unexpected EOF rejects the complete plan. */
static void cca_ridge_word(FILE *fp, char *word)
{
   int c, n = 0;
   do {
      c = fgetc(fp);
   } while (c != EOF && isspace((unsigned char)c));
   while (c != EOF && !isspace((unsigned char)c)) {
      if (c == 0)
         ERROR_exit(PROGRAM ": NUL byte in ridge plan token");
      if (n == 255)
         ERROR_exit(PROGRAM ": ridge plan token exceeds 255 bytes");
      word[n++] = (char)c;
      c = fgetc(fp);
   }
   if (!n || ferror(fp))
      ERROR_exit(PROGRAM ": incomplete/unreadable ridge plan");
   word[n] = '\0';
}
/* Decimal counts are bounded before allocation; total row storage is bounded
   separately because one parent may contain almost all table rows. */
static int cca_ridge_count(FILE *fp, int maximum)
{
   char word[256];
   int value;
   cca_ridge_word(fp, word);
   value = THD_mva_decimal_integer(word, 1, "ridge plan count");
   if (value > maximum)
      ERROR_exit(PROGRAM ": ridge plan count exceeds %d", maximum);
   return value;
}
/* The public version-1 plan declares the ordered alpha pairs and every inner
   parent/row/fold. Numerical and identity checks remain in the shared evaluator.
   This CLI reader owns the returned grid and strings until evaluation finishes. */
static THD_cca_ridge_inner_spec *cca_ridge_read_plan(const char *path, int nrow, int *np, int *nc,
                                                     double **grid)
{
   FILE *fp = fopen(path, "rb");
   THD_cca_ridge_inner_spec *v;
   int f, i, c;
   size_t rows = 0;
   char word[256], *end;
   if (!fp)
      ERROR_exit(PROGRAM ": cannot open ridge plan %s", path);
   cca_ridge_word(fp, word);
   if (strcmp(word, "3dCCA_RIDGE_PLAN"))
      ERROR_exit(PROGRAM ": bad ridge plan magic");
   cca_ridge_word(fp, word);
   if (strcmp(word, "1"))
      ERROR_exit(PROGRAM ": unsupported ridge plan version");
   *np = cca_ridge_count(fp, 128);
   *nc = cca_ridge_count(fp, 128);
   *grid = THD_mva_allocate((size_t)*nc * 2, sizeof(double));
   for (i = 0; i < *nc * 2; i++) {
      cca_ridge_word(fp, word);
      errno = 0;
      (*grid)[i] = strtod(word, &end);
      if (errno || end == word || *end || !isfinite((*grid)[i]) || (*grid)[i] < 0)
         ERROR_exit(PROGRAM ": ridge alpha must be finite, nonnegative and representable");
   }
   v = THD_mva_allocate(*np, sizeof(*v));
   for (f = 0; f < *np; f++) {
      char **ids, **assign, **levels;
      cca_ridge_word(fp, word);
      v[f].parent = THD_mva_allocate(strlen(word) + 1, 1);
      strcpy((char *)v[f].parent, word);
      v[f].n = cca_ridge_count(fp, nrow);
      v[f].nlevels = cca_ridge_count(fp, 128);
      rows += (size_t)v[f].n;
      if (rows > 262144)
         ERROR_exit(PROGRAM ": ridge plan exceeds 262144 total parent rows");
      ids = THD_mva_allocate(v[f].n, sizeof(char *));
      assign = THD_mva_allocate(v[f].n, sizeof(char *));
      levels = THD_mva_allocate(v[f].nlevels, sizeof(char *));
      for (i = 0; i < v[f].nlevels; i++) {
         cca_ridge_word(fp, word);
         levels[i] = THD_mva_allocate(strlen(word) + 1, 1);
         strcpy(levels[i], word);
      }
      for (i = 0; i < v[f].n; i++) {
         cca_ridge_word(fp, word);
         ids[i] = THD_mva_allocate(strlen(word) + 1, 1);
         strcpy(ids[i], word);
         cca_ridge_word(fp, word);
         assign[i] = THD_mva_allocate(strlen(word) + 1, 1);
         strcpy(assign[i], word);
      }
      v[f].row_ids = (const char *const *)ids;
      v[f].assignment = (const char *const *)assign;
      v[f].levels = (const char *const *)levels;
   }
   do {
      c = fgetc(fp);
   } while (c != EOF && isspace((unsigned char)c));
   if (c != EOF || ferror(fp))
      ERROR_exit(PROGRAM ": unexpected trailing ridge plan content");
   if (fclose(fp))
      ERROR_exit(PROGRAM ": cannot close ridge plan");
   return v;
}
/* Free the CLI-owned plan after the evaluator has copied its entire binding. */
static void cca_ridge_free_plan(THD_cca_ridge_inner_spec *v, int np)
{
   int f;
   for (f = 0; f < np; f++) {
      free((void *)v[f].parent);
      THD_sampleset_free_levels((char **)v[f].row_ids, v[f].n);
      THD_sampleset_free_levels((char **)v[f].assignment, v[f].n);
      THD_sampleset_free_levels((char **)v[f].levels, v[f].nlevels);
   }
   free(v);
}
/* Evaluate before creating output, and verify a replay through EOF before any
   write. Failed numerical trials are evidence, not reasons to try a fallback. */
static void cca_ridge_cli(const THD_cca_eval_spec *s, const char *prefix, const char *path,
                          const char *load)
{
   THD_cca_ridge_nested_spec spec = {0};
   THD_cca_ridge_nested *r;
   THD_cca_ridge_inner_spec *inner;
   double *grid;
   char *stem, *name, err[512];
   const char *ext;
   FILE *fp;
   int f;
   spec.outer = *s;
   inner = cca_ridge_read_plan(path, s->samples->nsample, &spec.nparent, &spec.ncandidate, &grid);
   spec.inner = inner;
   spec.grid = grid;
   THD_mva_output_prefix(prefix, &stem, &ext);
   name = THD_mva_allocate(strlen(stem) + 32, 1);
   sprintf(name, "%s.cca_ridge.json", stem);
   if (THD_is_file(name) || THD_mva_same_output(name, path) || (load && THD_mva_same_output(name, load)))
      ERROR_exit(PROGRAM ": ridge output already exists or collides with input: %s", name);
   r = THD_cca_ridge_nested_evaluate(&spec, err, sizeof(err));
   if (!r)
      ERROR_exit(PROGRAM ": %s", err);
   if (load) {
      fp = fopen(load, "rb");
      if (!fp)
         ERROR_exit(PROGRAM ": cannot open ridge replay %s", load);
      if (!THD_cca_ridge_nested_replay(r, fp, err, sizeof(err)))
         ERROR_exit(PROGRAM ": %s", err);
      if (fclose(fp))
         ERROR_exit(PROGRAM ": cannot close ridge replay");
   }
   fp = THD_mva_new_text(name);
   if (!THD_cca_ridge_nested_write(r, fp, err, sizeof(err)))
      ERROR_exit(PROGRAM ": %s", err);
   THD_mva_close_text(fp, name);
   for (f = 0; f < r->input->plan->nfold; f++)
      if (r->parent[f].outer.status)
         WARNING_message("M9a parent %s failed: %s", r->parent[f].parent, r->parent[f].outer.error);
   INFO_message("M9a wrote %s: inspect candidate/outer status, flags and complete-fold coverage", name);
   THD_cca_ridge_nested_free(r);
   cca_ridge_free_plan(inner, spec.nparent);
   free(grid);
   free(stem);
   free(name);
}
/* Parse only CCA controls, validate the existing table contract, then fit/export. */
/* C2 uses its own grouped evaluator and output. Group/Condition are metadata,
   not a complete-profile repeated-measures fitting design in this path. */
static void cca_evaluate_cli(const THD_sampleset *ss, const float *x, const float *y, const intvec *vox,
                             char **behav, int q, const char *prefix, const char *pca_x,
                             const char *pca_y, const char *nuisance, double tol, const char *unit,
                             const char *fold, const char *order, int fixed, const char *modes,
                             const char *load, const char *ridge_plan, const char *ridge_load)
{
   THD_cca_eval_spec s = {0};
   THD_cca_evaluation *r;
   char **xn, **zn = NULL, **levels, *stem, *name, err[512];
   const char *ext;
   FILE *fp;
   int i;
   s.samples = ss;
   s.unit_column = unit;
   s.fold_column = fold;
   s.fixed = fixed;
   s.rank_tol = tol;
   s.px = pca_x ? THD_mva_decimal_integer(pca_x, 1, "-cca_pca_x") : 0;
   s.py = pca_y ? THD_mva_decimal_integer(pca_y, 1, "-cca_pca_y") : 0;
   s.modes = THD_mva_decimal_integer(modes, 1, "-eval_modes");
   levels = THD_mva_comma_items(fixed ? "train,test" : order, &s.nlevels, "-eval_order");
   s.levels = (const char *const *)levels;
   if (nuisance)
      zn = THD_mva_comma_items(nuisance, &s.nz, "-nuisance");
   s.znames = (const char *const *)zn;
   xn = THD_mva_allocate(vox->nar, sizeof(char *));
   for (i = 0; i < vox->nar; i++) {
      char label[48];
      snprintf(label, sizeof(label), "voxel_%d", vox->ar[i]);
      xn[i] = strdup(label);
      if (!xn[i])
         ERROR_exit(PROGRAM ": cannot copy voxel identity");
   }
   s.x = (THD_cca_labeled_matrix){ss->nsample, vox->nar, x, (const char *const *)ss->sample_label,
                                  (const char *const *)xn};
   s.y = (THD_cca_labeled_matrix){ss->nsample, q, y, (const char *const *)ss->sample_label,
                                  (const char *const *)behav};
   if (ridge_plan)
      cca_ridge_cli(&s, prefix, ridge_plan, ridge_load);
   else {
      THD_mva_output_prefix(prefix, &stem, &ext);
      name = THD_mva_allocate(strlen(stem) + 32, 1);
      sprintf(name, "%s.cca_eval.json", stem);
      if (THD_is_file(name) || (load && THD_mva_same_output(name, load)))
         ERROR_exit(PROGRAM ": evaluation output already exists or collides with replay: %s", name);
      r = THD_cca_evaluate(&s, err, sizeof(err));
      if (!r)
         ERROR_exit(PROGRAM ": %s", err);
      if (load) {
         fp = fopen(load, "rb");
         if (!fp)
            ERROR_exit(PROGRAM ": cannot open evaluation replay %s", load);
         if (!THD_cca_evaluation_replay(r, fp, err, sizeof(err)))
            ERROR_exit(PROGRAM ": %s", err);
         if (fclose(fp))
            ERROR_exit(PROGRAM ": cannot close evaluation replay");
      }
      fp = THD_mva_new_text(name);
      if (!THD_cca_evaluation_write(r, fp, err, sizeof(err)))
         ERROR_exit(PROGRAM ": %s", err);
      THD_mva_close_text(fp, name);
      for (i = 0; i < r->plan->nfold; i++)
         if (r->fold[i].status)
            WARNING_message("C2 fold %s failed: %s", r->plan->name[i], r->fold[i].error);
      INFO_message("C2 wrote %s: inspect fold status, metric flags and complete-fold coverage", name);
      THD_cca_evaluation_free(r);
      free(stem);
      free(name);
   }
   THD_sampleset_free_levels(xn, vox->nar);
   THD_sampleset_free_levels(zn, s.nz);
   THD_sampleset_free_levels(levels, s.nlevels);
}
int main(int argc, char **argv)
{
   char *method = NULL, *mode = NULL, *behavior = NULL, *prefix = NULL, *maskname = NULL;
   char *pca_x = NULL, *pca_y = NULL, *nuisance = NULL, *tolerance = NULL;
   char *nuisance_x = NULL, *nuisance_y = NULL;
   int separate = 0;
   char *eval_unit=NULL, *eval_fold=NULL, *eval_order=NULL, *eval_modes=NULL, *eval_load=NULL;
   int eval_fixed=0, evaluation=0;
   char *ridge_plan=NULL,*ridge_load=NULL;
   char *perm_count = NULL, *perm_seed = NULL, *perm_save = NULL, *perm_load = NULL;
   char **behav, **groups, **conditions, err[512];
   int nopt = 1, nused, i, j, q, ng, nc, *group, *condition;
   int perm_exact = 0, perm_test = 0;
   double tol = THD_CCA_RANK_TOL;
   THD_mva_permutations permutations = {0}, *perm = NULL;
   THD_datatable *table = NULL;
   THD_sampleset *ss;
   THD_sampleset_columns cols = {"Subj", NULL, NULL, NULL, NULL};
   THD_pls_design *design = NULL;
   cca_cluster_options cluster = {0};
   THD_3dim_dataset *maskset = NULL;
   float *x, *y;
   byte *mask;
   intvec vox;
   mainENTRY("3dCCA main");
   machdep();
   if (argc == 1) {
      help();
      return 0;
   }
   for (i = 1; i < argc; i++)
      if (!strcmp(argv[i], "-help") || !strcmp(argv[i], "-h")) {
         help();
         return 0;
      }
   if (argc == 2 && !strcmp(argv[1], "-ver")) {
      printf("3dCCA %s %s\n", CCA_VERSION, AFNI_VERSION_LABEL);
      return 0;
   }
   while (nopt < argc) {
      char *opt = argv[nopt++], **dest = NULL;
      for (j = 0; options[j] && strcmp(opt, options[j]); j++) {
      }
      if (!options[j])
         ERROR_exit(PROGRAM ": unknown/unsupported option %s", opt);
      if (!strcmp(opt,"-eval_fixed")) {
         if (eval_fixed) ERROR_exit(PROGRAM ": duplicate -eval_fixed");
         eval_fixed=1;continue;
      }
      if (!strcmp(opt,"-cluster_intercepts")) {
         if (cluster.intercepts) ERROR_exit(PROGRAM ": duplicate -cluster_intercepts");
         cluster.intercepts = 1;
         continue;
      }
      if (!strcmp(opt, "-permute_test")) {
         if (perm_test)
            ERROR_exit(PROGRAM ": duplicate -permute_test");
         perm_test = 1;
         continue;
      }
      if (!strcmp(opt, "-permute_exact")) {
         if (perm_exact)
            ERROR_exit(PROGRAM ": duplicate -permute_exact");
         perm_exact = 1;
         continue;
      }
      if (nopt >= argc)
         ERROR_exit(PROGRAM ": missing argument after %s", opt);
      if (!strcmp(opt, "-dataTable") || !strcmp(opt, "-dataTableFile")) {
         if (table)
            ERROR_exit(PROGRAM ": give exactly one data table");
         if (!strcmp(opt, "-dataTableFile"))
            table = THD_read_datatable_file(argv[nopt++]);
         else {
            table = THD_read_datatable_args(argc, argv, nopt, options, &nused);
            nopt += nused;
         }
         if (!table)
            ERROR_exit(PROGRAM ": cannot read data table");
         continue;
      }
      if (!strcmp(opt, "-behav"))
         dest = &behavior;
      else if (!strcmp(opt, "-mask"))
         dest = &maskname;
      else if (!strcmp(opt, "-prefix"))
         dest = &prefix;
      else if (!strcmp(opt, "-rank_tol"))
         dest = &tolerance;
      else if (!strcmp(opt, "-cca_pca_x"))
         dest = &pca_x;
      else if (!strcmp(opt, "-cca_pca_y"))
         dest = &pca_y;
      else if (!strcmp(opt, "-nuisance"))
         dest = &nuisance;
      else if (!strcmp(opt,"-nuisance_x")) dest = &nuisance_x;
      else if (!strcmp(opt,"-nuisance_y")) dest = &nuisance_y;
      else if (!strcmp(opt,"-eval_unit")) dest = &eval_unit;
      else if (!strcmp(opt,"-eval_fold")) dest = &eval_fold;
      else if (!strcmp(opt,"-eval_order")) dest = &eval_order;
      else if (!strcmp(opt,"-eval_modes")) dest = &eval_modes;
      else if (!strcmp(opt,"-eval_load")) dest = &eval_load;
      else if (!strcmp(opt,"-ridge_plan")) dest = &ridge_plan;
      else if (!strcmp(opt,"-ridge_load")) dest = &ridge_load;
      else if (!strcmp(opt,"-cluster")) dest = &cluster.column;
      else if (!strcmp(opt,"-cluster_order")) dest = &cluster.order;
      else if (!strcmp(opt,"-member_role")) dest = &cluster.role;
      else if (!strcmp(opt,"-role_order")) dest = &cluster.role_order;
      else if (!strcmp(opt,"-row_id")) dest = &cluster.row_id;
      else if (!strcmp(opt,"-cluster_nuisance")) dest = &cluster.nuisance;
      else if (!strcmp(opt,"-cluster_drop")) dest = &cluster.drop;
      else if (!strcmp(opt, "-permute"))
         dest = &perm_count;
      else if (!strcmp(opt, "-permute_seed"))
         dest = &perm_seed;
      else if (!strcmp(opt, "-permute_save"))
         dest = &perm_save;
      else if (!strcmp(opt, "-permute_load"))
         dest = &perm_load;
      else if (!strcmp(opt, "-method"))
         dest = &method;
      else if (!strcmp(opt, "-mode"))
         dest = &mode;
      else
         ERROR_exit(PROGRAM ": unknown/unsupported option %s", opt);
      if (*dest)
         ERROR_exit(PROGRAM ": duplicate option %s", opt);
      *dest = argv[nopt++];
   }
   /* Accept the old explicit selectors only as migration aliases. They cannot
      select PLS fitting or task analysis in this command. */
   if ((method && strcmp(method, "cca")) || (mode && strcmp(mode, "behavior")))
      ERROR_exit(PROGRAM ": only classical CCA and behavior mode are supported; use 3dPLS for PLS");
   if (!table || !prefix || !*prefix || !behavior)
      ERROR_exit(PROGRAM ": a data table, -behav and -prefix are required");
   if (!maskname)
      ERROR_exit(PROGRAM ": -mask DSET is required");
   if (tolerance) {
      char *end;
      errno = 0;
      tol = strtod(tolerance, &end);
      if (errno || end == tolerance || *end || !isfinite(tol) || tol <= 0 || tol >= 1)
         ERROR_exit(PROGRAM ": -rank_tol must be finite and in (0,1)");
   }
   if (table->icol_subj < 0 || table->icol_input < 0)
      ERROR_exit(PROGRAM ": Subj and InputFile columns are required");
   if (!THD_filename_ok(prefix) || strlen(prefix) > THD_MAX_PREFIX - 64)
      ERROR_exit(PROGRAM ": invalid/overlong output prefix");
   evaluation=eval_unit || eval_fold || eval_order || eval_modes || eval_load || eval_fixed || ridge_plan || ridge_load;
   separate = nuisance_x || nuisance_y;
   if (separate) {
      if (nuisance) ERROR_exit(PROGRAM ": -nuisance cannot combine with -nuisance_x/-nuisance_y");
      if (perm_test) ERROR_exit(PROGRAM ": separate nuisance inference is disabled pending validation and calibration");
      if (evaluation || cluster.column || cluster.order || cluster.role || cluster.role_order ||
          cluster.row_id || cluster.nuisance || cluster.drop || cluster.intercepts)
         ERROR_exit(PROGRAM ": separate nuisance does not support cluster, evaluation or ridge controls");
   }
   if ((ridge_load && !ridge_plan) || (ridge_plan && eval_load))
      ERROR_exit(PROGRAM ": -ridge_load requires -ridge_plan; -eval_load is only for classical C2 evaluation");
   if (evaluation) {
      if (!eval_unit || !eval_fold || !eval_modes || !cluster.row_id ||
          ((eval_order!=NULL)+eval_fixed)!=1)
         ERROR_exit(PROGRAM ": evaluation requires -eval_unit, -eval_fold, -eval_modes, -row_id and exactly one of -eval_order or -eval_fixed");
      if (cluster.column || cluster.order || cluster.role || cluster.role_order || cluster.nuisance ||
          cluster.drop || cluster.intercepts || perm_count || perm_exact || perm_seed || perm_save || perm_load || perm_test)
         ERROR_exit(PROGRAM ": evaluation cannot combine cluster/permutation controls; grouped folds do not establish exchangeability");
      cols.sample=cluster.row_id;
   }
   if (!evaluation && (cluster.column || cluster.order || cluster.role || cluster.role_order || cluster.row_id ||
       cluster.nuisance || cluster.drop || cluster.intercepts)) {
      if (!cluster.column || !cluster.order || !cluster.role || !cluster.role_order || !cluster.row_id)
         ERROR_exit(PROGRAM ": cluster mode requires -cluster, -cluster_order, -member_role, -role_order and -row_id");
      if (nuisance) ERROR_exit(PROGRAM ": -nuisance is for independent rows; use -cluster_nuisance for cluster C");
      if (cluster.intercepts && cluster.nuisance)
         ERROR_exit(PROGRAM ": -cluster_nuisance already includes role intercepts; do not combine with -cluster_intercepts");
      if (cluster.drop && !cluster.nuisance && !cluster.intercepts)
         ERROR_exit(PROGRAM ": -cluster_drop requires cluster nuisance");
      cols.sample = cluster.row_id;
   }
   behav = THD_mva_comma_items(behavior, &q, "-behav");
   ss = THD_sampleset_from_table(table, &cols, err, sizeof(err));
   THD_free_datatable(table);
   if (!ss)
      ERROR_exit(PROGRAM ": %s", err);
   THD_mva_encode_role(ss, "Group", &group, &groups, &ng);
   THD_mva_encode_role(ss, "Condition", &condition, &conditions, &nc);
   /* Reuse the complete-profile table validator; labels remain metadata for
      descriptive fits. Inference additionally requires independent single rows. */
   if (cluster.column) {
      int *row_code, *subject_code, nlabels;
      char **labels;
      if (ng != 1 || (nc != 1 && THD_datatable_column(ss->metadata,"Condition") !=
                                     THD_datatable_column(ss->metadata,cluster.role)))
         ERROR_exit(PROGRAM ": cluster mode requires one Group; varying Condition must be the declared member role");
      if (!THD_sampleset_subject_partition(ss,cluster.column,&row_code,&subject_code,&labels,&nlabels,err,sizeof(err)))
         ERROR_exit(PROGRAM ": %s",err);
      free(row_code); free(subject_code); THD_sampleset_free_levels(labels,nlabels);
   } else if (!evaluation) {
      design = THD_pls_design_create(ss->nsample, ss->nsubject, ng, nc, ss->subject, group, condition,
                                     err, sizeof(err));
      if (!design)
         ERROR_exit(PROGRAM ": %s", err);
      if ((nuisance || separate || perm_count || perm_exact || perm_seed || perm_save || perm_load || perm_test) &&
          (ng != 1 || nc != 1 || ss->nsample != ss->nsubject))
         ERROR_exit(
             PROGRAM
             ": unrestricted CCA permutations require one Group, one Condition "
             "and one independent row per subject; restricted/repeated designs are not supported");
   }
   if (perm_count || perm_exact || perm_seed || perm_save || perm_load) {
      FILE *input = NULL;
      if ((perm_count != NULL) + perm_exact + (perm_load != NULL) != 1 ||
          (perm_seed && (perm_load || perm_exact)) || (!perm_load && !perm_save))
         ERROR_exit(PROGRAM ": choose -permute N or -permute_exact with -permute_save FILE, or "
                            "-permute_load FILE; seed only with -permute");
      perm = &permutations;
      perm->mode = THD_PLS_BEHAVIOR;
      perm->exact_requested = perm_exact;
      if (perm_count) {
         perm->draws = THD_mva_decimal_integer(perm_count, 1, "-permute");
         if (perm->draws == INT_MAX)
            ERROR_exit(PROGRAM ": -permute must be below INT_MAX (identity is additional)");
         perm->seed = perm_seed ? THD_mva_decimal_integer(perm_seed, 0, "-permute_seed") : 1;
      }
      if (perm_load && !cluster.column) {
         input = fopen(perm_load, "rb");
         if (!input)
            ERROR_exit(PROGRAM ": cannot open permutation replay %s", perm_load);
         if (separate) cca_separate_header(input,perm);
         else THD_mva_permutation_header(input, perm, nuisance != NULL);
      }
      if (perm_save && THD_is_file(perm_save))
         ERROR_exit(PROGRAM ": output already exists: %s", perm_save);
      if (!nuisance && !separate && !cluster.column)
         THD_mva_permutation_build(perm, design, 0);
      if (input) {
         if (!nuisance && !separate)
            THD_mva_permutation_text(input, 1, perm, design, ss, groups, conditions);
         if (fclose(input))
            ERROR_exit(PROGRAM ": cannot close replay input");
      }
   }
   if (perm_test && !perm)
      ERROR_exit(PROGRAM ": -permute_test requires generated or verified replay mappings");
   y = THD_sampleset_numeric_columns(ss, (const char *const *)behav, q, err, sizeof(err));
   if (!y)
      ERROR_exit(PROGRAM ": %s", err);
   x = THD_mva_load_masked(ss, maskname, &vox, &maskset, &mask);
   if (evaluation)
      cca_evaluate_cli(ss,x,y,&vox,behav,q,prefix,pca_x,pca_y,nuisance,tol,
                       eval_unit,eval_fold,eval_order,eval_fixed,eval_modes,eval_load,ridge_plan,ridge_load);
   else cca_run(ss, design, x, y, &vox, behav, q, prefix, pca_x, pca_y, tol, groups, conditions, perm,
           perm_test, perm_save, perm_load, nuisance, nuisance_x, nuisance_y,
           cluster.column ? &cluster : NULL, argc, argv);
   free(x);
   free(y);
   free(group);
   free(condition);
   free(vox.ar);
   free(mask);
   THD_pls_design_free(design);
   THD_sampleset_free(ss);
   DSET_delete(maskset);
   THD_sampleset_free_levels(groups, ng);
   THD_sampleset_free_levels(conditions, nc);
   for (i = 0; i < q; i++)
      free(behav[i]);
   free(behav);
   free(perm ? perm->rows : NULL);
   return 0;
}
