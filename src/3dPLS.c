/* Whole-mask behavioral/task PLSC. AFNI I/O and table roles are kept here;
   thd_pls owns dataset-independent fitting and projection. */
#include "mrilib.h"
#include "thd_datatable.h"
#include "thd_pls.h"
#include "thd_permute.h"
#include "thd_sampleset.h"
#include <ctype.h>
#include <errno.h>
#include <fcntl.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <unistd.h>

#define PROGRAM "3dPLS"
#define PLS_VERSION "M5f"

static char *options[]={"-help","-h","-ver","-method","-mode","-behav",
   "-normalization","-rank_tol","-mask","-prefix",
   "-dataTable","-dataTableFile","-contrast","-permute","-permute_exact",
   "-permute_seed","-permute_save","-permute_load","-permute_test",
   "-bootstrap","-bootstrap_seed","-bootstrap_save","-bootstrap_load",
   "-bootstrap_gap_tol","-bootstrap_match_tol","-bootstrap_interval","-bootstrap_inner","-cv_fold","-split_half",NULL};

static void help(void)
{
   printf(
"3dPLS: partial least squares correlation (PLSC) ~1~\n"
"\n"
"Find patterns across a whole volume mask that relate to measured behaviors\n"
"or distinguish task conditions. Each input table row supplies one subject's\n"
"image for one condition. A latent variable (LV) is a fitted brain pattern\n"
"paired with behavioral or condition weights; several LVs may be retained.\n"
"\n"
"Choose the question with -mode (required; there is no default):\n"
"  behavior: Which brain patterns covary with the selected behavioral scores\n"
"            across subjects? Requires -behav with one or more numeric columns.\n"
"  task:     Which brain patterns distinguish conditions within groups?\n"
"            Requires repeated conditions for every subject; no -behav.\n"
"\n"
"Both modes write brain weights (saliences), subject scores, and fit details.\n"
"Runs are descriptive unless you explicitly add -permute_test along with\n"
"permutation generation or replay options. Global p-values do not make the\n"
"individual voxel weights significant.\n"
"\n"
"------------------------------------------------------------------------\n"
"QUICK START ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"Behavioral association, using an existing table and group mask:\n"
"  3dPLS -method pls -mode behavior -behav Memory,RT \\\n"
"        -dataTableFile behavior.txt -mask group_mask.nii.gz \\\n"
"        -prefix behavior_pls.nii.gz\n"
"\n"
"Task condition patterns, using a complete repeated-condition table:\n"
"  3dPLS -method pls -mode task -dataTableFile task.txt \\\n"
"        -mask group_mask.nii.gz -prefix task_pls.nii.gz\n"
"\n"
"These commands fit patterns without significance testing. See PERMUTATION\n"
"OPTIONS for p-values and EXAMPLES for complete table/command examples.\n"
"\n"
"------------------------------------------------------------------------\n"
"ANALYSIS OPTIONS: choosing and fitting the model ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"  -method pls\n"
"    Required. Select PLS correlation (PLSC), the only supported method here.\n"
"    This decomposes associations or condition means; it does not fit a\n"
"    predictive regression model. For PLS regression, see 3dMVPA -method pls.\n"
"\n"
"  -mode behavior ~2~\n"
"    Use when the question concerns brain-behavior association across subjects,\n"
"    for example patterns associated with Memory and RT. With one observation\n"
"    per subject, Condition can be omitted. With repeated observations, supply\n"
"    Condition and one row for every subject/condition combination. Group may\n"
"    be supplied to compute within-group associations before the joint fit.\n"
"    A cell is one Group x Condition combination. All cells contribute equal\n"
"    weight, even when groups have unequal numbers of subjects.\n"
"\n"
"    Requires -behav; accepts -normalization; does not accept -contrast.\n"
"    Writes both brain and behavioral scores for each input row. A behavioral\n"
"    column repeated across conditions is allowed if it varies across subjects\n"
"    within each cell. Subjects, not repeated rows, are the independent units.\n"
"\n"
"  -behav COL,...\n"
"    Behavior mode only; required. Comma-separated, ordered names of numeric\n"
"    columns in the input table, e.g., -behav Memory,RT. Supply the list as one\n"
"    command-line argument. These values form Y; they are not nuisance\n"
"    covariates. Missing/nonfinite values and constant columns within any cell\n"
"    are errors. Names and their order are recorded in the output.\n"
"\n"
"  -normalization correlation|covariance\n"
"    Behavior mode only. Default: correlation.\n"
"      correlation: center and divide each brain/behavior column by its sample\n"
"                   standard deviation within each cell. Associations are\n"
"                   measured in standardized units.\n"
"      covariance:  center within each cell without dividing by standard\n"
"                   deviation. The original measurement scales affect the fit.\n"
"    Neither option pools subjects across groups or conditions for scaling.\n"
"\n"
"  Details for -mode behavior ~2~\n"
"    X contains brain features (masked voxels); Y contains the -behav columns.\n"
"    Rows are observations. R is the stacked association matrix; U and V are\n"
"    its behavioral and brain weights, and s contains the singular values.\n"
"    In the formula below, n_c is the number of subjects in cell c.\n"
"\n"
"    Within each group x condition, center X and Y across subjects. Correlation\n"
"    mode also divides each column by its sample SD. Stack R_c=Y_c'X_c/(n_c-1)\n"
"    vertically with equal cell weight, then compute R=U diag(s) V'. Brain scores\n"
"    are transformed X times V; behavioral scores use that cell's rows of U.\n"
"    Constant behavioral columns are errors. Brain features constant in ANY cell\n"
"    are excluded from EVERY cell and reported in the validity mask. All matrices\n"
"    enter through AFNI's float data/table adapters; accumulation and fitting use\n"
"    double precision. Salience maps contain unit V weights in the transformed\n"
"    feature space, not structure correlations or regression coefficients.\n"
"    Signs are set by the largest absolute brain weight (first voxel breaks ties).\n"
"    Near-tied LVs identify a subspace; their individual weights may be unstable.\n"
"\n"
"  -mode task ~2~\n"
"    Use when the question concerns condition-related brain patterns, e.g.,\n"
"    faces versus houses. Supply a Condition column with at least two levels\n"
"    and exactly one image per subject per condition. Group is optional.\n"
"    The program centers condition means within each group, so this mode\n"
"    describes within-group condition effects, not a group main-effect test.\n"
"\n"
"    Does not accept -behav or -normalization. Optionally add -contrast for\n"
"    prespecified condition patterns. Task scores contain brain scores only;\n"
"    the corresponding design weights label Group x Condition cells.\n"
"\n"
"  Details for -mode task ~2~\n"
"    X contains masked voxel values. R contains centered cell means; U gives\n"
"    cell weights, V gives brain weights, and s gives singular values.\n"
"\n"
"    At least two Conditions and complete subject-by-condition rows are required.\n"
"    Compute a mean brain pattern for each Group x Condition cell, then subtract\n"
"    each group's equally weighted mean across its conditions. SVD the resulting\n"
"    R=U diag(s) V'. Cells contribute equally even with unequal group sizes.\n"
"    No subject-wise SD scaling or behavioral variance exclusion is applied: a\n"
"    feature constant within each cell may carry a real condition effect. All\n"
"    in-mask finite features remain valid, including globally constant features.\n"
"    Subject scores are (X - fitted group mean) V. U indexes cells; no row-level\n"
"    Y score is defined. Group main effects are removed. Other centering choices\n"
"    are unsupported. -behav and -normalization are errors in task mode.\n"
"\n"
"  -contrast NAME 'SYM: EXPRESSION'   (requires -mode task) ~2~\n"
"    Optional, repeatable named inline contrast. Estimate a prespecified\n"
"    condition difference alongside the data-derived task LVs, for example:\n"
"      -contrast faces_minus_houses 'SYM: +faces -houses'\n"
"      -contrast faces_vs_rest 'SYM: +1*faces -0.5*houses -0.5*objects'\n"
"\n"
"    Each whitespace-separated term has a + or - sign, an optional numeric\n"
"    weight followed by *, and a cell label. Unmentioned cells have weight\n"
"    zero. In a single-group design, the condition name alone is sufficient.\n"
"    With multiple groups, every term must use Group/Condition, for example:\n"
"      -contrast young_faces 'SYM: +young/faces -young/houses'\n"
"    This targets that group's condition difference; other groups have zero\n"
"    coefficients. Every contrast must sum to zero WITHIN EACH group.\n"
"\n"
"    Quote the entire SYM expression so it is one shell argument. Labels with\n"
"    spaces need inner quotes, for example:\n"
"      -contrast difference \"SYM: +'young adults/faces' -'young adults/houses'\"\n"
"    Labels match exactly; unknown, ambiguous or repeated cells are errors.\n"
"    Repeat -contrast with a unique NAME for each pattern; order is preserved.\n"
"    File-based -contrasts is not supported.\n"
"\n"
"    Coefficients must be finite doubles. Each contrast is normalized to unit\n"
"    L2 norm; within-group sums must then be zero within 1e-12. Zero/dependent\n"
"    contrasts are errors; dependence uses -rank_tol. Overlapping independent\n"
"    contrasts are allowed and are never orthogonalized or rotated.\n"
"\n"
"    C denotes the normalized coefficient matrix. The signed brain pattern is\n"
"    R' C, using the full centered task matrix even if task LVs were discarded.\n"
"    Its L2 norm is reported separately. Subject contrast scores are\n"
"    (X - fitted group mean) times that RAW pattern. Signs follow the supplied\n"
"    coefficients, without SVD sign fixing. A zero response pattern is written\n"
"    as zero maps/norms/scores. Even with -permute_test, contrasts are descriptive\n"
"    and do not receive p-values; norms are not significance statistics.\n"
"\n"
"------------------------------------------------------------------------\n"
"INPUT OPTIONS: table, images, and mask ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"  -dataTableFile FILE\n"
"    Read one whitespace-separated table with a header row. Each InputFile\n"
"    entry identifies a dataset and exactly one selected sub-brick. All rows\n"
"    must use a common voxel grid and affine; no resampling is performed.\n"
"\n"
"  -dataTable @FILE\n"
"    Equivalent file input, or use -dataTable followed by an inline header\n"
"    and rows. Supply exactly one table using one of these forms.\n"
"    In an inline table, InputFile must be the last column.\n"
"\n"
"    Table layout for -mode behavior with Group and Condition supplied:\n"
"    Subj and InputFile are always required; Group is optional. Condition is\n"
"    required for task mode and for repeated-condition behavioral designs.\n"
"     \n"
"        Subj Group Condition Memory RT InputFile\n"
"      s01  young faces     0.82   612 stats.s01+tlrc[Faces#0_Coef]\n"
"      s01  young houses    0.82   612 stats.s01+tlrc[Houses#0_Coef]\n"
"      ...\n"
"    Each row must select exactly one sub-brick. Omitted Group/Condition columns\n"
"    each mean a single level 'All'. Every subject must have one row per condition\n"
"    and belong to one group; at least two subjects are required in each group.\n"
"    For inline tables InputFile must be last. File paths are interpreted relative\n"
"    to the working directory. Cell order is first-seen group, then condition.\n"
"    Rows, identifiers, resolved datasets/bricks, and cell/Y ordering are saved.\n"
"    Missing/nonfinite behavior, duplicate cells and incomplete designs are errors.\n"
"\n"
"    For -mode task, omit the behavioral columns and include Condition.\n"
"    For independent-subject -mode behavior, Group and Condition can both be\n"
"    omitted. In every design, at least two subjects are needed per group;\n"
"    all subjects must have the same complete condition set. These are input\n"
"    requirements, not recommendations for an adequate scientific sample.\n"
"\n"
"  -mask DSET\n"
"    Required analysis mask. Select exactly one mask volume on the input\n"
"    grid; finite nonzero mask voxels are included. All selected voxels form\n"
"    ONE multivariate feature set, not separate ROIs. Supply a prespecified\n"
"    mask appropriate for all subjects and conditions in the analysis.\n"
"\n"
"    Input-value handling:\n"
"    Input uses the standard AFNI dataset and float-brick readers. These may\n"
"    replace invalid file values with zero before PLS sees them; 3dPLS does not\n"
"    override that behavior or recover a source-data validity mask. Nonfinite\n"
"    values remaining after loading are errors with an explicit mask. The .valid\n"
"    output reports PLS feature selection, not original file-value validity.\n"
"    No resampling/grid alignment is performed. Volume input only.\n"
"\n"
"------------------------------------------------------------------------\n"
"REPORTING OPTIONS AND OUTPUTS ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"  -prefix PREFIX\n"
"    Required output stem. A .nii or .nii.gz suffix selects NIfTI volume output;\n"
"    otherwise use native AFNI output. Text tables share the stem. Existing\n"
"    outputs are refused. See the file list below for contents.\n"
"\n"
"  -rank_tol T\n"
"    Relative singular-value cutoff; default: 1e-10. T must be in (0,1).\n"
"    Retain LVs with s > T*s_max. This controls which LV maps and scores are\n"
"    written; all thin singular values remain in PREFIX.lv.1D. It does not\n"
"    choose a number of significant LVs or change either permutation statistic.\n"
"    With -contrast, T also sets the test for dependent contrast columns.\n"
"    Contrast patterns use the full centered task matrix, regardless of which\n"
"    task LVs are retained.\n"
"\n"
"  -help, -h\n"
"    Print this help.\n"
"\n"
"  -ver\n"
"    Print the program and AFNI versions.\n"
"\n"
"  Output files and interpretation ~2~\n"
"    PREFIX's .nii[.gz] suffix is removed for text files.\n"
"     \n"
"      PREFIX.mask       Actual binary analysis mask, before constant exclusions.\n"
"      PREFIX.valid      Binary retained-feature mask.\n"
"      PREFIX.salience   Float LV1_salience,... maps for retained LVs only.\n"
"      PREFIX.lv.1D      All singular values, squared-norm fractions, retained flag.\n"
"      PREFIX.ysal.1D    cell y_column lv salience (retained LVs).\n"
"      PREFIX.scores.1D  Original row order: row X_LV1... Y_LV1... (retained LVs).\n"
"                        Task mode omits Y scores and uses y_column=0 in .ysal.1D.\n"
"      PREFIX.rows.tsv   Row identities, cell, resolved base brick and label.\n"
"      PREFIX.json       Schema, options, geometry, labels, feature mapping, fitted\n"
"                        means/scales, input identities and version provenance.\n"
"    With -contrast, also write (C1,... follow command-line contrast order):\n"
"      PREFIX.contrast                  Float C1_pattern,... raw signed maps.\n"
"      PREFIX.contrasts.1D               contrast pattern_norm (all requested).\n"
"      PREFIX.contrast_scores.1D         row C1 C2 ... raw-pattern subject scores.\n"
"      PREFIX.contrast_coefficients.1D   cell contrast coefficient (normalized).\n"
"    Voxel indices in JSON are zero-based AFNI flat indices; table IDs are one-based.\n"
"    Fractions describe squared cross-block/centered-mean norm, not X variance/R^2.\n"
"    A zero fitted matrix succeeds with rank=0, NaN fractions and no salience\n"
"    dataset; score rows then contain row IDs only. Without -permute_test there is\n"
"    no inference. No maps receive statistic codes; outputs are never overwritten.\n"
"    PLS regression, CCA, nuisance adjustment and CV are not\n"
"    implemented here. For predictive PLS regression see 3dMVPA -method pls.\n"
"\n"
"------------------------------------------------------------------------\n"
"SUBJECT EVALUATION OPTIONS: stability and held-out association ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"  -cv_fold COLUMN\n"
"    Use predeclared table labels as held-out folds, keeping all rows of each\n"
"    subject together. Each fold trains on all other labels and learns its\n"
"    own feature selection, means, scales, rank and weights. Every training\n"
"    group needs at least two subjects. Prespecify the required -mask without\n"
"    using held-out data.\n"
"    Behavior mode reports X/Y score correlations within each test cell.\n"
"    Task mode requires inline -contrast coefficients and reports their\n"
"    weighted held-out cell-mean brain-LV scores within each group.\n"
"    No test-driven alignment, component tuning, pooled fold scores or p-values.\n"
"    Fold LVs have local orientations; do not pool them as one fitted model.\n"
"    Tied training modes are flagged (bit 1) and have undefined metrics;\n"
"    fewer than two test rows or constant scores also give undefined correlations.\n"
"    Rank-zero training fits have no score/metric rows; their rank is recorded.\n"
"\n"
"  -split_half COLUMN\n"
"    Instead of CV, compare independent fits for exactly two predeclared labels.\n"
"    Subjects cannot cross halves; each group needs two subjects in EACH half.\n"
"    Uses joint U/V mode matching and signs at the default bootstrap tolerances.\n"
"    Independently excluded brain features are zero-padded onto the original\n"
"    mask axis for comparison. No full-data feature selection is reused.\n"
"    First-appearance label is the reference half. If the other half loses\n"
"    reference rank, all mode comparisons are invalid (flag 8); ties and\n"
"    ambiguous matches use the bootstrap flags. Subspace overlap is separate.\n"
"    Reports per-mode U/V cosine stability, not held-out predictive accuracy.\n"
"    One explicit split gives no confidence interval; do not select splits\n"
"    using the resulting stability. Requires -mask; exclusive with -cv_fold.\n"
"\n"
"    Add a column such as Fold (all of a subject's rows have the same label):\n"
"      -cv_fold Fold\n"
"    Or a column Half with two labels chosen before analysis:\n"
"      -split_half Half\n"
"\n"
"  Evaluation outputs\n"
"    PREFIX.eval_folds.1D   Explicit row/subject membership, roles and fit ranks.\n"
"    PREFIX.eval_scores.1D Held-out X/Y scores and flags (empty for split halves).\n"
"    PREFIX.eval_metrics.1D Per-fold metrics or matched split-half stability.\n"
"    PREFIX.json           Partition labels and fitted transforms/factors for\n"
"                          every training fit, with original voxel coordinates.\n"
"    Undefined numeric summaries are NaN with valid=0. No averaging across folds.\n"
"\n"
"------------------------------------------------------------------------\n"
"BOOTSTRAP OPTIONS: uncertainty of unit brain and Y/cell saliences ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"  -bootstrap B\n"
"    Optional. Run B bootstrap draws, B >= 2; there is NO inserted identity.\n"
"    Sample subjects with replacement within each group, preserving group\n"
"    sample sizes and every subject's complete condition profile. X and Y move\n"
"    together in behavior mode. Task mode also resamples whole subjects, NOT\n"
"    individual condition rows. Means/scales are refitted in each draw, with\n"
"    the observed structural feature set fixed. Requires nonzero observed rank.\n"
"\n"
"  -bootstrap_seed S\n"
"    Seed for -bootstrap only; default: 1. Decimal integer 0..2147483647.\n"
"    Mappings are generated serially before refits; evaluation order does not\n"
"    choose the draws. This stream is separate from permutation generation.\n"
"\n"
"  -bootstrap_save FILE\n"
"    Optional export of the generated or verified bootstrap index set. The file\n"
"    must not already exist. It records subject/group/condition identities,\n"
"    original row order, subject assignments, and expanded source rows.\n"
"\n"
"  -bootstrap_load FILE\n"
"    Verify and reuse a 3dPLS-generated bootstrap set, then recompute summaries\n"
"    on the current data. Replaces -bootstrap and -bootstrap_seed; those options\n"
"    cannot be combined with loading. An optional -bootstrap_save OTHER_FILE\n"
"    exports the verified set. The design and analysis mode must match exactly.\n"
"    Changed images/behavior are allowed: replay certifies indices, not input\n"
"    measurements. No input hashes are stored. Hand-edited or noncanonical\n"
"    files fail verification. Index storage has a 256 MiB budget.\n"
"\n"
"  -bootstrap_gap_tol T\n"
"    Relative spectral-gap tolerance, default 1e-6, finite in [0,1). A mode is\n"
"    flagged if another thin singular value lies within T*s_max, on either the\n"
"    observed or bootstrap fit, including discarded modes. This diagnoses\n"
"    potentially non-unique weights; it is not a significance threshold.\n"
"\n"
"  -bootstrap_interval percentile|cone|nested\n"
"    Y/cell uncertainty method. Default: percentile. Percentile and ordinary\n"
"    cone intervals remain exploratory: their frozen coverage audits failed.\n"
"    Cone projects a nominal 95%% angular region for all U coordinates of ONE\n"
"    mode. Nested calibrates that region using a second bootstrap level.\n"
"    Requires -bootstrap or -bootstrap_load; select the method when replaying.\n"
"\n"
"  -bootstrap_inner I\n"
"    Inner draws PER outer sample for -bootstrap_interval nested. Default 199;\n"
"    minimum 2. Requires generated -bootstrap B; replay reads the saved count.\n"
"    Both levels resample whole subjects within group, preserving conditions\n"
"    and paired X/Y. Inner sources address positions in the outer sample,\n"
"    including duplicates. The inner RNG stream is separated deterministically\n"
"    from -bootstrap_seed. -bootstrap_save stores both levels in a v2 file;\n"
"    nested replay requires that file and -bootstrap_interval nested. Ordinary\n"
"    methods retain v1 replay files. Explicit mappings share a 256 MiB budget.\n"
"    Cost is B outer plus B*I inner refits; start with modest counts to check\n"
"    your design. Small counts can leave calibration tails unresolved.\n"
"\n"
"  Nested calibration and undefined intervals ~2~\n"
"    Match each inner fit jointly in U/V to its own outer parent's FULL rank.\n"
"    Use the same rank, gap and ambiguous-match rules at both levels; map\n"
"    inner flags back through the outer assignment. Any numerical failure\n"
"    invalidates the affected calibrated U intervals. No redraw, dropped fit,\n"
"    partial-draw interval, or rotation is used. Every inner fit is counted,\n"
"    even after an outer failure. BSR/SD maps retain their OUTER-only rules.\n"
"\n"
"    Calibration finds the inner type-7 squared-chord quantile level needed\n"
"    to contain each outer error, then selects the ceil(.95*B)-th ordered\n"
"    level and applies it to the outer errors. A target beyond an inner\n"
"    sample's largest error has level infinity. If the selected level is\n"
"    infinite, the interval is undefined: bounds NaN, valid=0, and\n"
"    tail_unresolved=1. Levels are never clipped or extrapolated. This is\n"
"    distinct from rank loss, ties or ambiguous matching. For numerical\n"
"    failures, flags explain the invalidity and the tail is not assessed.\n"
"    An identified constant direction can have a valid zero-width interval.\n"
"\n"
"    Consult boot_y.1D (two-level flags, calibrated level, tail_unresolved),\n"
"    bootstrap_inner.1D (counts/flags for each outer parent), and JSON. The\n"
"    research audit passed its unchanged gates in six Gaussian scenarios for\n"
"    two nonzero population modes; it does NOT guarantee exact 95%% coverage,\n"
"    validity for every fitted mode, non-Gaussian designs, or across-mode\n"
"    simultaneous coverage. Weak extra modes often have undefined intervals.\n"
"\n"
"  -bootstrap_match_tol T\n"
"    Assignment ambiguity tolerance, default 1e-8, finite in [0,1). Joint mode\n"
"    matching maximizes absolute average U/V cosine agreement, one-to-one;\n"
"    a single sign applies to BOTH sides. There is no Procrustes rotation.\n"
"    Flag a mode if its similarity is <= T, or another assignment excluding\n"
"    its match is within T of the optimal total score. Both tolerance options\n"
"    require -bootstrap or -bootstrap_load; replay uses the current tolerances.\n"
"\n"
"  Degenerate draws and undefined ratios ~2~\n"
"    A bootstrap ratio (BSR) is observed UNIT V salience divided by the sample\n"
"    standard deviation of aligned bootstrap unit saliences (denominator B-1).\n"
"    Singular values do not scale these weights. BSRs are NOT z scores or\n"
"    voxelwise p-values; no statistical distribution tags are attached.\n"
"\n"
"    The current policy requires EVERY draw to identify a mode. In behavior\n"
"    mode, a constant retained brain feature or behavioral column in a\n"
"    resampled cell invalidates ALL mode summaries. In either mode, loss of\n"
"    observed retained rank also invalidates ALL summaries. An ambiguous\n"
"    assignment or near-tied spectrum invalidates the affected mode. Draws\n"
"    are never silently discarded or redrawn. Invalid modes have no usable\n"
"    BSR or SD estimate; zero SD also makes a voxel's BSR undefined. Small or\n"
"    discrete-valued samples can produce many such degeneracies.\n"
"\n"
"    Undefined map entries are written as ZERO with .bsr_valid=0, including\n"
"    outside the retained feature set. Always consult .bsr_valid: zero alone\n"
"    does not distinguish an undefined ratio from a valid zero weight.\n"
"    The same mode flags/counts govern Y/cell intervals: invalid modes have\n"
"    NaN bounds and valid=0 in .boot_y.1D. No partial-draw intervals are used.\n"
"    Numerical/allocation/input errors abort without bootstrap results; finite\n"
"    estimates that cannot be represented in float maps also stop output.\n"
"\n"
"    Per-mode flags: 1 observed spectral gap, 2 draw spectral gap,\n"
"    4 ambiguous match, 8 degenerate refit (bitwise sum).\n"
"    Per-draw refit statuses: 0 success, 1 constant X, 2 constant Y, 3 rank loss.\n"
"    Status 0 means the refit succeeded; alignment can still invalidate a mode.\n"
"    Full retained-subspace overlap is reported separately with its valid-draw\n"
"    count. It can remain defined for internally tied modes, but is conditional\n"
"    on valid subspace draws, not a coverage guarantee or per-cluster result.\n"
"\n"
"  Y/cell intervals (-bootstrap_interval) ~2~\n"
"    Every bootstrap run also writes bounds for\n"
"    aligned UNIT U saliences: cell/behavior/LV in behavior mode, cell/LV in\n"
"    task mode. These are weights, not behavior-score correlations, raw cell\n"
"    means or predicted responses. Matching and signs are identical to BSRs;\n"
"    there is no singular-value scaling. With percentile, bounds are the\n"
"    2.5th and 97.5th\n"
"    percentiles, linearly interpolated at sorted index (B-1)*probability.\n"
"    All B draws must identify the mode. An identified constant U salience\n"
"    has a valid zero-width interval; no division by SD is involved.\n"
"    These are not simultaneous or bias-corrected intervals. A Gaussian\n"
"    coverage audit found coverage as low as 89%% for nominal 95%% intervals;\n"
"    they remain exploratory. Few draws give poorly resolved tail estimates.\n"
"    U samples require B * (cells * behaviors) * retained_LVs doubles in\n"
"    behavior mode, or B * cells * retained_LVs in task mode. A separate\n"
"    256 MiB sample-storage cap stops oversized requests before refits.\n"
"\n"
"    With cone, take c as the 5th percentile of aligned U-vector cosines\n"
"    (same linear interpolation). The region consists of unit vectors u with\n"
"    observed_U' u >= c. Report each coordinate's minimum and maximum over\n"
"    that region. These bounds cover coordinates within ONE U mode jointly;\n"
"    they do not adjust across modes or provide voxelwise significance.\n"
"    The joint U/V signs and ALL-draw degeneracy policy are unchanged. No\n"
"    absolute cosine, rotation, redraw, dropping, or fallback is used. A\n"
"    constant coordinate alone need not give zero width: the whole-vector\n"
"    region determines its bounds. An unchanged whole vector has zero width.\n"
"    Cone sample storage is B * retained_LVs doubles, capped at 256 MiB.\n"
"    The cosine thresholds are recorded in JSON. A fresh Gaussian audit\n"
"    found whole-vector coverage as low as 92.65%% in single-group covariance\n"
"    PLS; this method remains exploratory, not a calibrated replacement.\n"
"\n"
"  Bootstrap outputs ~2~\n"
"    PREFIX.bsr                 One BSR sub-brick per observed retained LV.\n"
"    PREFIX.boot_se             Aligned salience sample SD, same LV ordering.\n"
"    PREFIX.bsr_valid           1 for a defined BSR, 0 otherwise, per voxel/LV.\n"
"    PREFIX.bootstrap.1D        Per-LV counts, flags, valid/zero-SD voxel counts.\n"
"    PREFIX.bootstrap_draws.1D  Refit status of EVERY requested outer draw.\n"
"    PREFIX.bootstrap_inner.1D  Nested only: inner counts/flags per outer parent.\n"
"    PREFIX.boot_y.1D           Observed U, lower/upper 95%% bounds, validity,\n"
"                               usable/requested counts and flags per cell/Y/LV.\n"
"                               Cell/Y indices match .ysal.1D; task Y=0.\n"
"    PREFIX.json                Seeds, alignment, tolerances, policy, counts and\n"
"                               conditional full-subspace U/V overlap.\n"
"    Volume suffixes follow -prefix, just like salience maps. Contrasts remain\n"
"    descriptive; these ratios concern LVs only. The unit-U percentile coverage\n"
"    gate failed; small-sample stress tests also found many undefined modes.\n"
"    These gap flags do not prove population-mode identifiability. Evaluation\n"
"    is reported separately; see SUBJECT EVALUATION OPTIONS.\n"
"\n"
"    Add to either QUICK START command:\n"
"      -bootstrap 1000 -bootstrap_seed 42 -bootstrap_save boot.txt\n"
"    Nested calibrated U cones (about 100,000 refits):\n"
"      -bootstrap 499 -bootstrap_interval nested -bootstrap_inner 199 \\\n"
"      -bootstrap_seed 42 -bootstrap_save nested.txt\n"
"    Replay with a new output prefix:\n"
"      -bootstrap_load boot.txt\n"
"    Nested replay with a new output prefix:\n"
"      -bootstrap_load nested.txt -bootstrap_interval nested\n"
"    Bootstrap and permutation options may be combined; they use separate\n"
"    index files and answer different questions. Bootstrap describes sampling\n"
"    variability; only -permute_test computes global null-test p-values.\n"
"\n"
"------------------------------------------------------------------------\n"
"PERMUTATION OPTIONS: global significance and replay ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"  -permute_test\n"
"    Optional; off by default. Test the global association/condition effect.\n"
"    Requires a generated permutation set or a verified replay file. Add one\n"
"    of the following to either QUICK START command:\n"
"\n"
"      Random draws and p-values:\n"
"        -permute 1999 -permute_seed 42 -permute_save draws.perm.txt -permute_test\n"
"      Complete enumeration and p-values (small designs only):\n"
"        -permute_exact -permute_save draws.perm.txt -permute_test\n"
"      Reuse saved mappings and recompute p-values on the current data:\n"
"        -permute_load draws.perm.txt -permute_test\n"
"\n"
"    Without -permute_test, these mapping options only generate/replay indices\n"
"    and write the ordinary descriptive fit. They do NOT compute p-values.\n"
"    Use a new -prefix when replaying to avoid output collisions.\n"
"\n"
"  -permute B\n"
"    Request B random draws PLUS the observed identity arrangement; B >= 1.\n"
"    Requires -permute_save FILE. If B+1 covers the finite permutation group\n"
"    and it has at most 200000 arrangements, enumerate exactly instead.\n"
"    The output records whether the actual run was random or exact.\n"
"\n"
"  -permute_exact\n"
"    Require complete enumeration (cap: 200000 arrangements); otherwise fail.\n"
"    Use instead of -permute B, and supply -permute_save FILE. No seed needed.\n"
"\n"
"  -permute_seed S\n"
"    Seed for -permute B only; default: 1. Accepts decimal 0..2147483647.\n"
"    Saved mappings record this seed. Do not supply a seed with -permute_load.\n"
"\n"
"  -permute_save FILE\n"
"    Write a new version-1 mapping file. Required when generating mappings;\n"
"    optional with -permute_load to save the verified set to another file.\n"
"    The file must not already exist.\n"
"\n"
"  -permute_load FILE\n"
"    Regenerate and verify mappings from a file previously written by 3dPLS.\n"
"    Cannot be combined with -permute, -permute_exact, or -permute_seed.\n"
"    The ordered subject/group/condition design must match. Measurements may\n"
"    differ: replay preserves the assignments, not the previous fit/results.\n"
"\n"
"  Mapping restrictions and -permute_load verification ~2~\n"
"    Behavior mode moves whole Y subject profiles within group, preserving\n"
"    condition pairing and all Y columns. Task mode relabels conditions within\n"
"    each subject. These require exchangeability under the corresponding null.\n"
"    Files record source rows for each destination, using ONE-BASED indices and\n"
"    identity in arrangement 1. Row identities (Subj, Group, Condition) must match\n"
"    in their original order. Token-unsafe label bytes are percent-encoded.\n"
"    Replay verifies the generator version, request, actual sampling mode and all\n"
"    indices. Hand-edited lists are unsupported; no input files are checksummed.\n"
"    Replay identifies a design, not identical images/behavioral measurements.\n"
"    Mapping construction is serial and limited to a 256 MiB storage budget.\n"
"\n"
"  Null hypotheses and statistics for -permute_test ~2~\n"
"    Behavioral null: exchangeable\n"
"    X-Y subject-profile pairing within group. Task null: exchangeable condition\n"
"    labels within subject (equal means alone do not establish exchangeability).\n"
"    The primary omnibus statistic is sum(s^2) over ALL thin singular values,\n"
"    independent of -rank_tol. Leading singular value is secondary/exploratory;\n"
"    its p-value is not an alternative confirmatory endpoint. No null rotation,\n"
"    later-LV conditional tests, voxelwise tests or contrast significance.\n"
"    Upper-tail ties include differences <=64*DBL_EPSILON*max(observed,null),\n"
"    without an absolute tolerance. Identity is counted once: random p=(k+1)/(B+1),\n"
"    exact p=exceedances/group_size. Failed fits abort; no draws are dropped/redrawn.\n"
"    Write PREFIX.perm_null.1D (identity first) and PREFIX.perm_test.1D, plus JSON\n"
"    inference metadata. Random runs report k/B and a pointwise 95%% Wilson interval\n"
"    for the random-tail probability, excluding identity; this is not an effect\n"
"    confidence interval or multiplicity correction. Exact runs use NaN/null here.\n"
"\n"
"  Validation scope for -permute_test ~2~\n"
"    M4d calibration: 12 Gaussian null scenarios, 2000 datasets each, 1999 draws.\n"
"    Tested scope: 24 subjects, six features, independent/repeated designs and\n"
"    within-group exchangeability. This does not establish calibration for all\n"
"    data distributions, dimensions or unsupported designs. See 3dPLS_PLAN.md.\n"
"\n"
"------------------------------------------------------------------------\n"
"EXAMPLES ~1~\n"
"------------------------------------------------------------------------\n"
"\n"
"Example 1: behavioral association (save these rows as behavior.txt):\n"
"  Subj Memory RT InputFile\n"
"  s01  82  610  beta.s01+tlrc[0]\n"
"  s02  75  690  beta.s02+tlrc[0]\n"
"  s03  91  550  beta.s03+tlrc[0]\n"
"  s04  87  580  beta.s04+tlrc[0]\n"
"Group/Condition default to All. Supply your own same-grid beta datasets and\n"
"a group mask. Run (one shell command):\n"
"  3dPLS -method pls -mode behavior -behav Memory,RT \\\n"
"        -dataTableFile behavior.txt -mask group_mask.nii.gz \\\n"
"        -permute 1999 -permute_seed 42 -permute_save behavior.perm.txt \\\n"
"        -permute_test -prefix behavior_pls.nii.gz\n"
"This tiny example has only 4!=24 arrangements, so enumeration is exact.\n"
"To replay, replace the -permute/-permute_seed/-permute_save options with\n"
"-permute_load behavior.perm.txt, retain -permute_test, and use a new prefix.\n"
"\n"
"Example 2: paired task conditions (save as task.txt):\n"
"  Subj Condition InputFile\n"
"  s01  faces     faces.s01+tlrc[0]\n"
"  s01  houses    houses.s01+tlrc[0]\n"
"  s02  faces     faces.s02+tlrc[0]\n"
"  s02  houses    houses.s02+tlrc[0]\n"
"Use the corresponding effect maps on a common grid. Run (one shell command):\n"
"  3dPLS -method pls -mode task -dataTableFile task.txt \\\n"
"        -mask group_mask.nii.gz -permute_exact -permute_save task.perm.txt \\\n"
"        -permute_test -prefix task_pls.nii.gz\n"
"Each subject's two conditions can swap independently: 2^2=4 arrangements.\n"
"These tables illustrate syntax, not an adequate sample size for inference.\n"
"Add a Group column for multiple groups; subject IDs must remain unique,\n"
"and every subject must have one row for every condition.\n"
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

#if 0 /* Automatic masking disabled: every analysis now requires -mask. */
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
#endif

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

/* Tokenize one symbolic term in place, allowing quoted labels with spaces.
   Quotes and backslash escapes are removed inside the enclosing expression. */
static char *contrast_term(char **cursor)
{
   char *read=*cursor,*start,*write,quote=0;
   while(isspace((unsigned char)*read)) read++;
   if(!*read) { *cursor=read; return NULL; }
   start=write=read;
   while(*read && (quote || !isspace((unsigned char)*read))) {
      char ch=*read++;
      if(ch=='\\') {
         if(!*read) ERROR_exit(PROGRAM ": trailing escape in contrast expression");
         *write++=*read++;
      } else if(quote) {
         if(ch==quote) quote=0; else *write++=ch;
      } else if(ch=='\'' || ch=='"') quote=ch;
      else *write++=ch;
   }
   if(quote) ERROR_exit(PROGRAM ": unmatched quote in contrast expression");
   *cursor=*read?read+1:read; *write='\0';
   return start;
}

/* Parse repeatable NAME 'SYM: +/-[weight*][group/]condition' expressions.
   Unmentioned cells are zero. Group qualification is mandatory for multi-group
   designs. Resolve whole tokens against labels (never split labels on '-').
   Ambiguous composed labels, repeated cells and malformed terms are errors.
   Return owned cell-major coefficients; the fitter normalizes/validates rank. */
static double *inline_contrasts(char **specs, char **names, int k,
   char **groups, int ng, char **conditions, int nc)
{
   double *coefficient;
   int j,g,c;
   if (k>32760 || k>ng*(nc-1)) ERROR_exit(PROGRAM ": too many contrasts for this design");
   coefficient=allocate((size_t)ng*nc*k,sizeof(double));
   for (j=0;j<k;j++) {
      char *copy=strdup(specs[j]),*text,*token;
      byte *seen=allocate((size_t)ng*nc,sizeof(byte));
      int terms=0;
      if (!copy) ERROR_exit(PROGRAM ": cannot copy contrast expression");
      text=copy; while(isspace((unsigned char)*text)) text++;
      if (strncmp(text,"SYM:",4)) ERROR_exit(PROGRAM ": -contrast %s requires 'SYM: +condition -condition'",names[j]);
      text+=4;
      while((token=contrast_term(&text))!=NULL) {
         char *label=token+1,*star,*end;
         double value=token[0]=='-'?-1.:1.;
         int cell=-1,matches=0;
         if (token[0]!='+' && token[0]!='-') ERROR_exit(PROGRAM ": contrast %s term '%s' needs + or -",names[j],token);
         star=strchr(label,'*');
         if(star) {
            *star='\0'; errno=0; value=strtod(token,&end);
            if(errno || end==token || *end || !isfinite(value))
               ERROR_exit(PROGRAM ": contrast %s needs finite numeric weights",names[j]);
            label=star+1;
         }
         if(!*label) ERROR_exit(PROGRAM ": empty cell label in contrast %s",names[j]);
         for(g=0;g<ng;g++) for(c=0;c<nc;c++) {
            size_t len=strlen(groups[g]);
            int qualified=!strncmp(label,groups[g],len) && label[len]=='/' && !strcmp(label+len+1,conditions[c]);
            if(qualified || (ng==1 && !strcmp(label,conditions[c]))) { cell=g*nc+c; matches++; }
         }
         if(matches!=1) ERROR_exit(PROGRAM ": unknown/ambiguous cell '%s' in contrast %s; use Group/Condition for multiple groups",label,names[j]);
         if(seen[cell]) ERROR_exit(PROGRAM ": repeated cell '%s' in contrast %s",label,names[j]);
         seen[cell]=1; coefficient[(size_t)cell*k+j]=value; terms++;
      }
      if(!terms) ERROR_exit(PROGRAM ": empty contrast %s",names[j]);
      free(seen); free(copy);
   }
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

/* M4a stores only mappings, not inferential statistics. The generator version
   identifies the current thd_permute enumeration/RNG convention; change it if
   that convention changes. Replay deliberately compares identities and indices
   directly, with no hashes of input files or design metadata. */
#define PLS_PERM_ENGINE "afni-perm-v1"
#define PLS_PERM_MAX_EXACT 200000
#define PLS_PERM_MEMORY ((size_t)256*1024*1024)
typedef struct {
   int mode, exact_requested, draws, seed, nperm, is_exact;
   long long group_size;
   int *rows;
} PLS_permutations;

/* Parse bounded nonnegative decimal controls without accepting overflow,
   fractional values, signs or platform-dependent long widths. */
static int permutation_integer(const char *text, int minimum, const char *name)
{
   const unsigned char *p=(const unsigned char *)text;
   unsigned long value=0;
   if (!p || !*p) ERROR_exit(PROGRAM ": empty %s",name);
   for (;*p;p++) {
      if (*p<'0' || *p>'9' || value>((unsigned long)INT_MAX-(*p-'0'))/10)
         ERROR_exit(PROGRAM ": %s must be a decimal integer in %d..%d",name,minimum,INT_MAX);
      value=value*10+(*p-'0');
   }
   if (value<(unsigned long)minimum) ERROR_exit(PROGRAM ": %s must be >=%d",name,minimum);
   return (int)value;
}

/* Read only the bounded generation header. All remaining bytes, including the
   header's canonical spelling, are verified against regenerated output below. */
static void permutation_header(FILE *fp, PLS_permutations *p)
{
   char line[256],magic[32],version[32],mode[32],engine[32],kind[32],draws[32],seed[32],extra;
   if (!fgets(line,sizeof(line),fp) || !strchr(line,'\n') ||
       sscanf(line,"%31s %31s %31s %31s %31s %31s %31s %c",magic,version,mode,engine,kind,draws,seed,&extra)!=7 ||
       strcmp(magic,"3dPLS_PERMUTATIONS") || strcmp(version,"1") || strcmp(engine,PLS_PERM_ENGINE) ||
       (strcmp(mode,"behavior") && strcmp(mode,"task")) || (strcmp(kind,"auto") && strcmp(kind,"exact")))
      ERROR_exit(PROGRAM ": invalid/unsupported permutation replay header");
   if ((!strcmp(mode,"task"))!=(p->mode==THD_PLS_TASK))
      ERROR_exit(PROGRAM ": permutation replay mode differs from current analysis");
   p->exact_requested=!strcmp(kind,"exact");
   p->draws=permutation_integer(draws,p->exact_requested?0:1,"recorded draws");
   p->seed=permutation_integer(seed,0,"recorded seed");
   if (p->draws==INT_MAX || (p->exact_requested && (p->draws || p->seed)))
      ERROR_exit(PROGRAM ": invalid permutation replay counts/seed");
   rewind(fp);
}

/* Construct the set once, serially, because thd_permute uses process-global
   drand48 state. Keep row maps immutable for future parallel statistic work.
   Check peak mapping storage before entering the materializing shared API. */
static void permutation_build(PLS_permutations *p, const THD_pls_design *d)
{
   int nu=p->mode==THD_PLS_BEHAVIOR ? d->nsubject : d->nrow;
   int *blocks=p->mode==THD_PLS_BEHAVIOR ? d->subject_group : d->row_subject;
   int count; size_t bytes_per; char err[512];
   PERM_scheme *scheme=THD_perm_scheme_new(nu);
   PERM_set *set;
   if (!scheme || !THD_perm_scheme_set_blocks(scheme,blocks))
      ERROR_exit(PROGRAM ": cannot construct permutation scheme");
   scheme->exchange=PERM_EE; scheme->blockmode=PERM_WITHIN_BLOCK;
   scheme->exact=p->exact_requested; scheme->nperm=p->draws+1; scheme->seed=p->seed;
   p->group_size=THD_perm_group_size(scheme);
   if (p->group_size==0 || (p->exact_requested &&
       (p->group_size<0 || p->group_size>PLS_PERM_MAX_EXACT)))
      ERROR_exit(PROGRAM ": exact permutation group is invalid or exceeds %d arrangements",PLS_PERM_MAX_EXACT);
   count=scheme->nperm;
   if (p->group_size>0 && p->group_size<=PLS_PERM_MAX_EXACT &&
       (p->exact_requested || count>=p->group_size)) count=(int)p->group_size;
   /* Bound shared unit indices/signs, expanded rows, and generous per-unit
      scratch for block lists, validation and the generator. */
   bytes_per=(size_t)nu*(sizeof(int)+sizeof(signed char))+(size_t)d->nrow*sizeof(int);
   if ((size_t)nu>PLS_PERM_MEMORY/128 ||
       (size_t)count>(PLS_PERM_MEMORY-(size_t)nu*128)/bytes_per)
      ERROR_exit(PROGRAM ": permutation mappings exceed 256 MiB budget; request fewer random draws");
   set=THD_perm_set_build(scheme); THD_perm_scheme_free(scheme);
   if (!set || set->nperm!=count) ERROR_exit(PROGRAM ": permutation generator failed/count mismatch");
   p->nperm=set->nperm; p->is_exact=set->is_exact;
   if (p->exact_requested && !p->is_exact) ERROR_exit(PROGRAM ": exact permutation request was not fulfilled");
   p->rows=allocate((size_t)p->nperm*d->nrow,sizeof(int));
   if (!THD_pls_permutation_rows(d,p->mode,p->nperm,set->perm,p->rows,err,sizeof(err)))
      ERROR_exit(PROGRAM ": %s",err);
   THD_perm_set_free(set);
}

/* One canonical text stream supports both writing and verification. Verification
   reads bounded chunks and requires byte-for-byte equality, so extra/truncated
   rows, altered metadata, arbitrary mappings and changed identity order fail. */
static void permutation_piece(FILE *fp, int verify, const char *text)
{
   size_t n=strlen(text); char input[256];
   if (n>=sizeof(input)) ERROR_exit(PROGRAM ": internal resampling index text overflow");
   if (verify) {
      if (fread(input,1,n,fp)!=n || memcmp(input,text,n))
         ERROR_exit(PROGRAM ": replay differs from recorded generation or current subject/group/condition rows");
   } else if (fwrite(text,1,n,fp)!=n) ERROR_exit(PROGRAM ": cannot write resampling index file");
}

/* Percent-encode only token-unsafe bytes (including percent itself). Plain
   identifiers remain readable; spaces, quotes and UTF-8 bytes round-trip
   exactly without trusting a second table parser's quoting conventions. */
static void permutation_label(FILE *fp, int verify, const char *label)
{
   const unsigned char *p=(const unsigned char *)label; char token[4];
   for (;*p;p++) {
      if ((*p>='a' && *p<='z') || (*p>='A' && *p<='Z') ||
          (*p>='0' && *p<='9') || *p=='_' || *p=='-' || *p=='.') {
         token[0]=(char)*p; token[1]=0;
      } else snprintf(token,sizeof(token),"%%%02X",*p);
      permutation_piece(fp,verify,token);
   }
}

/* Row descriptors are the full design identity, not a file-content checksum.
   Original row order is intentional: reorder the table and replay must fail.
   Source-row indices and arrangement identifiers in the file are one-based. */
static void permutation_text(FILE *fp, int verify, const PLS_permutations *p,
   const THD_pls_design *d, const THD_sampleset *ss, char **groups, char **conditions)
{
   int i,j; char line[256];
   snprintf(line,sizeof(line),"3dPLS_PERMUTATIONS 1 %s %s %s %d %d\n",
            p->mode==THD_PLS_TASK?"task":"behavior",PLS_PERM_ENGINE,
            p->exact_requested?"exact":"auto",p->draws,p->seed);
   permutation_piece(fp,verify,line);
   snprintf(line,sizeof(line),"dimensions %d %d %d %d\nsampling %s %d %lld\n",
            d->nrow,d->nsubject,d->ngroup,d->ncondition,p->is_exact?"exact":"monte_carlo",p->nperm,p->group_size);
   permutation_piece(fp,verify,line);
   permutation_piece(fp,verify,"direction destination_to_source\nlabels percent_encoded_utf8\n");
   for (i=0;i<d->nrow;i++) {
      int cell=d->row_cell[i];
      snprintf(line,sizeof(line),"row %d ",i+1); permutation_piece(fp,verify,line);
      permutation_label(fp,verify,ss->subject_label[d->row_subject[i]]); permutation_piece(fp,verify," ");
      permutation_label(fp,verify,groups[cell/d->ncondition]); permutation_piece(fp,verify," ");
      permutation_label(fp,verify,conditions[cell%d->ncondition]); permutation_piece(fp,verify,"\n");
   }
   for (i=0;i<p->nperm;i++) {
      snprintf(line,sizeof(line),"map %d",i+1); permutation_piece(fp,verify,line);
      for (j=0;j<d->nrow;j++) {
         snprintf(line,sizeof(line)," %d",p->rows[(size_t)i*d->nrow+j]+1); permutation_piece(fp,verify,line);
      }
      permutation_piece(fp,verify,"\n");
   }
   permutation_piece(fp,verify,"end\n");
   if (verify && (fgetc(fp)!=EOF || ferror(fp))) ERROR_exit(PROGRAM ": trailing/unreadable permutation replay data");
}

#define PLS_BOOT_ENGINE "afni-bootstrap-v1"
#define PLS_NESTED_ENGINE "afni-nested-bootstrap-v1"
/* Portable inner-seed namespace, fixed as part of the v1 nested RNG engine.
   The original outer seed/stream stays unchanged. */
#define PLS_NESTED_SEED_XOR 0x5bd1e995u
typedef struct {
   int mode, draws, seed, inner_draws, inner_seed;
   double gap_tol, match_tol;
   THD_resample_set *set, *inner_set;
} PLS_bootstraps;

/* V1 retains the original outer-only format. V2 records both independently
   seeded levels; inner sources address destination slots in each outer draw. */
static void bootstrap_header(FILE *fp, PLS_bootstraps *b)
{
   char line[256],magic[32],version[32],mode[32],engine[32],draws[32],seed[32],inner[32],iseed[32],extra;
   int nested;
   if (!fgets(line,sizeof(line),fp) || !strchr(line,'\n') ||
       sscanf(line,"%31s %31s",magic,version)!=2 || strcmp(magic,"3dPLS_BOOTSTRAPS") ||
       (strcmp(version,"1") && strcmp(version,"2")))
      ERROR_exit(PROGRAM ": invalid/unsupported bootstrap replay header");
   nested=!strcmp(version,"2");
   if ((!nested && sscanf(line,"%31s %31s %31s %31s %31s %31s %c",magic,version,mode,engine,draws,seed,&extra)!=6) ||
       (nested && sscanf(line,"%31s %31s %31s %31s %31s %31s %31s %31s %c",magic,version,mode,engine,draws,seed,inner,iseed,&extra)!=8) ||
       strcmp(engine,nested?PLS_NESTED_ENGINE:PLS_BOOT_ENGINE) ||
       (strcmp(mode,"behavior") && strcmp(mode,"task")))
      ERROR_exit(PROGRAM ": invalid/unsupported bootstrap replay header");
   if ((!strcmp(mode,"task"))!=(b->mode==THD_PLS_TASK)) ERROR_exit(PROGRAM ": bootstrap replay mode differs");
   b->draws=permutation_integer(draws,2,"bootstrap draws");
   b->seed=permutation_integer(seed,0,"bootstrap seed");
   if (nested) {
      b->inner_draws=permutation_integer(inner,2,"inner draws");
      b->inner_seed=permutation_integer(iseed,0,"inner seed");
      if (b->inner_seed!=(int)(((unsigned)b->seed^PLS_NESTED_SEED_XOR)%2147483647u))
         ERROR_exit(PROGRAM ": nested bootstrap seed stream mismatch");
   }
   rewind(fp);
}

static void bootstrap_build(PLS_bootstraps *b, const THD_pls_design *d)
{
   size_t scratch,draws=(size_t)b->draws;
   if (b->inner_draws) {
      if (draws>INT_MAX/(size_t)b->inner_draws) ERROR_exit(PROGRAM ": nested draw count overflow");
      draws*=1+(size_t)b->inner_draws;
   }
   if ((size_t)d->nsubject>PLS_PERM_MEMORY/128 || (size_t)d->nrow>PLS_PERM_MEMORY/sizeof(int))
      ERROR_exit(PROGRAM ": bootstrap design exceeds mapping budget");
   scratch=(size_t)d->nsubject*128+(size_t)d->nrow*sizeof(int);
   if (scratch>=PLS_PERM_MEMORY ||
       draws>(PLS_PERM_MEMORY-scratch)/sizeof(int)/(size_t)d->nsubject)
      ERROR_exit(PROGRAM ": bootstrap mappings exceed 256 MiB budget; request fewer draws");
   b->set=THD_resample_set_build_stratified(d->nsubject,b->draws,b->seed,d->subject_group);
   if (!b->set || b->set->nresample!=b->draws || b->set->nobs!=d->nsubject)
      ERROR_exit(PROGRAM ": bootstrap generator failed/count mismatch");
   if (b->inner_draws) {
      b->inner_set=THD_resample_set_build_stratified(d->nsubject,b->draws*b->inner_draws,b->inner_seed,d->subject_group);
      if (!b->inner_set) ERROR_exit(PROGRAM ": inner bootstrap generator failed");
   }
}

/* Both explicit subject and original-row identities are serialized, without
   input hashes. Regeneration plus bytewise comparison rejects hand-edited
   mappings, reordered designs, truncation and arbitrary sampling claims. */
static void bootstrap_text(FILE *fp, int verify, const PLS_bootstraps *b,
   const THD_pls_design *d, const THD_sampleset *ss, char **groups, char **conditions)
{
   int i,j,*rows=allocate(d->nrow,sizeof(int)); char line[256],err[512];
   if (b->inner_draws)
      snprintf(line,sizeof(line),"3dPLS_BOOTSTRAPS 2 %s %s %d %d %d %d\n",
         b->mode==THD_PLS_TASK?"task":"behavior",PLS_NESTED_ENGINE,b->draws,b->seed,b->inner_draws,b->inner_seed);
   else snprintf(line,sizeof(line),"3dPLS_BOOTSTRAPS 1 %s %s %d %d\n",
      b->mode==THD_PLS_TASK?"task":"behavior",PLS_BOOT_ENGINE,b->draws,b->seed);
   permutation_piece(fp,verify,line);
   snprintf(line,sizeof(line),"dimensions %d %d %d %d\n",d->nrow,d->nsubject,d->ngroup,d->ncondition);
   permutation_piece(fp,verify,line);
   permutation_piece(fp,verify,"sampling stratified_subject_with_replacement\ndirection destination_to_source\nlabels percent_encoded_utf8\n");
   for (i=0;i<d->nsubject;i++) {
      snprintf(line,sizeof(line),"subject %d ",i+1); permutation_piece(fp,verify,line);
      permutation_label(fp,verify,ss->subject_label[i]); permutation_piece(fp,verify," ");
      permutation_label(fp,verify,groups[d->subject_group[i]]); permutation_piece(fp,verify,"\n");
   }
   for (i=0;i<d->nrow;i++) {
      int cell=d->row_cell[i];
      snprintf(line,sizeof(line),"row %d ",i+1); permutation_piece(fp,verify,line);
      permutation_label(fp,verify,ss->subject_label[d->row_subject[i]]); permutation_piece(fp,verify," ");
      permutation_label(fp,verify,groups[cell/d->ncondition]); permutation_piece(fp,verify," ");
      permutation_label(fp,verify,conditions[cell%d->ncondition]); permutation_piece(fp,verify,"\n");
   }
   for (i=0;i<b->draws;i++) {
      const int *subjects=b->set->index+(size_t)i*d->nsubject;
      if (!THD_pls_bootstrap_rows(d,1,subjects,rows,err,sizeof(err))) ERROR_exit(PROGRAM ": %s",err);
      snprintf(line,sizeof(line),"draw %d",i+1); permutation_piece(fp,verify,line);
      for (j=0;j<d->nsubject;j++) { snprintf(line,sizeof(line)," %d",subjects[j]+1); permutation_piece(fp,verify,line); }
      snprintf(line,sizeof(line),"\nmap %d",i+1); permutation_piece(fp,verify,line);
      for (j=0;j<d->nrow;j++) { snprintf(line,sizeof(line)," %d",rows[j]+1); permutation_piece(fp,verify,line); }
      permutation_piece(fp,verify,"\n");
   }
   if (b->inner_draws) {
      permutation_piece(fp,verify,"inner_direction destination_to_outer_position\n");
      for (i=0;i<b->inner_set->nresample;i++) {
         snprintf(line,sizeof(line),"inner %d %d",i/b->inner_draws+1,i%b->inner_draws+1);
         permutation_piece(fp,verify,line);
         for (j=0;j<d->nsubject;j++) {
            snprintf(line,sizeof(line)," %d",b->inner_set->index[(size_t)i*d->nsubject+j]+1);
            permutation_piece(fp,verify,line);
         }
         permutation_piece(fp,verify,"\n");
      }
   }
   permutation_piece(fp,verify,"end\n"); free(rows);
   if (verify && (fgetc(fp)!=EOF || ferror(fp))) ERROR_exit(PROGRAM ": trailing/unreadable bootstrap replay data");
}

static double bootstrap_tolerance(const char *text, double fallback, const char *name)
{
   double value; char *end;
   if (!text) return fallback;
   errno=0; value=strtod(text,&end);
   if (errno || end==text || *end || !isfinite(value) || value<0 || value>=1)
      ERROR_exit(PROGRAM ": %s must be finite in [0,1)",name);
   return value;
}

/* A bootstrap validity mask is authoritative because AFNI readers can repair
   NaNs. Write zero for undefined cells, and reject unrepresentable finite
   values before writing any output, rather than creating false infinities. */
static float bootstrap_float(double value)
{
   float out;
   if (!isfinite(value)) return 0;
   if (fabs(value)>FLT_MAX) ERROR_exit(PROGRAM ": bootstrap value exceeds float output range");
   out=(float)value;
   if (value && !out) ERROR_exit(PROGRAM ": bootstrap value underflows float output range");
   return out;
}

/* Compare prospective paths through their existing parent directories, so
   ./name and absolute/symlinked-directory aliases cannot evade preflight. */
static int same_output(const char *a, const char *b)
{
   char *ac=strdup(a),*bc=strdup(b),*as,*bs,*ad,*bd;
   char ar[PATH_MAX],br[PATH_MAX]; int same;
   if (!ac || !bc) ERROR_exit(PROGRAM ": cannot allocate output path check");
   as=strrchr(ac,'/'); bs=strrchr(bc,'/');
   ad=as?ac:"."; bd=bs?bc:".";
   if (as) { *as++=0; if (!*ac) ad="/"; } else as=ac;
   if (bs) { *bs++=0; if (!*bc) bd="/"; } else bs=bc;
   same=!strcmp(a,b) || (!strcmp(as,bs) && realpath(ad,ar) && realpath(bd,br) && !strcmp(ar,br));
   free(ac); free(bc); return same;
}

/* Save algorithm choices, strict validity policy and all diagnostic counts.
   BSRs are descriptive stability summaries, never voxelwise z/p statistics. */
static void bootstrap_provenance(FILE *fp, const PLS_bootstraps *b,
   const THD_pls_bootstrap *r, const char *load, const char *save)
{
   int j;
   if (!r) { fputs("null",fp); return; }
   fprintf(fp,"{\"engine\":\"%s\",\"draws\":%d,\"seed\":%d,\"identity_inserted\":false,"
      "\"unit\":\"subject_within_group\",\"paired_X_Y\":true,\"load\":",PLS_BOOT_ENGINE,b->draws,b->seed);
   if (load) json_string(fp,load); else fputs("null",fp);
   fputs(",\"save\":",fp); if (save) json_string(fp,save); else fputs("null",fp);
   fprintf(fp,",\"gap_tolerance\":%.17g,\"match_tolerance\":%.17g,"
      "\"alignment\":\"optimal_absolute_joint_U_V_cosine_with_joint_sign\","
      "\"salience\":\"unit_V\",\"sd_denominator\":\"B-1\","
      "\"y_intervals\":{\"salience\":\"unit_U\",\"level\":0.95,",b->gap_tol,b->match_tol);
   if (r->ninner) {
      fputs("\"method\":\"nested_cone_projection_linear_type7\","
         "\"scope\":\"coordinates_within_one_U_mode\",\"cosine_threshold\":",fp);
      json_doubles(fp,r->u_cosine,r->k);
      fputs(",\"calibrated_level\":",fp); json_doubles(fp,r->calibrated_level,r->k);
      fprintf(fp,",\"inner_draws_per_outer\":%d,\"inner_seed\":%d,\"inner_engine\":\"%s\","
         "\"inner_index_direction\":\"destination_to_outer_position\","
         "\"policy\":\"all_outer_and_inner_fits_valid_per_mode_no_redraw\","
         "\"undefined\":\"NaN_bounds_valid_0\",\"numerical_flags\":[",r->ninner,b->inner_seed,PLS_NESTED_ENGINE);
      for (j=0;j<r->k;j++) fprintf(fp,"%s%d",j?",":"",r->u_flags[j]);
      fputs("],\"tail_unresolved\":[",fp);
      for (j=0;j<r->k;j++) fprintf(fp,"%s%d",j?",":"",r->tail_unresolved[j]);
      fputs("],\"tail_policy\":\"no_clipping_or_extrapolation_not_assessed_if_numerically_invalid\","
         "\"sample_storage_cap_MiB\":256,"
         "\"coverage\":\"research_m5_nested_cone_v1_first_two_population_modes_only\"},",fp);
   } else
   if (r->interval_method==THD_PLS_INTERVAL_CONE) {
      fputs("\"probabilities\":[0.05],\"method\":\"cone_projection_linear_type7\","
         "\"scope\":\"coordinates_within_one_U_mode\",\"cosine_threshold\":",fp);
      json_doubles(fp,r->u_cosine,r->k);
      fputs(",\"policy\":\"all_draws_valid_per_mode_no_redraw\","
         "\"undefined\":\"NaN_bounds_valid_0\",\"constant_identified\":\"unchanged_whole_vector_zero_width\","
         "\"sample_storage_cap_MiB\":256,\"coverage\":\"failed_m5_cone_gaussian_v1\"},",fp);
   } else fputs("\"probabilities\":[0.025,0.975],"
      "\"method\":\"percentile_linear_type7\",\"scope\":\"pointwise\",\"policy\":\"all_draws_valid_per_mode_no_redraw\","
      "\"undefined\":\"NaN_bounds_valid_0\",\"constant_identified\":\"valid_zero_width\","
      "\"sample_storage_cap_MiB\":256,\"coverage\":\"failed_m5_gaussian_v1\"},",fp);
   fprintf(fp,
      "\"policy\":\"all_draws_valid_per_mode_no_redraw\",\"coverage\":\"not_validated\","
      "\"maps_undefined\":\"zero_where_bsr_valid_is_zero\",\"statistic_codes\":false,"
      "\"refit_counts\":[%d,%d,%d,%d],\"refit_status_order\":[\"ok\",\"constant_X\",\"constant_Y\",\"rank_loss\"],"
      "\"mode_flags\":[",r->refit_count[0],r->refit_count[1],r->refit_count[2],r->refit_count[3]);
   for (j=0;j<r->k;j++) fprintf(fp,"%s%d",j?",":"",r->mode_flags[j]);
   fputs("],\"mode_counts\":[",fp);
   for (j=0;j<r->k;j++) fprintf(fp,"%s%d",j?",":"",r->mode_count[j]);
   fprintf(fp,"],\"flag_bits\":{\"reference_gap\":1,\"draw_gap\":2,\"ambiguous_match\":4,\"refit_degeneracy\":8},"
      "\"subspace_valid_draws\":%d,\"subspace_scope\":\"full_retained_space_conditional_on_valid_draws\","
      "\"subspace_U_V\":",r->subspace_count);
   { double overlap[]={r->subspace_u,r->subspace_v}; json_doubles(fp,overlap,2); }
   fputc('}',fp);
}

/* Explicit subject partitions, fixed before fitting. Each owned fold model
   learns all data-dependent state from its training subjects only. */
typedef struct {
   int split, nfold, *row_fold, *subject_fold, *ntest, **rows, **flags;
   char **labels; const char *column;
   THD_pls_model **fit;
   double **xs, **ys;
   THD_pls_alignment *alignment;
} PLS_evaluation;

static void evaluation_free(PLS_evaluation *e)
{
   int f;
   if (!e) return;
   for (f=0;f<e->nfold;f++) {
      THD_pls_free(e->fit[f]); free(e->rows[f]); free(e->xs[f]); free(e->ys[f]); free(e->flags[f]);
   }
   THD_pls_alignment_free(e->alignment);
   THD_sampleset_free_levels(e->labels,e->nfold);
   free(e->row_fold); free(e->subject_fold); free(e->ntest); free(e->rows);
   free(e->fit); free(e->xs); free(e->ys); free(e->flags); free(e);
}

/* Complete profiles must share a partition. Split halves fit their own
   subjects; CV trains on the complement and projects only the excluded fold. */
static PLS_evaluation *evaluation_fit(const THD_sampleset *ss, const THD_pls_design *d,
   const char *column, int split, int mode, int normalization, const float *x,
   int p, const float *y, int q, double tol)
{
   PLS_evaluation *e=allocate(1,sizeof(*e));
   unsigned char *selected=allocate(d->nsubject,1);
   int f,i,j,s,n; char err[512];
   e->split=split; e->column=column;
   if (!THD_sampleset_encode_column(ss,column,&e->row_fold,&e->labels,&e->nfold,err,sizeof(err))) ERROR_exit(PROGRAM ": %s",err);
   if (e->nfold<2 || (split && e->nfold!=2)) ERROR_exit(PROGRAM ": evaluation requires %s",split?"exactly two half labels":"at least two fold labels");
   e->subject_fold=allocate(d->nsubject,sizeof(int));
   for (s=0;s<d->nsubject;s++) e->subject_fold[s]=-1;
   for (i=0;i<d->nrow;i++) {
      s=d->row_subject[i];
      if (e->subject_fold[s]>=0 && e->subject_fold[s]!=e->row_fold[i]) ERROR_exit(PROGRAM ": subject %s crosses evaluation partitions",ss->subject_label[s]);
      e->subject_fold[s]=e->row_fold[i];
   }
   e->flags=allocate(e->nfold,sizeof(*e->flags));
   e->fit=allocate(e->nfold,sizeof(*e->fit)); e->ntest=allocate(e->nfold,sizeof(int));
   e->rows=allocate(e->nfold,sizeof(*e->rows));
   e->xs=allocate(e->nfold,sizeof(*e->xs)); e->ys=allocate(e->nfold,sizeof(*e->ys));
   for (f=0;f<e->nfold;f++) {
      for (s=0;s<d->nsubject;s++) selected[s]=split?(e->subject_fold[s]==f):(e->subject_fold[s]!=f);
      e->fit[f]=THD_pls_subject_fit(d,mode,normalization,x,p,y,q,tol,selected,err,sizeof(err));
      if (!e->fit[f]) ERROR_exit(PROGRAM ": evaluation partition %s: %s",e->labels[f],err);
      if(e->fit[f]->svd->rank) {
         const THD_svd *sv=e->fit[f]->svd;
         e->flags[f]=allocate(sv->rank,sizeof(int));
         for(i=0;i<sv->rank;i++) for(j=0;j<sv->r;j++)
            if(i!=j && fabs(sv->s[i]-sv->s[j])<=THD_PLS_ALIGN_GAP_TOL*sv->s[0]) e->flags[f][i]=THD_PLS_ALIGN_REFERENCE_GAP;
      }
      for (i=0;i<d->nrow;i++) if (e->row_fold[i]==f) e->ntest[f]++;
      n=e->ntest[f]; e->rows[f]=allocate(n,sizeof(int));
      for (i=j=0;i<d->nrow;i++) if (e->row_fold[i]==f) e->rows[f][j++]=i;
      if (!split && e->fit[f]->svd->rank) {
         int k=e->fit[f]->svd->rank,*cell=allocate(n,sizeof(int));
         float *tx=allocate((size_t)n*p,sizeof(float)),*ty=y?allocate((size_t)n*q,sizeof(float)):NULL;
         e->xs[f]=allocate((size_t)n*k,sizeof(double)); if(y)e->ys[f]=allocate((size_t)n*k,sizeof(double));
         for (i=0;i<n;i++) {
            int row=e->rows[f][i]; cell[i]=d->row_cell[row];
            for(j=0;j<p;j++)tx[(size_t)i*p+j]=x[(size_t)row*p+j];
            if(y)for(j=0;j<q;j++)ty[(size_t)i*q+j]=y[(size_t)row*q+j];
         }
         if (!THD_pls_project(e->fit[f],tx,ty,n,cell,e->xs[f],e->ys[f],err,sizeof(err))) ERROR_exit(PROGRAM ": evaluation partition %s: %s",e->labels[f],err);
         free(tx); free(ty); free(cell);
      }
   }
   free(selected);
   /* First declared half is the reference; unequal/zero ranks are explicit.
      A lower-rank second half cannot identify every reference mode. */
   if (split && e->fit[0]->svd->rank && e->fit[1]->svd->rank>=e->fit[0]->svd->rank) {
      e->alignment=THD_pls_align_features(e->fit[0],e->fit[1],THD_PLS_ALIGN_GAP_TOL,THD_PLS_ALIGN_MATCH_TOL,err,sizeof(err));
      if (!e->alignment) ERROR_exit(PROGRAM ": split-half alignment: %s",err);
   }
   return e;
}

/* Fold models are exported explicitly to audit training-only transforms and
   reproduce projection. No full-data rank, weights or alignment are reused. */
static void evaluation_provenance(FILE *fp, const PLS_evaluation *e, const intvec *vox)
{
   int f,i;
   fprintf(fp,"{\"kind\":\"%s\",\"column\":",e->split?"split_half":"subject_grouped_cv"); json_string(fp,e->column);
   fputs(",\"aggregation\":\"none_report_partitions_separately\",\"test_alignment\":false,\"gap_tolerance\":1e-6,\"match_tolerance\":1e-8,\"models\":[",fp);
   for (f=0;f<e->nfold;f++) {
      const THD_pls_model *m=e->fit[f]; const THD_svd *s=m->svd;
      if(f)fputc(',',fp);
      fputs("{\"partition\":",fp); json_string(fp,e->labels[f]);
      fprintf(fp,",\"training_rows\":%d,\"rank\":%d,\"thin_rank\":%d,\"feature_voxel_indices\":[",m->nrow,s->rank,s->r);
      for(i=0;i<m->p;i++)fprintf(fp,"%s%d",i?",":"",vox->ar[m->feature[i]]);
      fputs("],\"xmean\":",fp); json_doubles(fp,m->xmean,(size_t)m->ncell*m->p);
      fputs(",\"xscale\":",fp); json_doubles(fp,m->xscale,(size_t)m->ncell*m->p);
      if(m->q) {
         fputs(",\"ymean\":",fp);json_doubles(fp,m->ymean,(size_t)m->ncell*m->q);
         fputs(",\"yscale\":",fp);json_doubles(fp,m->yscale,(size_t)m->ncell*m->q);
      }
      fputs(",\"mode_flags\":[",fp);
      for(i=0;i<s->rank;i++)fprintf(fp,"%s%d",i?",":"",e->flags[f][i]);
      fputs("],\"s\":",fp);json_doubles(fp,s->s,s->r);
      fputs(",\"U\":",fp);json_doubles(fp,s->u,(size_t)s->n*s->r);
      fputs(",\"V\":",fp);json_doubles(fp,s->v,(size_t)s->p*s->r);
      fputc('}',fp);
   }
   fputs("]}",fp);
}

/* Evaluate centered correlation inside a test cell, never pooled across
   independently oriented folds. Fewer than two rows or zero variance => NaN. */
static double evaluation_correlation(const PLS_evaluation *e, const THD_pls_design *d,
   int f, int cell, int lv, int *count)
{
   int i,k=e->fit[f]->svd->rank; double mx=0,my=0,xx=0,yy=0,xy=0;
   *count=0;
   for(i=0;i<e->ntest[f];i++) if(d->row_cell[e->rows[f][i]]==cell) {
      double x=e->xs[f][(size_t)i*k+lv],y=e->ys[f][(size_t)i*k+lv];
      double dx=x-mx,dy=y-my;
      (*count)++; mx+=dx/(*count);my+=dy/(*count);
      xx+=dx*(x-mx);yy+=dy*(y-my);xy+=dx*(y-my);
   }
   return *count>=2 && xx>0 && yy>0 ? fmax(-1.,fmin(1.,xy/sqrt(xx)/sqrt(yy))) : NAN;
}

/* Explicit membership and per-partition summaries. Split-half signs use both
   independent fits; held-out CV has no such alignment or pooled score metric. */
static void evaluation_text(FILE *folds, FILE *scores, FILE *metrics,
   const PLS_evaluation *e, const THD_pls_design *d, const THD_pls_contrasts *ct)
{
   int f,i,j,k,c;
   fputs("# Columns: partition row subject role rank\n# role 0 training, 1 held-out; split halves: 0 own half, 2 excluded.\n",folds);
   fputs("# Columns: fold row lv X_score Y_score flags\n# Held-out only; task Y_score=NaN. No rows for split halves or rank-zero folds.\n",scores);
   for(f=0;f<e->nfold;f++) {
      int rank=e->fit[f]->svd->rank;
      for(i=0;i<d->nrow;i++) fprintf(folds,"%d %d %d %d %d\n",f+1,i+1,d->row_subject[i]+1,
         e->split?(e->row_fold[i]==f?0:2):(e->row_fold[i]==f),rank);
      if(!e->split) for(i=0;i<e->ntest[f];i++) for(k=0;k<rank;k++)
         fprintf(scores,"%d %d %d %.17g %.17g %d\n",f+1,e->rows[f][i]+1,k+1,e->xs[f][(size_t)i*rank+k],
            e->ys[f]?e->ys[f][(size_t)i*rank+k]:NAN,e->flags[f][k]);
   }
   if(e->split) {
      const THD_pls_model *a=e->fit[0],*b=e->fit[1]; const THD_pls_alignment *match=e->alignment;
      fputs("# Columns: reference_lv matched_lv valid flags U_cosine V_cosine subspace_U subspace_V subspace_valid\n"
            "# First half is reference; flags use bootstrap alignment bits. Rank loss/zero rank => flag 8. No confidence intervals.\n",metrics);
      for(k=0;k<(a->svd->rank?a->svd->rank:1);k++) {
         double u=NAN,v=NAN; int valid=match && !match->flags[k],source=match?match->source[k]:-1;
         if(valid) {
            u=v=0;
            for(i=0;i<a->svd->n;i++)u+=a->svd->u[(size_t)i*a->svd->r+k]*b->svd->u[(size_t)i*b->svd->r+source]*match->sign[k];
            for(i=j=0;i<a->p && j<b->p;) {
               if(a->feature[i]<b->feature[j])i++;
               else if(a->feature[i]>b->feature[j])j++;
               else { v+=a->svd->v[(size_t)i*a->svd->r+k]*b->svd->v[(size_t)j*b->svd->r+source]*match->sign[k];i++;j++; }
            }
         }
         fprintf(metrics,"%d %d %d %d %.17g %.17g %.17g %.17g %d\n",a->svd->rank?k+1:0,source+1,valid,match?match->flags[k]:8,u,v,
            match?match->subspace_u:NAN,match?match->subspace_v:NAN,match?match->subspace_valid:0);
      }
   } else if(e->fit[0]->mode==THD_PLS_BEHAVIOR) {
      fputs("# Columns: fold cell lv test_rows correlation valid flags\n# Within-cell held-out X/Y score correlation; no pooling, tuning, test alignment or p-values.\n",metrics);
      for(f=0;f<e->nfold;f++) for(c=0;c<d->ncell;c++) for(k=0;k<e->fit[f]->svd->rank;k++) {
         int n; double r=evaluation_correlation(e,d,f,c,k,&n);
         if(e->flags[f][k])r=NAN;
         fprintf(metrics,"%d %d %d %d %.17g %d %d\n",f+1,c+1,k+1,n,r,isfinite(r),e->flags[f][k]);
      }
   } else {
      fputs("# Columns: fold group contrast lv effect valid flags\n# Sum of prespecified unit-L2 contrast coefficients times held-out cell mean brain-LV scores within group. No pooled fold effect or p-values.\n",metrics);
      for(f=0;f<e->nfold;f++) for(j=0;j<ct->k;j++) for(c=0;c<d->ngroup;c++) for(k=0;k<e->fit[f]->svd->rank;k++) {
         double effect=0;int good=!e->flags[f][k],cc;
         for(cc=c*d->ncondition;cc<(c+1)*d->ncondition;cc++) {
            double mean=0; int n=0;
            for(i=0;i<e->ntest[f];i++) if(d->row_cell[e->rows[f][i]]==cc) {
               n++;mean+=(e->xs[f][(size_t)i*e->fit[f]->svd->rank+k]-mean)/n;
            }
            if(!n)good=0;
            effect+=ct->coefficient[(size_t)cc*ct->k+j]*mean;
         }
         fprintf(metrics,"%d %d %d %d %.17g %d %d\n",f+1,c+1,j+1,k+1,good?effect:NAN,good,e->flags[f][k]);
      }
   }
}

/* Global endpoints only. Monte Carlo intervals concern random-tail probability,
   not the effect or an individual voxel. Exact sets have no MC interval. */
static void inference_provenance(FILE *fp, const THD_pls_null *test, int task)
{
   int j;
   const char *names[]={"omnibus_sum_squares","leading_singular_value"};
   if (!test) { fputs("null",fp); return; }
   fprintf(fp,"{\"method\":\"unrotated_global_permutation\",\"calibration\":\"M4d_gaussian_v1\","
      "\"null\":\"%s\",\"exchangeable_unit\":\"%s\",\"restrictions\":\"%s\","
      "\"tail\":\"upper\",\"tie_relative_tolerance\":%.17g,\"identity_counted_once\":true,"
      "\"n_arrangements\":%d,\"is_exact\":%s,\"random_draws\":%d,\"failed_fits\":0,"
      "\"failure_policy\":\"abort_no_redraw\",\"feature_selection\":\"fixed_observed\","
      "\"rank_cutoff_applied\":false,\"confirmatory_family\":\"omnibus_only\","
      "\"contrast_tests\":false,\"voxelwise_tests\":false,"
      "\"mc_interval\":\"pointwise_95_percent_Wilson_for_random_tail_probability\",\"endpoints\":[",
      task?"within-subject condition-label exchangeability":"X-Y subject-profile pairing exchangeability within group",
      task?"condition rows":"complete Y subject profiles",
      task?"within subject; fixed group":"within group; preserve condition pairing and all Y columns",
      64*DBL_EPSILON,test->nperm,test->is_exact?"true":"false",test->is_exact?0:test->nperm-1);
   for (j=0;j<2;j++) {
      double interval[]={test->mc_low[j],test->mc_high[j]};
      fprintf(fp,"%s{\"name\":\"%s\",\"role\":\"%s\",\"observed\":%.17g,"
         "\"exceedances_including_identity\":%d,\"p_value\":%.17g,\"mc_tail_estimate\":",
         j?",":"",names[j],j?"secondary_exploratory":"primary_confirmatory",
         test->statistics[j],test->count[j],test->p[j]);
      if (test->is_exact) fputs("null",fp); else fprintf(fp,"%.17g",test->mc_tail[j]);
      fputs(",\"mc_tail_interval\":",fp);
      if (test->is_exact) fputs("null",fp); else json_doubles(fp,interval,2);
      fputc('}',fp);
   }
   fputs("]}",fp);
}

/* Persist fitted transforms with their feature and cell axes, so the maps and
   scores have unambiguous coordinates. This is provenance, not a model-loader
   format: projection is exposed through thd_pls, not an apply-model CLI. */
static void provenance(FILE *fp, const THD_sampleset *ss, const THD_pls_design *d,
   const THD_pls_model *m, const intvec *vox, char **groups, char **conditions,
   char **behav, double tol, const char *maskname, int argc, char **argv,
   const THD_pls_contrasts *ct, char **contrast_specs, char **contrast_names, const PLS_permutations *perm, const char *perm_load, const char *perm_save, const THD_pls_null *test, const PLS_bootstraps *boot, const THD_pls_bootstrap *bs,
   const char *boot_load, const char *boot_save, const PLS_evaluation *evaluation)
{
   int i,c,task=m->mode==THD_PLS_TASK; mat44 affine=DSET_CMAT(ss->dset[0],1);
   fprintf(fp,"{\n\"schema_version\":1,\"program\":\"3dPLS\",\"implementation\":\"%s\",\n\"afni_version\":",PLS_VERSION);
   json_string(fp,AFNI_VERSION_LABEL);
   fputs(",\n\"input_reader\":\"AFNI standard dataset/float-brick API\","
         "\"invalid_input_policy\":\"AFNI loader conventions\"",fp);
   fprintf(fp,",\n\"method\":\"pls\",\"mode\":\"%s\",\"normalization\":\"%s\",\n",
           task?"task":"behavior",task?"none":m->normalization==THD_PLS_CORRELATION?"correlation":"covariance");
   if (perm) {
      fprintf(fp,"\"permutation_mappings\":{\"engine\":\"%s\",\"mode\":\"%s\","
         "\"scope\":\"%s\",\"exact_requested\":%s,"
         "\"requested_random_draws\":%d,\"total_arrangements\":%d,\"is_exact\":%s,"
         "\"group_size\":%lld,\"seed\":%d,\"identity_slot\":0,\"load\":",
         PLS_PERM_ENGINE,task?"task":"behavior",test?"global_permutation_test":"mappings_only_no_inference",perm->exact_requested?"true":"false",
         perm->draws,perm->nperm,perm->is_exact?"true":"false",perm->group_size,perm->seed);
      if (perm_load) json_string(fp,perm_load); else fputs("null",fp);
      fputs(",\"save\":",fp); if (perm_save) json_string(fp,perm_save); else fputs("null",fp);
      fputs("},\n",fp);
   }
   if (task) fputs("\"task_centering\":\"within_group_equal_condition_mean\",\n",fp);
   fprintf(fp,"\"nrow\":%d,\"nsubject\":%d,\"ncell\":%d,\"n_behavior\":%d,\"n_mask\":%d,\"n_features\":%d,\n",
           d->nrow,d->nsubject,d->ncell,m->q,vox->nar,m->p);
   fprintf(fp,"\"rank\":%d,\"rank_tol\":%.17g,\"rank_cutoff\":%.17g,\"status\":\"%s\",\n",
           m->svd->rank,tol,m->svd->cutoff,m->svd->rank?"ok":task?"zero_centered_means":"zero_cross_covariance");
   /* Retain the old zero-valued exclusion counter for schema-1 readers. */
   fputs("\"cell_weighting\":\"equal\",\"input_precision\":\"float32 adapters\",\"fit_precision\":\"float64\",\n"
      "\"backend\":\"AFNI EISPACK svd_\",\"seed\":null,\"fit_threads\":1,\n"
      "\"mask_method\":\"explicit\",\"automask_nonfinite_excluded\":0,\"mask_input\":",fp);
   json_string(fp,maskname);
   fputs(",\n\"inference\":",fp); inference_provenance(fp,test,task);
   if (bs) { fputs(",\n\"bootstrap\":",fp); bootstrap_provenance(fp,boot,bs,boot_load,boot_save); }
   if (evaluation) { fputs(",\n\"evaluation\":",fp); evaluation_provenance(fp,evaluation,vox); }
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
      fputs(",\n\"contrasts\":{\"input\":",fp); json_string(fp,"inline");
      fputs(",\"expressions\":[",fp);
      for(i=0;i<ct->k;i++) { if(i)fputc(',',fp); json_string(fp,contrast_specs[i]); }
      fputc(']',fp);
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
   char **contrast_names=NULL,**contrast_specs=NULL;
   char *perm_count=NULL,*perm_seed=NULL,*perm_save=NULL,*perm_load=NULL;
   int perm_exact=0,perm_test=0; PLS_permutations permutations={0},*perm=NULL;
   THD_pls_null *test=NULL; int test_index=0;
   char *boot_count=NULL,*boot_seed=NULL,*boot_save=NULL,*boot_load=NULL,*boot_gap=NULL,*boot_match=NULL;
   char *boot_interval=NULL,*boot_inner=NULL; int interval_method=THD_PLS_INTERVAL_PERCENTILE;
   PLS_bootstraps bootstrap={0},*boot=NULL;
   THD_pls_bootstrap *bs=NULL; int boot_index=0;
   char *cv_column=NULL,*split_column=NULL; PLS_evaluation *evaluation=NULL; int eval_index=0;
   char *names[20], *mapnames[7], err[512], label[64];
   const char *suffix[]={".lv.1D",".ysal.1D",".scores.1D",".rows.tsv",".json",
                        ".contrasts.1D",".contrast_scores.1D",".contrast_coefficients.1D"};
   THD_datatable *table=NULL; THD_sampleset *ss; THD_sampleset_columns cols={"Subj",NULL,NULL,NULL,NULL};
   THD_pls_design *design; THD_pls_model *model;
   THD_pls_contrasts *ct=NULL;
   THD_3dim_dataset *maskset=NULL,*maps[7];
   int nopt=1,nused,q=0,ng,nc,*group,*condition;
   int i,j,k,c,nvox,normalization=THD_PLS_CORRELATION,rank,task,ncontrast=0,ntext,nmaps;
   double tol=THD_PLS_RANK_TOL,*xs=NULL,*ys=NULL,*coefficients=NULL,*cscores=NULL;
   float *x,*y=NULL; byte *mask; intvec vox; size_t len;
   FILE *fp[20];
   mainENTRY("3dPLS main"); machdep();
   if (argc==1) { help(); return 0; }
   for (i=1;i<argc;i++) if (!strcmp(argv[i],"-help") || !strcmp(argv[i],"-h")) { help(); return 0; }
   if (argc==2 && !strcmp(argv[1],"-ver")) { printf("3dPLS %s %s\n",PLS_VERSION,AFNI_VERSION_LABEL); return 0; }
   contrast_names=allocate(argc,sizeof(char *));
   contrast_specs=allocate(argc,sizeof(char *));
   while (nopt<argc) {
      char *opt=argv[nopt++], **dest=NULL;
      for (j=0;options[j] && strcmp(opt,options[j]);j++) { /* find supported option */ }
      if (!options[j]) ERROR_exit(PROGRAM ": unknown/unsupported option %s",opt);
      if (!strcmp(opt,"-permute_test")) { if(perm_test)ERROR_exit(PROGRAM ": duplicate -permute_test"); perm_test=1; continue; }
      if (!strcmp(opt,"-permute_exact")) { if(perm_exact)ERROR_exit(PROGRAM ": duplicate -permute_exact"); perm_exact=1; continue; }
      if (nopt>=argc) ERROR_exit(PROGRAM ": missing argument after %s",opt);
      if (!strcmp(opt,"-contrast")) {
         char *name;
         if (nopt+1>=argc) ERROR_exit(PROGRAM ": -contrast requires NAME and a quoted SYM expression");
         name=argv[nopt++];
         if(!*name || *name=='-') ERROR_exit(PROGRAM ": invalid contrast name");
         for(j=0;j<ncontrast;j++) if(!strcasecmp(name,contrast_names[j])) ERROR_exit(PROGRAM ": duplicate contrast name %s",name);
         contrast_names[ncontrast]=strdup(name);
         if(!contrast_names[ncontrast]) ERROR_exit(PROGRAM ": cannot copy contrast name");
         contrast_specs[ncontrast++]=argv[nopt++];
         continue;
      }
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
      else if (!strcmp(opt,"-permute")) dest=&perm_count;
      else if (!strcmp(opt,"-permute_seed")) dest=&perm_seed;
      else if (!strcmp(opt,"-permute_save")) dest=&perm_save;
      else if (!strcmp(opt,"-permute_load")) dest=&perm_load;
      else if (!strcmp(opt,"-cv_fold")) dest=&cv_column;
      else if (!strcmp(opt,"-split_half")) dest=&split_column;
      else if (!strcmp(opt,"-bootstrap")) dest=&boot_count;
      else if (!strcmp(opt,"-bootstrap_seed")) dest=&boot_seed;
      else if (!strcmp(opt,"-bootstrap_save")) dest=&boot_save;
      else if (!strcmp(opt,"-bootstrap_load")) dest=&boot_load;
      else if (!strcmp(opt,"-bootstrap_gap_tol")) dest=&boot_gap;
      else if (!strcmp(opt,"-bootstrap_match_tol")) dest=&boot_match;
      else if (!strcmp(opt,"-bootstrap_interval")) dest=&boot_interval;
      else if (!strcmp(opt,"-bootstrap_inner")) dest=&boot_inner;
      else ERROR_exit(PROGRAM ": unknown/unsupported option %s",opt);
      if (*dest) ERROR_exit(PROGRAM ": duplicate option %s",opt);
      *dest=argv[nopt++];
   }
   if (!method || strcmp(method,"pls") || !mode || (strcmp(mode,"behavior") && strcmp(mode,"task")))
      ERROR_exit(PROGRAM ": require explicit -method pls -mode behavior|task");
   task=!strcmp(mode,"task");
   if (!table || !prefix || !*prefix) ERROR_exit(PROGRAM ": a data table and -prefix are required");
   if (task && (behavior || norm)) ERROR_exit(PROGRAM ": -behav and -normalization are only valid in behavior mode");
   if (!task && (!behavior || ncontrast)) ERROR_exit(PROGRAM ": behavior mode requires -behav and does not accept -contrast");
   if (!maskname) ERROR_exit(PROGRAM ": -mask DSET is required");
   if (cv_column && split_column) ERROR_exit(PROGRAM ": choose -cv_fold or -split_half per run");
   if (cv_column && task && !ncontrast) ERROR_exit(PROGRAM ": task -cv_fold requires prespecified inline -contrast coefficients");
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
   if (perm_count || perm_exact || perm_seed || perm_save || perm_load) {
      FILE *input=NULL;
      if ((perm_count!=NULL)+perm_exact+(perm_load!=NULL)!=1 ||
          (perm_seed && (perm_load || perm_exact)) || (!perm_load && !perm_save))
         ERROR_exit(PROGRAM ": choose -permute N or -permute_exact with -permute_save FILE, or -permute_load FILE; seed only with -permute");
      perm=&permutations; perm->mode=task?THD_PLS_TASK:THD_PLS_BEHAVIOR;
      perm->exact_requested=perm_exact;
      if (perm_count) {
         perm->draws=permutation_integer(perm_count,1,"-permute");
         if (perm->draws==INT_MAX) ERROR_exit(PROGRAM ": -permute must be below INT_MAX (identity is additional)");
         perm->seed=perm_seed?permutation_integer(perm_seed,0,"-permute_seed"):1;
      }
      if (perm_load) {
         input=fopen(perm_load,"rb");
         if (!input) ERROR_exit(PROGRAM ": cannot open permutation replay %s",perm_load);
         permutation_header(input,perm);
      }
      if (perm_save && THD_is_file(perm_save)) ERROR_exit(PROGRAM ": output already exists: %s",perm_save);
      permutation_build(perm,design);
      if (input) {
         permutation_text(input,1,perm,design,ss,groups,conditions);
         if (fclose(input)) ERROR_exit(PROGRAM ": cannot close replay input");
      }
      INFO_message(PROGRAM ": %s mappings: %d arrangements including identity; %s",
         task?"within-subject condition":"within-group subject-profile",perm->nperm,
         perm->is_exact?"exact":"Monte Carlo");
   }
   if (boot_count || boot_seed || boot_save || boot_load || boot_gap || boot_match || boot_interval || boot_inner) {
      FILE *input=NULL;
      if ((boot_count!=NULL)+(boot_load!=NULL)!=1 || (boot_seed && !boot_count))
         ERROR_exit(PROGRAM ": choose -bootstrap B or -bootstrap_load FILE; seed only with -bootstrap");
      boot=&bootstrap; boot->mode=task?THD_PLS_TASK:THD_PLS_BEHAVIOR;
      if (boot_interval) {
         if (!strcmp(boot_interval,"nested")) interval_method=THD_PLS_INTERVAL_NESTED;
         else if (!strcmp(boot_interval,"cone")) interval_method=THD_PLS_INTERVAL_CONE;
         else if (strcmp(boot_interval,"percentile")) ERROR_exit(PROGRAM ": -bootstrap_interval must be percentile, cone, or nested");
      }
      if (boot_inner && (interval_method!=THD_PLS_INTERVAL_NESTED || boot_load))
         ERROR_exit(PROGRAM ": -bootstrap_inner requires generated nested bootstraps; replay reads its saved count");
      boot->gap_tol=bootstrap_tolerance(boot_gap,THD_PLS_ALIGN_GAP_TOL,"-bootstrap_gap_tol");
      boot->match_tol=bootstrap_tolerance(boot_match,THD_PLS_ALIGN_MATCH_TOL,"-bootstrap_match_tol");
      if (boot_count) {
         boot->draws=permutation_integer(boot_count,2,"-bootstrap");
         boot->seed=boot_seed?permutation_integer(boot_seed,0,"-bootstrap_seed"):1;
         if (interval_method==THD_PLS_INTERVAL_NESTED) {
            boot->inner_draws=boot_inner?permutation_integer(boot_inner,2,"-bootstrap_inner"):199;
            boot->inner_seed=(int)(((unsigned)boot->seed^PLS_NESTED_SEED_XOR)%2147483647u);
         }
      } else {
         input=fopen(boot_load,"rb");
         if (!input) ERROR_exit(PROGRAM ": cannot open bootstrap replay %s",boot_load);
         bootstrap_header(input,boot);
         if ((interval_method==THD_PLS_INTERVAL_NESTED)!=(boot->inner_draws>0))
            ERROR_exit(PROGRAM ": nested replay requires a two-level file and -bootstrap_interval nested");
      }
      if (boot_save && THD_is_file(boot_save)) ERROR_exit(PROGRAM ": output already exists: %s",boot_save);
      if (boot_save && perm_save && same_output(boot_save,perm_save)) ERROR_exit(PROGRAM ": bootstrap and permutation output paths collide");
      bootstrap_build(boot,design);
      if (input) {
         bootstrap_text(input,1,boot,design,ss,groups,conditions);
         if (fclose(input)) ERROR_exit(PROGRAM ": cannot close bootstrap replay input");
      }
   }
   if (perm_test && !perm) ERROR_exit(PROGRAM ": -permute_test requires generated or verified replay mappings");
   if (!task) {
      y=THD_sampleset_numeric_columns(ss,(const char *const *)behav,q,err,sizeof(err));
      if (!y) ERROR_exit(PROGRAM ": %s",err);
   }
   if (ncontrast) coefficients=inline_contrasts(contrast_specs,contrast_names,ncontrast,groups,ng,conditions,nc);
   for (i=0;i<ss->ndset;i++) check_grid(ss->dset[i],ss->dset[0],ss->dset_name[i]);
   nvox=ss->nvox;
   {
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
   }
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
   if (ncontrast) {
      ct=THD_pls_contrast_fit(model,coefficients,ncontrast,err,sizeof(err));
      if (!ct) ERROR_exit(PROGRAM ": %s",err);
      cscores=allocate((size_t)ss->nsample*ncontrast,sizeof(double));
      if (!THD_pls_contrast_project(model,ct,x,ss->nsample,design->row_cell,cscores,err,sizeof(err)))
         ERROR_exit(PROGRAM ": %s",err);
   }
   if (perm_test) {
      INFO_message(PROGRAM ": testing %s; %s; omnibus primary, leading LV exploratory; calibration scope: M4d_gaussian_v1",
         task?"condition-label exchangeability":"X-Y subject-profile pairing exchangeability",
         task?"conditions within subjects, groups fixed":"Y profiles within groups, conditions paired");
      test=THD_pls_permutation_test(design,model,x,y,perm->nperm,perm->rows,perm->is_exact,err,sizeof(err));
      if (!test) ERROR_exit(PROGRAM ": %s",err);
   }
   if (boot) {
      if (!rank) ERROR_exit(PROGRAM ": bootstrap requires a nonzero observed rank");
      INFO_message(PROGRAM ": bootstrap: %d paired subject draws within group; strict all-draw mode validity",boot->draws);
      if (interval_method==THD_PLS_INTERVAL_NESTED)
         bs=THD_pls_bootstrap_run_nested(design,model,x,y,boot->draws,boot->set->index,
            boot->inner_draws,boot->inner_set->index,boot->gap_tol,boot->match_tol,err,sizeof(err));
      else bs=THD_pls_bootstrap_run_interval(design,model,x,y,boot->draws,boot->set->index,boot->gap_tol,boot->match_tol,
         interval_method,err,sizeof(err));
      if (!bs) ERROR_exit(PROGRAM ": %s",err);
      for (k=0;k<rank;k++) if (bs->mode_flags[k])
         WARNING_message(PROGRAM ": bootstrap LV%d is undefined (flags=%d, usable draws=%d/%d); see bootstrap diagnostics",k+1,bs->mode_flags[k],bs->mode_count[k],bs->nboot);
   }
   if (bs && bs->ninner) for (k=0;k<rank;k++) if (bs->u_flags[k] || bs->tail_unresolved[k])
      WARNING_message(PROGRAM ": calibrated U interval LV%d undefined (two-level flags=%d, unresolved tail=%d); see boot_y and bootstrap_inner diagnostics",
         k+1,bs->u_flags[k],bs->tail_unresolved[k]);
   if (cv_column || split_column) evaluation=evaluation_fit(ss,design,cv_column?cv_column:split_column,split_column!=NULL,
      task?THD_PLS_TASK:THD_PLS_BEHAVIOR,normalization,x,vox.nar,y,q,tol);
   free(x); free(y);
   stem=strdup(prefix); if (!stem) ERROR_exit(PROGRAM ": cannot copy output prefix");
   len=strlen(stem);
   if (len>7 && !strcmp(stem+len-7,".nii.gz")) { stem[len-7]='\0'; ext=".nii.gz"; }
   else if (len>4 && !strcmp(stem+len-4,".nii")) { stem[len-4]='\0'; ext=".nii"; }
   ntext=ct?8:5; nmaps=ct?4:3;
   for (i=0;i<ntext;i++) { names[i]=path_name(stem,suffix[i],""); if(THD_is_file(names[i]))ERROR_exit(PROGRAM ": output already exists: %s",names[i]); }
   test_index=ntext;
   if (test) {
      names[ntext++]=path_name(stem,".perm_null.1D","");
      names[ntext++]=path_name(stem,".perm_test.1D","");
      for (i=test_index;i<ntext;i++) if (THD_is_file(names[i])) ERROR_exit(PROGRAM ": output already exists: %s",names[i]);
   }
   boot_index=ntext;
   if (bs) {
      names[ntext++]=path_name(stem,".bootstrap.1D","");
      names[ntext++]=path_name(stem,".bootstrap_draws.1D","");
      names[ntext++]=path_name(stem,".boot_y.1D","");
      if (bs->ninner) names[ntext++]=path_name(stem,".bootstrap_inner.1D","");
      for (i=boot_index;i<ntext;i++) if (THD_is_file(names[i])) ERROR_exit(PROGRAM ": output already exists: %s",names[i]);
   }
   eval_index=ntext;
   if(evaluation) {
      names[ntext++]=path_name(stem,".eval_folds.1D","");
      names[ntext++]=path_name(stem,".eval_scores.1D","");
      names[ntext++]=path_name(stem,".eval_metrics.1D","");
      for(i=eval_index;i<ntext;i++) if(THD_is_file(names[i])) ERROR_exit(PROGRAM ": output already exists: %s",names[i]);
   }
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
   if (bs) {
      const char *suffixes[]={".bsr",".boot_se",".bsr_valid"};
      const char *labels[]={"bsr","boot_se","bsr_valid"};
      for (i=0;i<3;i++) {
         int mi=nmaps++;
         mapnames[mi]=path_name(stem,suffixes[i],ext);
         maps[mi]=new_map(ss->dset[0],mapnames[mi],rank,argc,argv);
         for (k=0;k<rank;k++) {
            float *v;
            snprintf(label,sizeof(label),"LV%d_%s",k+1,labels[i]); map_brick(maps[mi],k,label);
            v=DSET_ARRAY(maps[mi],k);
            for (j=0;j<model->p;j++) {
               size_t ix=(size_t)j*rank+k;
               v[vox.ar[model->feature[j]]]=i==2?bs->valid[ix]:bootstrap_float(i==0?bs->bsr[ix]:bs->se[ix]);
            }
         }
      }
   }
   /* Preflight BOTH exports before creating either; include all bootstrap maps
      and diagnostics in collision checks, including equivalent path spellings. */
   for (j=0;j<2;j++) {
      const char *output=j?boot_save:perm_save;
      if (!output) continue;
      for (i=0;i<ntext;i++) if (same_output(output,names[i])) ERROR_exit(PROGRAM ": index output collides with %s",names[i]);
      for (i=0;i<nmaps;i++) {
         int collision=same_output(output,mapnames[i]);
         if (maps[i]) {
            char *compressed=path_name(DSET_BRIKNAME(maps[i]),".gz","");
            collision=collision || same_output(output,DSET_HEADNAME(maps[i])) ||
               same_output(output,DSET_BRIKNAME(maps[i])) || same_output(output,compressed);
            free(compressed);
         }
         if (collision) ERROR_exit(PROGRAM ": index output collides with %s",mapnames[i]);
      }
   }
   /* Reserve the extra output before standard outputs; exclusive creation
      also catches aliases of input/existing files, without checksumming them. */
   if (perm_save) {
      FILE *output;
      output=new_text(perm_save); permutation_text(output,0,perm,design,ss,groups,conditions);
      close_text(output,perm_save);
   }
   if (boot_save) {
      FILE *output=new_text(boot_save);
      bootstrap_text(output,0,boot,design,ss,groups,conditions); close_text(output,boot_save);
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
   if (test) {
      FILE *nullfp=fp[test_index],*summaryfp=fp[test_index+1];
      fputs("# Columns: arrangement omnibus_sum_squares leading_singular_value\n"
            "# Arrangement 1 is observed identity; all retained and discarded singular values enter omnibus.\n",nullfp);
      for (i=0;i<test->nperm;i++) fprintf(nullfp,"%d %.17g %.17g\n",i+1,test->statistics[(size_t)i*2],test->statistics[(size_t)i*2+1]);
      fputs("# Columns: endpoint observed exceedances_including_identity n_arrangements p_value mc_tail_estimate mc_low95 mc_high95\n"
            "# endpoint 1: omnibus primary; endpoint 2: leading LV secondary/exploratory.\n"
            "# MC interval: pointwise Wilson for random-tail probability, excluding identity; NaN for exact enumeration.\n"
            "# No contrast/voxelwise significance; calibration scope: M4d_gaussian_v1.\n",summaryfp);
      for (j=0;j<2;j++) fprintf(summaryfp,"%d %.17g %d %d %.17g %.17g %.17g %.17g\n",j+1,
         test->statistics[j],test->count[j],test->nperm,test->p[j],test->mc_tail[j],test->mc_low[j],test->mc_high[j]);
      INFO_message(PROGRAM ": omnibus p=%.8g; exploratory leading-LV p=%.8g",test->p[0],test->p[1]);
   }
   if (bs) {
      FILE *summary=fp[boot_index],*draws=fp[boot_index+1];
      fputs("# Columns: lv usable_draws requested_draws flags valid_voxels zero_sd_voxels\n"
            "# Flags: 1 reference gap, 2 draw gap, 4 ambiguous match, 8 degenerate refit; bitwise sum.\n"
            "# Any flagged mode has undefined BSR/SD summaries. Zero SD has undefined BSR.\n",summary);
      for (k=0;k<rank;k++) {
         int valid=0,zero=0;
         for (j=0;j<model->p;j++) { size_t ix=(size_t)j*rank+k; valid+=bs->valid[ix]!=0; zero+=bs->se[ix]==0; }
         fprintf(summary,"%d %d %d %d %d %d\n",k+1,bs->mode_count[k],bs->nboot,bs->mode_flags[k],valid,zero);
      }
      fputs("# Columns: draw refit_status\n# Status: 0 ok, 1 constant X, 2 constant Y, 3 rank loss. No identity inserted.\n",draws);
      for (i=0;i<bs->nboot;i++) fprintf(draws,"%d %d\n",i+1,bs->status[i]);
      {
         FILE *intervals=fp[boot_index+2];
         fputs("# Columns: cell y_column lv observed_U lower95 upper95 valid usable_draws requested_draws flags",intervals);
         if (bs->ninner) fputs(" calibrated_level tail_unresolved",intervals);
         fputs("\n# Unit U saliences; same cell/Y indices as ysal.1D (task y_column=0).\n"
               "# All draws required per mode; invalid bounds are NaN.\n"
               "# Flags: 1 reference gap, 2 draw gap, 4 ambiguous match, 8 degenerate refit; bitwise sum.\n",intervals);
         if (bs->ninner)
            fputs("# Nested calibrated cone projections; per-mode, not across modes.\n"
                  "# Flags combine both levels; usable_draws counts OUTER draws only.\n"
                  "# Extra columns after flags: calibrated_level tail_unresolved.\n"
                  "# Numerical failure => level NaN, tail not assessed; otherwise unresolved level => inf, bounds NaN.\n"
                  "# Undefined intervals do not alter outer-only BSRs. Inner diagnostics: bootstrap_inner.1D.\n",intervals);
         else if (bs->interval_method==THD_PLS_INTERVAL_CONE)
            fputs("# Nominal 95% cone projections across U coordinates within ONE mode; not across modes.\n"
                  "# Cosine cutoff: type-7 p=.05; thresholds in JSON. Coverage gate m5_cone_gaussian_v1 failed.\n",intervals);
         else fputs("# Pointwise nominal 95% percentile intervals; linear index (B-1)*p at p=.025,.975.\n"
                    "# Identified constants have valid zero-width intervals. No bias/multiplicity correction.\n"
                    "# Coverage gate m5_gaussian_v1 failed; exploratory intervals.\n",intervals);
         for (c=0;c<design->ncell;c++) for (j=0;j<(task?1:q);j++) for (k=0;k<rank;k++) {
            size_t row=(size_t)c*(task?1:q)+j,ix=row*rank+k;
            fprintf(intervals,"%d %d %d %.17g %.17g %.17g %d %d %d %d",
               c+1,task?0:j+1,k+1,model->svd->u[row*model->svd->r+k],
               bs->u_low[ix],bs->u_high[ix],bs->u_valid[ix],bs->mode_count[k],bs->nboot,
               bs->ninner?bs->u_flags[k]:bs->mode_flags[k]);
            if (bs->ninner) fprintf(intervals," %.17g %d",bs->calibrated_level[k],bs->tail_unresolved[k]);
            fputc('\n',intervals);
         }
      }
      if (bs->ninner) {
         FILE *inner=fp[boot_index+3];
         fputs("# Columns: outer_draw lv usable_inner requested_inner inner_flags ok constant_X constant_Y rank_loss\n"
               "# Inner refit statuses are counted once per outer parent, repeated for each LV.\n"
               "# Flags use the same 1/2/4/8 bits, mapped to observed modes. Failed outer parent => flags 8, usable 0.\n"
               "# All requested inner fits are evaluated, including after an outer failure.\n",inner);
         for (i=0;i<bs->nboot;i++) for (k=0;k<rank;k++) {
            size_t ix=(size_t)i*rank+k,st=(size_t)i*4;
            fprintf(inner,"%d %d %d %d %d %d %d %d %d\n",i+1,k+1,bs->inner_count[ix],bs->ninner,
               bs->inner_flags[ix],bs->inner_status[st],bs->inner_status[st+1],bs->inner_status[st+2],bs->inner_status[st+3]);
         }
      }
   }
   if(evaluation) evaluation_text(fp[eval_index],fp[eval_index+1],fp[eval_index+2],evaluation,design,ct);
   provenance(fp[4],ss,design,model,&vox,groups,conditions,behav,tol,maskname,argc,argv,ct,contrast_specs,contrast_names,perm,perm_load,perm_save,test,boot,bs,boot_load,boot_save,evaluation);
   for (i=0;i<ntext;i++) close_text(fp[i],names[i]);
   for (i=0;i<nmaps;i++) if (maps[i]) {
      THD_load_statistics(maps[i]);
      if (DSET_write(maps[i])!=True) ERROR_exit(PROGRAM ": failed writing %s",mapnames[i]);
      DSET_delete(maps[i]);
   }
   INFO_message(PROGRAM ": %d subjects, %d cells, %d/%d retained features, %d retained LVs",
                ss->nsubject,design->ncell,model->p,vox.nar,rank);
   if (!rank) WARNING_message(PROGRAM ": zero %s; no salience dataset written",task?"centered cell means":"cross-covariance");
   evaluation_free(evaluation);
   THD_pls_free(model); THD_pls_design_free(design); THD_sampleset_free(ss);
   THD_sampleset_free_levels(groups,ng); THD_sampleset_free_levels(conditions,nc);
   if (maskset) DSET_delete(maskset);
   for (i=0;i<q;i++) free(behav[i]);
   free(behav); free(group); free(condition);
   for (i=0;i<ntext;i++) free(names[i]);
   for (i=0;i<nmaps;i++) free(mapnames[i]);
   for (i=0;i<ncontrast;i++) free(contrast_names[i]);
   free(contrast_specs); free(contrast_names); free(coefficients); free(cscores); THD_pls_contrasts_free(ct);
   THD_pls_bootstrap_free(bs); THD_resample_set_free(bootstrap.set); THD_resample_set_free(bootstrap.inner_set);
   THD_pls_null_free(test); free(permutations.rows);
   free(stem); free(vox.ar); free(mask); free(xs); free(ys); return 0;
}
