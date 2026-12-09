# 3dPLS: design recommendations and implementation milestones

## Current focus after the CCA split

`3dPLS` now owns **PLS correlation and PLS regression**. CCA has its own command
and [planning document](3dCCA_PLAN.md). The current release gate is M6: Linux
Make/CMake validation, a pinned public-data comparison, and final release review.
Formal group comparisons and M10–M12 are future extensions, not release blockers.
The user set the extension priority on 2026-12-08: formal group comparisons
first, time-series/trial-level designs second, and ROI/surface/searchlight
analyses third. Group comparisons now target brain–behavior correlations in a
shared PLS representation learned independently of evaluation subjects (Section
32). Start with GC0 design work; M6 release checks remain open.
This priority does not waive any estimator's scientific or release gates.

## Milestone overview — updated 2026-12-08

“Complete” means complete for the documented, tested scope, not every possible
design. The prerequisites column distinguishes what is needed to start from
checks still required to finish. M6 remains open as a release milestone. The
user authorized M7 implementation before those release gates close; Section 33
records its scope and validation. CCA and its planned variants have now moved
to the separate [3dCCA plan](3dCCA_PLAN.md) and `3dCCA` command. Their completion
is not a prerequisite for releasing PLSC. Later spatial/time-series extensions
remain optional work with their own scientific gates.

| Milestone | Brief description | Completed? | Prerequisites / remaining completion gates |
| --- | --- | --- | --- |
| M0 | Freeze PLSC designs, numerical conventions and independent references | Yes | Repository/dependency audit; explicit estimands, layouts and validation criteria. |
| M1 | Minimal shared SVD/numerical API | Yes — minimal scope | M0 contracts and caller baselines; numerical/error-path checks in both builds. Broad migration of other callers is outside this completed scope. |
| M2 | Behavioral PLS fitting, maps, scores and provenance | Yes | M0/M1; independent behavioral oracle and input/geometry validation. |
| M3 | Task PLS and inline fixed contrasts | Yes — descriptive contrasts | M0–M2 infrastructure; explicit within-group centering and contrast conventions. Contrast significance and group main effects are separate work. |
| M4 | Global PLSC permutation inference and calibration | Yes — frozen calibration family | M2/M3 fits; valid subject/condition mappings, exact references and predeclared null-error checks. See M4a–d below. |
| M5 | Bootstrap uncertainty, alignment, stability and held-out evaluation | Yes — scoped nested-calibration solution | Validated fits/resampling; independent alignment, leakage and coverage checks. Percentile/ordinary-cone intervals remain exploratory after failed coverage gates. See M5a–f below. |
| M6 | Release the PLSC MVP | **No — in progress** | M0–M5 scoped prerequisites are complete. Still needed: Linux Make/CMake validation, a pinned public-data comparison, and final documentation/history/full release review. macOS checks, benchmark and main-suite integration are complete. |
| M7 | PLS regression using the shared 3dMVPA engine; components and VIP | Yes — scoped front end | Shared component-state, output/SE and grouped model-selection contracts implemented and validated (Section 33). User authorized proceeding before M6 closes; this does not complete M6 or validate PLSR inference. |
| M8 | Classical CCA | Moved to 3dCCA | See [3dCCA_PLAN.md](3dCCA_PLAN.md); no longer part of this command or the M6 release gate. |
| M9 | Ridge/sparse CCA | Moved to 3dCCA | Future work in the separate CCA plan, with independent estimator/inference gates. |
| M10 | ROI, surface and searchlight analyses | No — not started | M6 and a validated target estimator; define spatial units, geometry/node mapping, searchlight statistics and correction families before enabling each domain. |
| M11 | Seed, multiblock and continuous time-series/naturalistic designs | No — not started | M6 and a validated chosen estimator; first define the multi-subject/stimulus estimand, block weighting, lag/run/censor rules, temporal CV and valid temporal nulls. No `-timeseries` syntax is frozen yet. |
| M12 | Trial-level designs, QC and interoperability; deferred temporal extensions | No — not started | Separate reviewed estimands/designs first. Trial dependence and beta uncertainty, QC interpretation and RDM embeddings each need their own contract; sliding-window/multiset/3dInSync bridges also need the applicable M11 foundations. |

Implemented submilestones are listed explicitly so that implementation and
calibration status are not conflated:

| Submilestone | Brief description | Completed? | What must precede it |
| --- | --- | --- | --- |
| M4a | Permutation mappings and verified index replay | Yes | M2/M3 design identities; frozen exchangeability units and mapping rules. |
| M4b | Omnibus/leading-LV null statistics and p-values | Yes | M4a; exact enumeration, tail/tie and identity-counting conventions. |
| M4c | Permutation CLI, outputs and provenance | Yes | M4a/M4b; explicit separation of generated mappings from requested inference. |
| M4d | Frozen Gaussian null calibration | Yes — stated family only | M4a–c; independent oracle and preregistered scenarios/error-rate gates. |
| M5a | Subject bootstrap mappings and paired refits | Yes | Validated fits and subject/cell identities; whole-subject resampling contract. |
| M5b | Mode matching, joint sign alignment and streaming BSRs | Yes | M5a; explicit gap/rank/ambiguous-match and zero-SD policies. |
| M5c | Bootstrap CLI, replay, BSR/SD/validity outputs | Yes | M5a/M5b; stable index, output and degeneracy contracts. |
| M5d | Aligned Y/cell interval estimation | Yes — implementation | M5a–c; interval estimand and undefined-value policy. Coverage claims additionally require M5f. |
| M5e | Grouped held-out evaluation and split-half stability | Yes | Validated fits/projection/alignment; training-only transforms and subject-separated splits. |
| M5f | Interval coverage investigation and calibrated correction | Yes — nested method's scoped gate | M5a–e; frozen coverage/failure gates, independent research confirmation and production parity. Original percentile/ordinary-cone methods failed; Sections 28–29 record the nested solution and limits. |

The **GC extension** is the next extension priority, separately from M6.
Section 32 contains the proposed syntax and scientific contracts; none of its
new options is implemented. Section 32.7 records the GC0 starting work and
the subsequent time-series/trial-level and spatial queue. Existing milestone
numbers remain stable; their numeric order no longer denotes work priority.

| Milestone | Brief description | Completed? | What must precede it |
| --- | --- | --- | --- |
| GC0 | Freeze shared PLS learner, held-out relationship target and protocol | In planning — refocused, not frozen | Section 32: common projections, discovery/evaluation isolation, score-correlation contrast, failure/output contracts and calibration manifest. |
| GC1 | Independent shared-fit and group-correlation inference research | No — not started | GC0; influence derivation, numerical/leakage references, fixed-artifact and end-to-end null/power confirmation. |
| GC2 | Shared-representation comparison: two groups, one condition, one LV | No — not started | Passing GC1 evidence; production/reference parity and existing regressions. M6 remains a release prerequisite. |
| GC3 | Repeated conditions and multiple named group contrasts | No — not started | GC2; joint-subject inference and independent partial-null/multiplicity confirmation. |
| GC4 | Conditional correlation-difference intervals and release | No — not started | Separate coverage/width/undefined gates, public-data illustration, cross-platform checks and final documentation. |

Status: M0, minimal M1 SVD extraction, M2 behavioral PLS, M3 task PLS/fixed
contrasts, M4a mappings/replay, and M4b global null statistics/p-values are
implemented. M4c CLI/provenance is implemented and fresh Make/CMake checks pass.
M4d's frozen Gaussian calibration family is complete (Section 17). M4 is
complete for that documented scope. M5a bootstrap mappings/paired refits are
implemented, along with M5b mode matching/signs and streaming BSRs. M5c adds
bootstrap CLI/index replay, BSR/SD/validity maps and diagnostics (Section 20).
M5d adds aligned unit-U Y/cell percentile intervals (Section 21). M5e adds
subject-grouped held-out evaluation and split-half stability (Section 22).
M5f's original percentile and ordinary-cone coverage audits failed; those
methods remain exploratory. Section 28's nested-cone research method passes
its frozen six-scenario gate. Section 29 implements that method in production
with two-level replay, explicit validity diagnostics, and Make/CMake parity
against the research construction. M6 release checks have started (Section 30),
and main-suite PLS test integration is complete (Section 31), but the release
remains open. M7 now implements the shared PLS-regression front end with
independent validation (Section 33). CCA fitting and inference are now owned by
`3dCCA`; their scientific contracts and validation records moved to
[3dCCA_PLAN.md](3dCCA_PLAN.md). PLSC and PLSR behavior is preserved by the split.
Section 25 makes `-mask` mandatory and removes `-automask`.
Section 27 records the undercoverage diagnosis; Sections 28–29 record the
scoped correction and its limitations, not a universal coverage guarantee.
`3dFiniteMask` and fixed-contrast significance testing remain separate follow-ups.
Section 32 now plans a shared PLS representation and tests of group differences
in held-out brain–behavior score correlations. It specifies independent learning,
a conditional target and separate method/validation gates. Mean-response tests
are deferred. This is design work only; none of the new options is implemented.
Prepared: 2026-11-30.
Repository inspected: branch `petepls`, commit `61d1828a4`.
Starting material: the supplied `3dPLS_PLAN.md` design draft.

## 1. Recommended direction

Build a scientifically testable PLS-correlation (PLSC) program first, with
whole-mask volume input, task and behavioral designs, subject-aware resampling,
and explicit output semantics. PLS regression is implemented; CCA and its
planned variants now belong to the separate 3dCCA command/plan. Preserve the broader
vision, but do not make all five estimators or a migration of every existing
linear-algebra implementation prerequisites for a useful first release.

The main changes recommended relative to the supplied draft are:

1. **Separate the design builder from the decomposition.** Mean-centered task
   PLS decomposes centered cell means; behavioral PLS decomposes correlations
   or covariances. A generic `Y'X` expression does not fully specify both.
2. **Specify the estimand and null before implementing resampling.** Condition
   relabeling, subject reassignment, group relabeling, and time-series nulls
   answer different questions. A `Subj/Run/Group` table alone is insufficient
   to choose a universally valid null.
3. **Keep bootstrap alignment separate from permutation testing.** Recommend
   unrotated singular-value nulls initially, with calibrated global inference;
   alignment of bootstrap maps is a separate convention requiring validation.
4. **Do not assign `fizt` metadata to raw saliences or bootstrap ratios.** A
   bootstrap ratio is an estimate divided by its bootstrap standard error,
   not automatically a standard-normal statistic or a voxelwise corrected test.
5. **Use direct thin SVD as the correctness baseline.** The small `RR'` route
   may be a later optimization, but squares the condition number and requires
   safeguards when reconstructing weak singular vectors.
6. **Audit actual APIs before promising reuse.** Existing ridge regression and
   elastic-net estimators are useful infrastructure, not complete rCCA or PMD
   solvers. Some proposed dependencies are absent from this checkout.
7. **Gate each inferential claim on simulation.** Numerical agreement with
   another package is necessary evidence, but does not establish valid null
   inference, especially for later modes and regularized estimators.

These are proposed design decisions. Milestone M0 freezes the exact contracts
and records any changes before the corresponding implementation begins.

## 2. What exists in this checkout

This section records the pre-implementation audit. Section 10 records the
subsequent M0/M1 decisions, changes, and validation.

The supplied draft names `MakeItSo` as its base; the inspected checkout is
`petepls`. Confirm branch ancestry when preparing implementation PRs rather
than assuming that the draft's branch description still applies.

| Need | Verified starting point | Required work or limit |
|---|---|---|
| Tables and identities | `thd_datatable.{c,h}`, `thd_sampleset.{c,h}` | Define and validate the supported PLS table layouts |
| Image/ROI/searchlight extraction | `thd_patterns.{c,h}` | Reuse adapters; validate each domain separately |
| Grouped/nested/time-series CV | `thd_crossval.{c,h}` | Specify the independent unit and scoring per method |
| Permutations/bootstrap/temporal nulls | `thd_permute.{c,h}` | Map sampled subject units back to all their rows; validate the selected null |
| Inference/memory helpers | `thd_mapinfer.{c,h}` | Establish the tested family before applying FDR or max statistics |
| PLS regression | `THD_REG_PLS`, `THD_regression_fit` in `thd_regression` | NIPALS already exists; component-level state needs a public export contract |
| Thin SVD | `THD_numeric_svd_prepare` in `thd_regression.c`, declared in `thd_regression_internal.h` | Existing double-precision EISPACK wrapper; currently internal, factors unsorted |
| Symmetric eigen/PCA | Private `mvpa_symmetric_eigen`; public `THD_pca_*` in `thd_mvpa` | Audit rank, layout, mutation, and feature-space back-projection |
| SRM alignment | Private `srm_eigsym`/polar helpers; public `SRM_procrustes_rotation` | Extract only the generic operation needed, preserving SRM behavior |
| Rank-safe nuisance projection | No `thd_picard.{c,h}` or `THD_linproj_*` found | Locate another suitable helper or implement a tested shared projector |
| Numerical audits | `src/pmolfese/tests/rsa_audit/`, `test_regression.c`, `test_srm.c`, `test_mvpa_regression.py` | Reuse harness conventions and regression coverage |

The SVD wrapper already avoids a large feature-by-feature factor for wide
matrices. Promote or wrap this implementation rather than adding an unrelated
SVD. Its ordering and rank conventions must remain compatible for old callers.

Several modules in this table are compiled directly into executable targets in
`src/CMakeLists_binaries.txt`; the `thd_` prefix does not imply they already
belong to `AFNI::mri`. Decide ownership from current link dependencies. Do not
copy the draft's speculative object list: it omits some potential dependencies
and includes RSA modules that basic PLSC does not need.

The working tree contains pre-existing untracked builds, binaries, and planning
files. Preserve them; use separate scratch/build locations and focused targets.

## 3. First-release scope and scientific contracts

### 3.1 Supported designs

Require explicit `-method` and `-mode` initially; avoid silently selecting a
scientific analysis because a `Condition` column happens to exist.

First release:

- `-method pls -mode behavior`: independent subjects with one observation each;
  subsequently complete repeated-condition layouts, with groups if supported
  by the calibrated design builder.
- `-method pls -mode task`: complete repeated-condition layouts, initially
  within-group condition effects. Add combined group/condition centering only
  with its own explicit hypothesis and validated permutation scheme.
- Prespecified non-rotated task contrasts after the basic task implementation.
- Whole-mask volumes; one selected sub-brick per table row. ROI, surface,
  searchlight, nuisance-adjusted inference, and time series have later gates.

Accept `-dataTable @FILE`, `-dataTableFile FILE`, and inline tables using the
existing parser. Preserve original row order in reports; build an explicit
internal row-to-subject/group/condition map. Require unique observation keys,
consistent subject group membership, matching grids/affines, and a nonempty
mask. Reject ambiguous multi-brick rows, missing required cells, duplicate
cells, missing/nonfinite behavior, and nonfinite in-mask values remaining after
standard AFNI loading in the MVP.
Do not silently impute, average duplicates, resample grids, or drop subjects.

### 3.2 Behavioral PLSC

Let `X_c` be the `n_c x p` brain matrix and `Y_c` the `n_c x q` behavioral
matrix in cell `c` (group by condition). For the proposed correlation default,
standardize each feature across subjects within its cell and form

```text
R_c = Z(Y_c)' Z(X_c) / (n_c - 1)        [q x p]
R   = vertical_stack(R_1, ..., R_C)      [C*q x p]
R   = U diag(s) V'
```

An explicit covariance option uses centered, unscaled columns with the same
denominator. Require at least two observations per cell and reject constant
behavioral columns; identify constant brain features and record their handling.
For a simple first policy, exclude features constant in any required cell and
write a feature-validity mask. Keep structural exclusions fixed across resamples;
handle resample-induced degeneracy explicitly rather than changing map dimensions.

The proposed stacked design gives cells equal matrix weight. Unequal group
sizes therefore require an explicit, documented weighting decision. Do not
substitute pooled row-level covariance and label it the same analysis.
This distinction and the correlation default match the design questions exposed
by the [pyls behavioral API](https://pyls.readthedocs.io/en/latest/generated/pyls.behavioral_pls.html).

Brain scores use the cell's transformed `X_c V`; behavioral scores use the
corresponding `q` rows of `U`. Save the transformations needed for projection.
Report saliences separately from structure correlations between original
variables and fitted scores. Define which coordinates a map represents.

### 3.3 Task PLSC and fixed contrasts

Construct `M`, a `C x p` matrix of group-by-condition brain means. For the
initial within-group condition analysis, subtract each group's equally
weighted mean across its conditions, then SVD the resulting matrix. Record
cell order and centering explicitly. Additional grand-mean or interaction
centering options need their own formulas and examples. Mean-centered task PLS
operates on cell means rather than the behavioral cross-block matrix described
above; see the [pyls task API](https://pyls.readthedocs.io/en/latest/generated/pyls.meancentered_pls.html).

Task `U` indexes cells, not behavioral variables. Subject scores and cell-level
design saliences need separate labels. Do not manufacture a row-level `YU`
score unless an explicit design coding defines it.

Fixed contrasts are prespecified vectors over named cells, normalized under a
documented convention. Validate their rank, zero-sum requirements, group scope,
and dependence. Compute their projected brain patterns without an SVD rotation
that changes the requested contrasts. Correct over the requested contrast family.

### 3.4 Numerical and reporting conventions

- Accumulate cross-products, fit decompositions, and accumulate bootstrap
  moments in double precision. AFNI input/output may remain float.
- Define relative rank thresholds, effective rank, singular-value ordering,
  convergence failures, ownership, and workspace size limits in public headers.
- Use a deterministic sign convention for isolated modes; apply signs to both
  sides and scores consistently. Repeated or nearly repeated singular values
  identify a subspace more reliably than an individual LV.
- Report `s_j^2 / sum(s^2)` as the fraction of squared cross-block matrix norm
  for behavioral PLSC; explain the corresponding centered-mean quantity for
  task PLS. It is not variance explained in X or predictive R-squared.
- A zero matrix has no informative LV. Return a clear status, valid diagnostic
  output, and undefined fractions where appropriate; never divide by zero.
- Save numbers of independent subjects, rows, cells, active features, and
  effective ranks. Do not claim a universal safe sample-to-feature ratio.

## 4. Inference, stability, and held-out evaluation

### 4.1 Permutation contracts

For every supported analysis, print and save the null hypothesis, exchangeable
unit, restrictions, statistic, and multiplicity family before running it.

| Analysis | Initial resampling contract |
|---|---|
| Independent-subject behavioral association | Permute Y subject identities relative to X, within justified strata |
| Repeated-condition behavioral association | Move a subject's complete Y condition profile together within group; preserve condition pairing inside that profile |
| Within-subject task condition effect | Relabel exchangeable conditions within subject; preserve group membership |
| Between-group effect | Separate later scheme; group labels can move only when exchangeability under that null is justified |
| Bootstrap | Sample independent subjects with replacement within group, copying every repeated observation together |

Families, sites, runs, and longitudinal dependence may require more than these
initial schemes. Reject unsupported combinations with a useful diagnostic.
Repeated observations are not additional independent subjects.

Start with an omnibus PLSC statistic `sum(s^2)` and an unrotated leading
singular-value statistic. Confirmed for M4: the omnibus test is the primary
confirmatory endpoint; the leading-LV test is secondary/exploratory, not a
second route to a confirmatory discovery. Later ordered-LV statistics may be reported as
complete-null diagnostics with explicit labels; do not describe them as tests
of additional modes after earlier true modes without a validated procedure.
Predeclare correction across confirmatory endpoints. A global LV test does
not provide voxelwise significance for its salience map.

Do not rotate permutation singular vectors toward the observed fit by default.
Research has found that this can distort null distributions; historical-tool
agreement should be assessed under matched settings, with differences explained.
See [Evaluating permutation-based inference for PLS](https://pmc.ncbi.nlm.nih.gov/articles/PMC12319778/).

Use inclusive comparisons for ties. For B random null draws plus the observed
arrangement, use `(1 + exceedances)/(B + 1)`; enumerate a finite permutation
group with its exact denominator when feasible. The existing permutation set
can contain identity in slot zero: audit counting to avoid adding it twice.
Record draws, distinct arrangements when known, seed, and Monte Carlo uncertainty.

Export/import explicit permutation and bootstrap indices with subject IDs, row
mapping, and explicit design identities. Validate imported indices and strata.
The user rejected input-file checksums; compare design identities directly,
without SHA or other hashes. Derive random streams from resample IDs, not worker scheduling, and report failed fits.

### 4.2 Bootstrap and split-half

Define bootstrap ratios as a named reference salience divided by the sample
standard deviation of aligned bootstrap saliences. Specify whether saliences
are unit vectors or singular-value-scaled patterns; do not mix the conventions.

For separated modes, start with mode matching and joint sign alignment.
Evaluate Procrustes alignment as a reference-compatibility option, explicitly
documenting the transformed quantity. With near-degenerate modes, report
subspace stability and flag individual-mode uncertainty rather than treating
arbitrary rotated vectors as uniquely identified effects. Never reuse bootstrap
alignment as an implicit permutation procedure.

Use streaming double-precision moments for brain maps and retain small Y-side
samples for percentile intervals. Zero bootstrap standard error yields an
undefined BSR with a validity indicator, not infinity. Count degeneracies and
failures; do not silently discard them or repeatedly redraw until a fit passes.
Set a documented failure policy and test its effect before release.

Split subjects into disjoint halves, preserving all repeated observations and
stratifying where feasible. Match independently fitted solutions and report
brain-side, Y/design-side, and subspace reproducibility. Call this stability,
not held-out predictive accuracy.

### 4.3 Projection, covariates, and model selection

Store training means, scales, feature selection, nuisance coefficients, PCA,
and fitted weights in a model object. Apply that object to held-out rows.
All data-dependent transformations and hyperparameter choices belong inside
the relevant training fold. Keep a subject's rows together for subject-level
generalization; a run split within a subject answers a different question.

Use within-fold behavioral score correlations or prespecified task contrast
effects as appropriate. Save fold-specific results, sample counts, undefined
scores, and an explicit aggregation rule. Avoid pooling scores from differently
oriented/scaled folds without a justified mapping. Never align using test Y.

Nuisance-adjusted permutation is a separate statistical design problem:
refitting residualization inside each shuffle is not by itself a proof of
exchangeability. Keep it disabled in the MVP until the chosen method is
validated. Selection-aware null tests must repeat tuning and preprocessing
where they depend on permuted outcomes. CV folds and exchangeability blocks
have different purposes and must be represented separately.

## 5. Method extensions

### PLS regression (`plsr`)

Call `THD_regression` with `THD_REG_PLS`; preserve its centered, response-unscaled
NIPALS regression contract. Add read-only exports of component weights, loadings,
scores, rotations, and explained response sums of squares as needed, with
documented lifetimes and coordinate systems. Calculate VIP from a specified
PLS1/PLS2 formula and state how multiple responses are weighted.

Compare both front ends on identical supplied matrices, preprocessing, component
counts, and stopping tolerances. Require identical shared-estimator results in
the same build; allow justified serialization precision differences in CLI files.
Do not require bitwise identity across compilers or distinct SVD conventions.
PLSR components are not PLSC singular vectors and need method-specific output.
For external checks, configure scaling explicitly: sklearn defaults differ from
AFNI's response-unscaled contract, and its PLS classes implement different
deflation schemes ([cross-decomposition guide](https://scikit-learn.org/stable/modules/cross_decomposition.html)).

3dMVPA remains the predictive workflow. If 3dPLS offers a CV-score permutation
test, reuse common evaluation infrastructure; avoid a second tuning pipeline.

### CCA extensions — moved

Classical, ridge and sparse CCA contracts are maintained in
[3dCCA_PLAN.md](3dCCA_PLAN.md). They are not additional `3dPLS -method` choices.

## 6. Outputs and architecture

Proposed files (freeze exact names and headers at M0):

| Output | Contents and interpretation |
|---|---|
| `PREFIX.salience` AFNI dataset | Per-LV brain saliences in documented coordinates; no statistic code |
| `PREFIX.bsr` AFNI dataset | Bootstrap ratios plus validity information; no automatic z code |
| `PREFIX.loading` AFNI dataset, when defined | Structure correlations, distinct from weights |
| `PREFIX.lv.1D` | LV index, singular value, squared-norm fraction, inference fields with named null/family, stability |
| `PREFIX.ysal.1D` | Observed unit-U saliences indexed by cell/Y/LV |
| `PREFIX.boot_y.1D` | Pointwise nominal 95% percentile intervals for aligned unit U, validity, counts and flags (M5d) |
| `PREFIX.scores.1D` and row manifest | Scores linked to original row, subject, group, condition, and fold |
| `PREFIX.cv.1D`, when requested | Fold metrics, candidate settings, ranks, selected settings, failures |
| `PREFIX.json` | Schema version, command/options, code version, input/design identities, transformations, seed/RNG, ranks, nulls, alignment, thread settings |
| Optional resample-index files | Reproducible null/bootstrap assignments and explicit design identities |

Use AFNI dataset APIs to preserve geometry, masks, labels, history, data type,
and scaling. Reserve inferential metadata for quantities with a justified
distribution. A displayed BSR threshold must not imply FDR or voxelwise control.
Document missing/undefined values and avoid misleading zero-filled valid maps.

Suggested responsibility boundaries:

- `3dPLS.c`: options, table/domain adapters, validation, AFNI output and help.
- `thd_pls.{c,h}`: dataset-independent design builders, fit/model/project APIs,
  diagnostics, and method-specific inference orchestration.
- `thd_linalg.{c,h}`: minimal generic decompositions/projectors actually needed,
  built from audited existing implementations.
- Existing resampling, CV, regression, and pattern modules retain their shared
  responsibilities. Extract additional helpers only for substantive reuse.

Allocate immutable design/model state separately from per-worker scratch.
Check dimension products before allocation. Plan memory for X, R, factors,
bootstrap moments, and workers; never retain `nboot * p * nLV` brain maps by
default. Cache X for reuse and accumulate R without allocating `p * p`.
Thread count should follow a memory budget as well as available CPU cores.

## 7. Step-by-step milestones

Each milestone produces a reviewable change and an audit result. A milestone
is complete only when its exit criteria pass; dates follow measured progress.

### M0 — Freeze the MVP and independent reference calculations

1. Confirm branch/base and inventory actual dependencies and their licenses.
2. Specify supported table layouts, cell weighting/centering, normalization,
   rank/sign conventions, output schemas, and unsupported combinations.
3. Write tiny independent Python/NumPy reference calculations for one-group
   behavioral PLS, repeated-condition behavioral PLS, centered task means,
   and fixed contrasts. Pin reference package versions and settings.
4. Create hand-checkable planted-effect, null, zero-variance, repeated-subject,
   unbalanced-group, and near-degenerate fixtures plus explicit index sets.
5. Define null hypotheses and predeclare numerical and calibration criteria.

**Deliverables:** design contract, fixture manifest, proposed `pls_audit/`
oracle/harness, and expected matrices/scores from tiny examples.
**Exit:** every advertised MVP design has an unambiguous matrix and resampling
unit; unsupported designs have defined errors. No algorithmic choices are
hidden in placeholder CLI flags.

### M1 — Establish the minimal shared numerical API

1. Audit callers of `THD_numeric_svd_prepare`, SRM eigen/polar helpers, and MVPA
   eigen/PCA code. Record baseline numerical results before changing callers.
2. Promote/wrap thin SVD and add only the alignment/rank primitives needed for
   PLSC. Preserve old internal ordering through compatibility wrappers.
3. Test tall/wide/zero/rank-deficient matrices, clustered singular values,
   large/small scales, invalid sizes, allocation failure paths, and nonfinite
   inputs. Check reconstruction, orthogonality, and retained subspaces.
4. Wire affected dependencies in both build systems. Migrate one old caller at
   a time only where useful; broad SRM/MVPA migration can follow the MVP.

**Deliverables:** shared numerical API, C unit tests, baseline comparison.
**Exit:** new numerical tests and affected existing regression tests pass;
unrelated estimator behavior is preserved. No new linear-algebra dependency
without an explicit need and compatible Make/CMake integration.

### M2 — Deliver deterministic behavioral PLS end to end

1. Implement a dataset-independent fit/project model and independent-subject
   behavioral matrix builder; add repeated-cell layouts after this passes.
2. Add `3dPLS` parsing, table validation, masked volume extraction, and errors.
3. Write saliences, scores, labels, transformations, and provenance without
   inference. Add the executable to Make, CMake, and packaging component lists.
4. Compare synthetic CLI outputs with the oracle and pyls under identical
   correlation/covariance and weighting conventions.

**Deliverables:** usable deterministic behavioral PLS executable and help.
**Exit:** matrix reconstruction, score projection, sign/subspace comparisons,
row identity, voxel mapping, scaling, geometry, and failure cases pass in both
builds. Verify the tested executable path explicitly.

### M3 — Add task PLS and fixed contrasts

1. Implement complete-cell validation and within-group centered means.
2. Add named contrast parsing, normalization, and fixed-contrast projections.
3. Produce correctly labeled task scores and cell saliences.
4. Check balanced and unequal-group-size examples against explicit formulas
   and matched pyls/Rotman reference runs where available.

**Deliverables:** task/contrast CLI support and examples.
**Exit:** the task matrix is reproduced exactly by the oracle; contrast sign,
order, scaling, and missing-cell failures behave as specified. Any unsupported
group/interaction centering remains unavailable rather than silently approximated.

### M4 — Calibrate PLSC permutation inference

Scope confirmed: global behavioral and task inference, with omnibus primary
and leading LV secondary/exploratory. Fixed-contrast significance testing is a
separate follow-up; existing descriptive contrast outputs remain available.
Section 14 gives the implementation sequence and validation gates.

1. Implement the supported subject/condition schemes and explicit index I/O.
2. Add omnibus and leading-LV null statistics, ties, identity accounting,
   finite-group enumeration, multiplicity labels, and Monte Carlo diagnostics.
3. Test complete-null simulations, effects confined to earlier modes,
   repeated subjects, unequal group sizes, and relevant variance differences.
4. Compare explicit-index runs with the oracle; investigate reference-tool
   differences caused by rotation instead of treating agreement as authority.

**Deliverables:** calibrated inference report and permutation outputs.
**Exit:** exact tiny-group p-values match enumeration, null error rates satisfy
predeclared uncertainty bounds, and no later-mode claim exceeds its validation.

### M5 — Add bootstrap, reproducibility, and held-out projection

1. Implement subject-cluster bootstrap and streaming BSR moments.
2. Add matching/sign alignment; evaluate optional Procrustes and degenerate
   subspace reporting against reference fixtures.
3. Add Y/cell intervals, split-half analysis, and grouped train/test projection.
4. Verify no subject leakage, no test-derived scaling/orientation, deterministic
   resample assignment across thread counts, and explicit degeneracy handling.

**Deliverables:** uncertainty/stability outputs and held-out summaries.
**Exit:** explicit-index results match the oracle, planted effects recover,
near-degenerate modes are flagged, BSRs carry no unjustified statistic metadata,
and fold perturbation tests demonstrate that test data cannot change a fit.

### M6 — Release the PLSC MVP

1. Run the full focused audit on Linux and macOS, Make and separate CMake
   builds where supported; record unavailable configurations explicitly.
2. Add durable small synthetic tests under `tests/scripts/test_3dPLS.py` using
   existing helpers; keep extended audits under `src/pmolfese/tests/pls_audit/`.
3. Complete help, examples, interpretation notes, output schema, and benchmark
   report. Add history documentation using the maintainer's convention.
4. Run one accessible public-data comparison with a pinned preprocessing
   recipe and recorded dataset release. Do not add input-file checksum checks
   or depend on restricted HCP data for basic tests.
5. Review allocation/error paths, OpenMP scratch ownership, metadata, and diff.

**Deliverables:** first release containing M2–M5 capabilities.
**Exit:** documented claims match tested functionality; tests, installation
registration, scientific calibration, and numerical validation are recorded.

### GC — Formal group comparisons (planned extension; not an M6 prerequisite)

Section 32 defines the shared PLS learner, discovery/evaluation separation,
conditional score-correlation target, candidate null method and validation.
Complete GC0's contract and GC1's independent research before enabling production
inference. GC2 starts with one LV/condition and two groups; GC3 adds repeated
conditions and multiple group contrasts under separate gates. Group comparisons
are the next extension priority, followed by time-series/trial work and spatial
analyses. This planning work does not renumber M7–M12 or expand/complete M6.

### M7 — Add the shared PLS-regression front end

1. Expose component state in `thd_regression` without changing existing fits.
2. Implement PLSR outputs, VIP, and method-appropriate uncertainty summaries.
3. Reuse grouped/nested evaluation for component selection and any CV null.
4. Add direct 3dMVPA/3dPLS coefficient, intercept, and prediction equivalence
   tests plus correctly configured external PLS1/PLS2 comparisons.

**Exit:** same-estimator equivalence holds; no duplicated NIPALS or tuning
implementation; both help texts explain their complementary purposes.

**Completed scope (Section 33):** whole-mask PLS1/PLS2, component/VIP exports,
subject-grouped nested component selection, and descriptive fixed-K coefficient/
intercept bootstrap SEs. No PLSR CI, BSR, permutation/CV-null inference or
component uncertainty is enabled. These require separately validated contracts.

### M8/M9 — moved to the separate CCA plan

See [3dCCA_PLAN.md](3dCCA_PLAN.md) for implemented classical fitting/inference,
remaining restricted/nuisance/evaluation work, and future regularized methods.
Neither milestone blocks the PLSC M6 release.

### M10 — Extend spatial domains

1. Add ROI mean-pattern and per-ROI multivariate analyses as explicitly
   different operations; record the resulting feature/sample definitions.
2. Add surface input/output, node identity, sparse-node handling, and SUMA
   build dependencies. Verify volume/surface equivalents on tiny data.
3. Add volume and surface searchlights with a defined scalar output per center.
   Do not imply local LV directions are directly comparable across centers.
4. Share null assignments across centers for spatial max-statistic inference;
   specify correction across centers, components, contrasts, and methods.
5. Benchmark memory and time before optimizing Gram eigendecomposition or
   introducing additional parallelism.

**Exit:** domain mapping, spatial multiplicity, metadata, and whole-mask
equivalence are tested; searchlight memory fits the declared budget.

### M11 — Add seed, multiblock, and continuous time-series designs

1. Specify seed extraction, independence/circularity concerns, and whether
   rows represent subjects, conditions, runs, or time points.
2. Specify block weighting for multiblock PLS so block size does not silently
   determine influence; validate each block's contribution.
3. Choose one explicit multi-subject time-series estimand first: subject-wise
   fits with group summaries or a justified pooled within-subject model.
   Treat SRM preprocessing as its own training-dependent transformation.
4. Define lag units/sign, run boundaries, censor alignment, and edge trimming.
   Split before constructing lagged features and purge overlap across folds.
5. Add run-aware blocked CV, temporal gaps, and selected temporal nulls only
   under documented stationarity/regular-sampling assumptions. Handle shared
   stimuli and subject dependence explicitly; reuse temporal null machinery
   without assuming its 3dInSync interpretation transfers unchanged.

**Exit:** planted lag recovery, boundary/censor tests, autocorrelated-null
calibration, and subject/run leakage tests pass. Time points are not reported
as the independent subject count.

### M12 — Separate design work for trials, QC, and interoperability

Specify trial manifests, nested subject/run structure, heteroscedastic beta
uncertainty, and optional noise normalization before enabling trial modes.
Define the unit and interpretation of QC associations independently.
Evaluate model-RDM embeddings only with an explicit distance-to-kernel rule,
handling of negative eigenvalues, and scaling convention; an arbitrary RDM is
not automatically a valid Y feature matrix. Defer sliding windows, multiset
CCA, and automatic 3dInSync export bridges until their estimands are specified.

**Exit:** separate reviewed design/test plans; these are not MVP promises.

## 8. Validation and release discipline

### Numerical accuracy

Use an independent oracle plus pinned external references. For well-conditioned
fixtures, start with `atol=rtol=1e-10` for double numerical kernels and roughly
`1e-6` relative/scale-aware absolute error for float dataset round trips.
Measure conditioning and float quantization before adopting final tolerances;
near-zero values need absolute bounds. Compare reconstruction, scores, and
subspaces when signs or tied singular vectors are non-unique. A high map
correlation alone does not demonstrate agreement in BSR magnitude or coefficients.

External references by purpose:

- PLSC: independent formulas, pinned netneurolab pyls, and Rotman exports when
  available. Record centering, rotation, scaling, and resample conventions.
- PLSR: the shared AFNI estimator first, then sklearn PLSRegression configured
  to match. PLSSVD/PLSCanonical are not interchangeable substitutes.
- Classical CCA inference: PermCCA plus synthetic null calibration.
- rCCA/sCCA: select matching objectives in cca-zoo, pyrcca, or PMA; document
  differences rather than promising equivalence to every package in the draft.
- Stability/sample size: simulation-based sensitivity analysis; gemmr can be
  an optional research comparison, not a universal pass/fail sample-size rule.

Check reference licenses before copying code; prefer equations and independently
implemented oracles, with scientific citations and versioned reference outputs.

### Statistical calibration

Use exact enumeration on tiny fixtures and repeated simulations for larger
ones. Predeclare the simulation count, alpha, tested scenarios, and acceptable
binomial uncertainty bounds. For scale, 2,000 independent null datasets at alpha
0.05 have standard error about 0.0049 for the observed rejection fraction.
Use enough permutations to resolve the intended threshold; do not call a small
smoke test evidence of calibrated type-I error. Report interval coverage,
stability, power, failures, and null rejection rates separately.

### Build and test integration

Update applicable target/object/header dependencies in `src/Makefile.INCLUDE`,
`src/CMakeLists_binaries.txt`, and `src/CMakeLists.txt`; touch
`src/CMakeLists_mri.txt` only if library ownership actually changes. Add `3dPLS`
to `packaging/installation_components.txt`. Follow existing optional SUMA and
OpenMP patterns. Preserve local `src/Makefile` compiler/install settings.

After implementation, representative focused commands are:

```sh
make -C src 3dPLS
cmake --build build-pls --target 3dPLS --parallel 4
python3 src/pmolfese/tests/test_mvpa_regression.py /absolute/path/to/new/3dMVPA
# Proposed audit entry point, to be created during M0/M2:
PLS_BIN=/absolute/path/to/new/3dPLS python3 src/pmolfese/tests/pls_audit/run_all.py
git diff --check
```

Configure `build-pls` separately with appropriate toolchain/component options
before building; consult `cmake/README.macos-arm64.md` on Apple Silicon and
`tests/README.rst` for pytest setup. Verify binary and Python module locations.
Run regression/SRM/MVPA tests for any shared numerical changes. Do not run
`vastness` or cleanup targets without checking their destinations and effects.

For performance results, compare identical inputs, methods, resampling indices,
precision, compiler settings, and thread counts against an unchanged baseline.
Report wall time and peak memory, with numerical agreement checked first.

Every implementation PR must include actual validation and AI-assistance
disclosure under `AGENTS.md`; name the tool/model only as known and describe
its scope. Preserve existing scientific/authorship attribution. Do not add
optional AI credits to source comments without the contributor's permission.

## 9. Immediate next work package

M4d's frozen calibration family is complete; Section 17 records the results
and limits. M5 numerical bootstrap refits, alignment and streaming BSRs are
implemented, with CLI/index replay, BSR outputs and Y/cell percentile intervals
(Sections 18–23), plus subject-separated evaluation/stability. Sections 25–27
record the interval failures and diagnosis. Section 28's nested calibration
passed the unchanged frozen confirmation gate, and Section 29 records its
production implementation and independent parity validation. That scoped M5
prerequisite is complete. M6 release checking remains open
(Sections 30–31): focused macOS checks, the synthetic benchmark and main-suite
integration are complete. Linux validation, final release documentation/review
and a pinned public-data comparison remain open.
Broader calibration scenarios remain extensions rather than evidence supplied
by the current report. The subsequent user request to proceed with M7 overrides
the earlier M6-before-M7 implementation order. Section 33 records M7 completion
for its stated scope, without treating the outstanding M6 release gates as
passed. The user then authorized M8 and subsequently the extraction of CCA into
`3dCCA`. Its current milestones and preserved validation records are now in
[3dCCA_PLAN.md](3dCCA_PLAN.md). Earlier dated entries retain their historical status.
M0 through M4c implementation is present; historical records below describe
what was available at each stage, rather than the current feature ceiling.

Planning validation performed: inspected relevant headers, implementations,
build rules, local test conventions, and primary statistical references.
No numerical validation, build-parity claim, or runtime benchmark is made by
the original planning review; subsequent validation is recorded below.

## 10. M0/M1 implementation record

### Decisions accepted with the contributor

- Behavioral PLS defaults to within-cell correlations; covariance remains an
  explicit option. No change to the PLS-regression scaling contract.
- Each group-by-condition cell contributes equally, including unequal group
  sample sizes. The cell block is divided by `n_cell - 1` without an additional
  sample-size multiplier.
- Behavioral brain features constant in any required cell are excluded, with
  a validity mask and retained-to-original feature mapping. Constant Y columns
  are errors. These exclusions are learned within training data when CV is
  introduced. Task means do not use the behavioral variance exclusion: a
  feature constant within each condition can still carry a condition effect.
- Missing/nonfinite behavioral values, incomplete repeated-condition tables,
  duplicate cells, and inconsistent subject group memberships stop the MVP
  with diagnostics; no automatic subject removal or imputation.
- M1 begins with thin SVD extraction and compatibility wrappers. SRM/MVPA
  private eigen/polar helpers remain unchanged. Additional alignment/projector
  APIs are deferred until a caller requires them.

### Frozen deterministic reference contract, version 1

The executable implementation will follow these conventions unless an explicit
contract revision and fixture update supersede them:

1. X is observations by brain features; Y is observations by selected numeric
   behaviors. `Subj` identifies independent subjects across the whole table;
   all of a subject's rows belong to one group. Omitted group/condition columns
   represent a single group/condition for independent-subject behavior mode.
2. Cell order is first-seen group followed by first-seen condition, with the
   same condition set in every group. Every subject has exactly one row per
   condition. At least two independent subjects are required per group. Task
   mode requires at least two conditions. A separate subject/row manifest
   preserves original table order even when extraction reorders cells.
3. Behavioral standard deviations use `ddof=1`; constant means exactly zero
   variation in the supplied data. No undocumented near-constant threshold.
   Features excluded in any required cell are excluded from every block.
   Reject an empty retained feature set. Nonfinite inputs are rejected before
   matrix construction with row/column diagnostics.
4. Task cell means are unscaled and centered across equally weighted conditions
   within each group. Subject brain scores subtract the fitted group grand
   condition mean before projection. There is no row-level task Y score.
5. Fixed contrasts use named cell rows and unit L2 columns; each column sums
   to zero within group (normalized absolute tolerance `1e-12`). Columns must
   be independent under the rank rule below. Preserve overlapping contrasts;
   do not orthogonalize them. The signed brain pattern is `R' C`, and its norm
   is reported separately. Other task hypotheses remain unsupported.
6. The default relative rank tolerance is `1e-10`; retain `s > tol * s_max`.
   Return all thin factors for diagnostics, but do not interpret discarded
   modes. Singular values descend; paired U/V signs make the first
   largest-magnitude V entry positive. Ties do not imply uniquely identifiable
   individual LVs. A zero cross-block matrix has rank zero and undefined norm
   fractions, rather than artificial informative components.
7. Explicit subject permutations map destination subject to source subject
   within group and preserve conditions. Bootstrap mappings may repeat sources;
   destinations identify draw slots. Indices returned by the reference helper
   are zero-based original-row indices. Resampling-induced degeneracy remains
   an explicit failure/status for later inference; it is not silently redrawn.
8. Initial CLI spellings for M2: explicit `-method pls`, explicit `-mode
   behavior|task`, `-behav COL,...`, `-normalization correlation|covariance`
   (behavior only), and `-rank_tol VALUE`, plus the planned table/mask/prefix
   options. Unknown/unsupported method-option combinations must fail. These
   spellings are a contract for implementation, not currently working commands.

Initial output schema version 1: numeric `.1D` files have comment headers and
one-based `row`, `cell`, and `lv` indices. `PREFIX.rows.tsv` maps row index to
original subject/group/condition/InputFile identifiers. JSON records cell
order, Y-column labels, feature mapping, transforms, and method definitions.
Behavioral `.scores.1D` has `row`, then `X_LV1...X_LVr`, then `Y_LV1...Y_LVr`;
task scores omit Y columns. `.ysal.1D` uses `cell y_column lv salience`, with
`y_column=0` for a task cell. `.lv.1D` initially uses
`lv singular_value squared_norm_fraction retained`. Inference fields/files
are added under a documented schema revision when implemented, never populated
with placeholder p-values. Salience sub-bricks are `LV1_salience`, etc., in
retained original voxel order, with no statistic code. A separate validity
dataset distinguishes excluded/out-of-mask voxels from genuine zero weights.
The dataset suffix follows the selected AFNI/NIfTI output format. Undefined
numeric values are `NaN` in numeric tables and `null` in strict JSON.

### Delivered code and reference fixtures

- `src/thd_linalg.{c,h}` provides dataset-independent thin SVD with canonical
  or native factor conventions. It reuses the existing EISPACK adapter and
  backend; no new third-party implementation or runtime dependency was added.
- `THD_numeric_svd_*` remain compatibility entry points in `thd_regression`.
  Fractional ridge is the only current numerical caller found in the audit.
  Native order/signs and the old all-zero factor behavior are preserved;
  canonical zero-matrix factors use orthonormal coordinate columns.
- New C tests cover rectangular/singular/zero/tied/scaled matrices, rank/sign
  contracts, input immutability, invalid inputs, singular-value overflow, and
  each of the seven adapter allocation failures. Regression tests now include
  analytic fractional-ridge endpoint, norm, penalty, and minimum-norm checks.
- `src/pmolfese/tests/pls_audit/` contains independent NumPy behavioral, task,
  fixed-contrast, and subject-index calculations; seven analytic test groups;
  43 C-versus-NumPy SVD fixtures; and a manifest with numerical tolerances,
  reproducible reference versions, and a prospective M4 calibration protocol.
  NumPy 2.5.4 is the pinned reference environment, not an AFNI runtime
  requirement. Reports record the actual Python, NumPy, module and binary paths.
- Both build systems include the new module wherever regression is linked.
  `thd_linalg_unit` is a developer target, not an installed program. CMake also
  registers the NumPy audit when that interpreter can import NumPy. No new
  installation component is appropriate until the 3dPLS executable exists.

The branch audit found that the local `MakeItSo` ref is not an ancestor of the
current `petepls` HEAD; no branch ancestry or merge-base was changed. Existing
third-party source/license notices were preserved. The Python oracle was
written from the stated matrix formulas, without copying reference-package code.

### Validation performed for this implementation

- Fresh standalone regression baseline before editing: passed.
- Native SVD before/after comparison using separately compiled libraries:
  bitwise identical U, s, V, rank, and cutoff on 30 fixtures, including wide,
  zero, rank-one, and extreme-scale cases in the same AppleClang build.
- Make: `thd_linalg_unit` and affected `3dMVPA` built using the existing local
  GCC 14 configuration. Numerical unit tests and the independent NumPy audit
  passed. Existing 3dMVPA regression integration/oracle tests passed.
- Separate CMake tree: numerical targets and `3dMVPA` built with Homebrew LLVM,
  C99, GUI/plugins enabled and SUMA disabled. C unit tests for linalg,
  regression, and MVPA passed. The independent NumPy audit and existing 3dMVPA
  regression integration/oracle tests passed against those binaries.
- AddressSanitizer and UndefinedBehaviorSanitizer: new numerical C tests passed.
- Reports and build scratch are under `/tmp/afni-pls-m01`; generated results
  are not source artifacts. Whitespace/diff checks are required before handoff.

The fresh CMake configuration reused existing local NIfTI/GIfTI source trees
after a network fetch failed. Enabling GUI/plugins satisfied the repository's
existing component/target checks; these configuration choices did not alter
shared build defaults. Linux, external pyls/Rotman comparisons, inferential
calibration, OpenMP concurrent SVD calls, performance benchmarks, and AFNI
dataset output are not validated by these milestones. SRM was not migrated.

Reproduce focused checks after configuring the local dependencies:

```sh
make -C src thd_linalg_unit 3dMVPA
python3 src/pmolfese/tests/pls_audit/run_all.py --svd-bin "$PWD/src/pmolfese/tests/bin/thd_linalg_unit"
python3 src/pmolfese/tests/test_mvpa_regression.py "$PWD/src/3dMVPA"
cmake --build /path/to/separate/build --target thd_linalg_unit thd_regression_unit thd_mvpa_unit 3dMVPA --parallel 4
ctest --test-dir /path/to/separate/build -R 'thd_(linalg|regression|mvpa):unit|3dPLS:design-and-svd-oracle' --output-on-failure
```

## 11. M2 implementation record (2026-11-30)

M2 delivers deterministic **behavioral PLSC** for masked volumes, including
complete repeated-condition designs. It does not yet deliver task PLS,
resampling inference, or a saved-model application command.

### Decisions confirmed during implementation

- Historical M2 decision (superseded by Section 26 on 2026-12-01):
  require exactly one of `-mask DSET` and `-automask`; do not silently use the
  whole grid. `-automask` follows `3dShuffle`: call `mri_automask_image()` on the
  mean absolute value across the selected, loaded input rows. Exclude voxels
  nonfinite in any loaded row or zero in every row, including after morphology.
  Save the resulting `.mask` for inspection. Effect-map automasking may have
  unsuitable intensity structure; an explicit group mask remains preferable.
- Write saliences and scores for retained LVs only. Keep all thin singular
  values and their retained flags in `.lv.1D`. A zero cross-block matrix is a
  successful rank-zero result: no salience dataset, row-ID-only score table,
  undefined norm fractions (`NaN` in 1D, `null` in JSON).
- Preserve M0's correlation default, covariance option, equal cell weights,
  constant-feature exclusions, complete-subject validation, and rank rule.

### Delivered implementation

1. `src/thd_pls.{c,h}` owns complete subject-condition design indices, fitted
   cell means/scales, retained-feature indices, the stacked cross-block matrix,
   SVD factors and squared-norm fractions. Inputs use the existing float
   adapters; fitting, accumulation and projection use double precision.
   `THD_pls_project()` applies stored transformations to new rows and never
   estimates means/scales from those rows. Models own their state independently
   of the original design and training buffers.
2. `src/3dPLS.c` uses `THD_datatable` and `THD_sampleset` for file/inline tables,
   named numeric columns and selected bricks. Dataset loading and float-brick
   extraction use the existing AFNI APIs directly from `3dPLS.c`.
   Subj/InputFile are required; Group/Condition default to `All`.
   Geometry checks include AFNI grids and the actual oblique affine with a
   `1e-4` absolute tolerance. No resampling occurs.
3. Outputs are `.mask`, `.valid`, retained-LV `.salience`, `.lv.1D`,
   `.ysal.1D`, `.scores.1D`, `.rows.tsv`, and schema-1 `.json`. JSON records
   fitted transforms, cell/Y labels, selected source datasets/bricks, retained
   voxel indices, options, versions and geometry. Maps have no statistic tags.
   Output stems support native AFNI, `.nii`, and `.nii.gz`; existing outputs
   are refused. All scientific validation precedes writing. An actual I/O
   failure during writing can leave partial outputs; writes are not atomic.
4. Make, CMake and `packaging/installation_components.txt` register `3dPLS`.
   CMake registers core and NumPy CLI tests; `thd_pls_unit` has a focused Make
   target. No shared scanner changes or scanner-specific tests remain.
5. Input loading follows existing AFNI conventions, including replacement of
   invalid stored values. There is no custom reader or environment override.
   `3ddata.h`, `thd_floatscan.c` and `thd_niftiread.c` remain unchanged.
   Numerical routines validate the matrices they receive; `.valid` describes
   PLS feature selection, not a mask of invalid values in the original file.
   JSON records `input_reader` and `invalid_input_policy`.

### Validation and reference conventions

- Make/GCC14 and separate CMake/Homebrew LLVM builds on macOS arm64 passed.
  Explicit executable paths were used: the repository's `src/3dPLS` and
  `/tmp/afni-pls-m01/cmake/targets_built/3dPLS`.
- Core C tests passed in both builds: analytic correlation/covariance,
  constant-feature exclusions, held-out projection using training transforms,
  model ownership, zero cross-covariance, incomplete/duplicate/inconsistent
  designs, nonfinite numerical inputs, and allocation-failure cleanup.
- Fifteen CLI audit groups passed for each build with the optional external
  comparison enabled. They cover independent subjects and interleaved repeated
  conditions with unequal groups, reconstruction, salience subspaces, scores,
  retained-rank output, cell transforms, row/voxel identities, AFNI and NIfTI
  output, labeled sub-bricks, integer scaling and signed slopes, gzip and
  big-endian/paired/float64 NIfTI, invalid/truncated input, selected mask bricks, empty masks,
  grid mismatch, overwrite rejection, exact zero and tied spectra, and
  automask agreement with a freshly built `3dAutomask` on the mean-absolute
  image. The automask fixture includes an unselected high-intensity
  brick to verify that only selected observations define the mask.
- The current six focused CTest tests cover PLS, thin SVD, regression,
  design/SVD oracle, behavioral CLI and task/contrast CLI. The CLI audit also runs with
  the CMake interpreter's NumPy 2.5.1; external pyls uses NumPy 2.2.6.
- AddressSanitizer and UndefinedBehaviorSanitizer passed on the new fit/project
  core and its tests (linked to the existing EISPACK backend).
- External reference: `netneurolab/pypyls`, commit
  `e0ff056fe59bbc8d0334d63bbba316708eede75c`, with NumPy 2.2.6, SciPy 1.18.0,
  scikit-learn 1.9.1; no permutations, bootstrap or CV. Matrices, singular
  values, and salience subspaces agree for all four matched design/normalization
  cases. Upstream pyls computes scores from raw X/Y. Our specified scores use
  fitted within-cell centering/scaling; raw upstream scores are therefore not
  interchangeable with `.scores.1D`. The audit verifies this convention
  explicitly. No claim of Rotman MATLAB equivalence is made.
- Reports/build logs are `/tmp/afni-pls-m2-*`; binaries and generated results
  are not source artifacts. Linux, large-data performance and statistical
  inference are untested.

Reproduce after configuring dependencies (run from repository root):

```sh
make -C src 3dPLS thd_pls_unit
src/pmolfese/tests/bin/thd_pls_unit
python3 src/pmolfese/tests/pls_audit/test_cli.py --bin "$PWD/src/3dPLS"

cmake --build BUILD_DIR --target 3dPLS thd_pls_unit
ctest --test-dir BUILD_DIR -R 'thd_pls:unit|3dPLS:' --output-on-failure
```

For the optional pyls audit, install `requirements-pyls.txt` in a separate
Python environment, check out the pinned commit above, and add
`--pyls-root CHECKOUT --report REPORT.json`
to `test_cli.py`. Upstream pyls currently uses `np.row_stack`, so this external
reference environment intentionally uses NumPy 2.2.6 instead of the separate
M0 oracle's NumPy 2.5.4 pin. These packages are test dependencies only.

Example first analysis:

```sh
src/3dPLS -method pls -mode behavior -behav Memory,RT \
  -dataTable @subjects.txt -mask group_mask.nii.gz -prefix behavior.nii.gz
```

`-mask group_mask.nii.gz` is now required (Section 26); add
`-normalization covariance` for the centered covariance estimand. Inspect
both saved masks before interpreting saliences. M3 is recorded below.

## 12. M3 implementation record (2026-11-30)

### Source boundary confirmed with the user

Edit only the user's existing modules and new 3dPLS files. Minimal Make/CMake,
packaging and test registration entries are an explicit exception. Git addition
history confirms Peter Molfese authored `thd_datatable`, `thd_sampleset`,
`thd_patterns`, `thd_regression`, and the related RSA/SRM/InSync/MVPA modules.
Examples: `58a0c87b0` (datatable/patterns), `9ba61caba` (sampleset/RSA/SRM/MVPA),
and `093268a5b` (regression). Existing M1 regression changes therefore remain.
There are **no changes** to `3ddata.h`, `thd_floatscan.c`, or `thd_niftiread.c`.
The separate `thd_pls_io` module has been removed. `3dPLS.c` calls the existing
AFNI dataset/float-brick APIs without changing their loading policy.

### Confirmed task and fixed-contrast behavior

- `-mode task` requires at least two conditions and a complete subject ×
  condition table. Every subject belongs to one group, with at least two
  subjects per group. Cell means receive equal weight, including when group
  sizes differ. Subtract each group's equally weighted condition mean and
  decompose the resulting matrix `R`. No alternative centering is exposed.
- Retain every finite in-mask feature, including zero within-cell variance,
  globally constant features, and group-only features whose centered means
  become zero. Task `.valid` therefore equals `.mask`. Task scores subtract
  the fitted group mean before multiplication by V. `.ysal.1D` indexes cells
  with `y_column=0`; `.scores.1D` contains X scores only. `-behav` and
  `-normalization` are errors in task mode.
- `-contrasts FILE` supplements the ordinary task SVD outputs. The first two
  columns are `Group Condition`; each remaining column is a named contrast.
  Rows may be in any order but must match every observed cell exactly once.
  Labels match exactly; duplicate column names (case-insensitive) fail.
- Normalize each finite double coefficient column to unit L2 norm. Require
  zero sum within every group (absolute tolerance `1e-12` after normalization)
  and coefficient-column independence using `-rank_tol`. Nonorthogonal
  contrasts are allowed; do not rotate, orthogonalize, or reorder them.
- Raw signed patterns are `B = R' C`. The full R is used even when the task
  SVD's rank cutoff discards LVs. Pattern signs follow the coefficients, not
  the SVD sign convention. The user explicitly chose subject contrast scores
  `(X - fitted group mean) B`, with **no division by the pattern norm**.
  Pattern norms are reported separately and are not inference statistics.
- A valid contrast can have zero response. Keep its zero map, norm and scores.
  A zero task matrix still succeeds with rank zero, no task salience dataset,
  row-ID-only task scores and undefined LV fractions. Requested contrast
  outputs remain present. Pattern values outside float map range cause an
  explicit failure before output writing.

### Files and output contracts

`thd_pls.{c,h}` now provides `THD_pls_task_fit()`, `THD_pls_contrast_fit()` and
`THD_pls_contrast_project()`. Task models own raw cell means, fitted group
centers, the centered mean matrix and all SVD state. Models and contrasts have
explicit ownership/failure contracts; projection learns nothing from new rows.
The behavioral and task fits share only the SVD/fraction reporting helper.

Developer test sources and generated Make test executables stay under
`src/pmolfese/tests`; binaries go in its ignored `bin/` directory. Make target
names remain `thd_linalg_unit` and `thd_pls_unit`. CMake puts these executables
in `BUILD_DIR/src/pmolfese/tests/bin`, preserving its separate build tree.
They are test tools, not AFNI runtime/install dependencies. The numerical
`thd_pls` module remains independent of AFNI dataset types; dataset API calls
stay in `3dPLS.c`.

The existing schema-1 files retain their behavioral layout. In task mode JSON
adds `task_centering`, per-cell `cell_mean` and `centered_mean`, and (when
requested) contrast names, normalized coefficients, norms and formulas.
Indices remain one-based in numeric tables and zero-based for voxel mappings.
Contrast index follows column order; map labels are `C1_pattern`, etc., with
exact names in JSON to avoid truncating or sanitizing the supplied labels.

Additional files with `-contrasts`:

| File | Contents |
| --- | --- |
| `PREFIX.contrast` | All requested raw signed pattern maps, no statistic codes |
| `PREFIX.contrasts.1D` | `contrast pattern_norm` |
| `PREFIX.contrast_scores.1D` | `row C1 C2 ...`, in original input-row order |
| `PREFIX.contrast_coefficients.1D` | `cell contrast coefficient`, normalized |

The standard `.salience`, `.lv.1D`, `.ysal.1D`, `.scores.1D`, `.mask`, `.valid`,
`.rows.tsv` and `.json` outputs remain. Native AFNI and NIfTI outputs use the
same selected format as M2. No file is overwritten and no inference is added.

### Example

Data table (`tasks.txt`):

```text
Subj Condition InputFile
s01 faces  stats.s01+tlrc[Faces#0_Coef]
s01 houses stats.s01+tlrc[Houses#0_Coef]
s02 faces  stats.s02+tlrc[Faces#0_Coef]
s02 houses stats.s02+tlrc[Houses#0_Coef]
```

Named contrast table (`contrasts.txt`):

```text
Group Condition faces_minus_houses
All   houses    -1
All   faces      1
```

Run from the repository root:

```sh
src/3dPLS -method pls -mode task -dataTable @tasks.txt \
  -mask group_mask.nii.gz -contrasts contrasts.txt -prefix task.nii.gz
```

Here the pattern is `(mean_faces - mean_houses)/sqrt(2)` because coefficient
columns have unit L2 norm. Omit `-contrasts` for the ordinary task SVD alone.
For multiple groups, list all Group × Condition cells and make each contrast
sum to zero separately within every group; zero coefficients for an entire
uninvolved group are allowed. A pure group-main-effect contrast is rejected.

### Validation

- Make/GCC14 and separate CMake/Homebrew LLVM builds on macOS arm64 passed,
  using explicitly resolved binaries rather than an installed AFNI on PATH.
- Task/contrast C tests cover analytic means and patterns, retained constants,
  raw held-out scores, task Y-score rejection, nonfinite/zero/dependent
  coefficients, group zero-sum requirements, extreme coefficient scaling,
  task rank truncation, zero-response patterns, ownership and allocation-failure
  cleanup. Existing behavioral tests remain passing.
- `test_task_cli.py` has nine audit groups with optional pyls comparison:
  balanced/unequal groups, interleaved rows, exact named cell alignment,
  means/centers/reconstruction, retained salience subspaces, task scores,
  overlapping contrasts, sign/order/positive-scale invariance, independence
  from LV truncation, missing/duplicate/unknown cells and column names,
  nonfinite/zero/dependent coefficients, invalid mode options, zero task and
  contrast responses, tied subspaces, native AFNI labels and single-condition
  rejection. References use explicit formulas and the independent M0 oracle.
- Behavioral `test_cli.py` now has fifteen audit groups with optional pyls.
  It checks the standard AFNI reader convention and the numerical, mapping,
  masking and failure contracts. The float32 slope/intercept fixture records
  an existing loader limitation described below.
- Six focused CTest tests cover PLS, linalg, regression, the design/SVD oracle,
  behavioral CLI and task/contrast CLI. CLI tolerances distinguish double
  tables (`1e-10`) from serialized float maps; behavioral matrix reconstruction
  propagates half-ULP float-map rounding through U*S, allowing for cancellation
  without weakening the double-factor checks. Tied LVs are compared through
  their subspaces. No test requires external datasets or a display.
- Pinned `pypyls` commit `e0ff056fe59bbc8d0334d63bbba316708eede75c`, with
  `meancentered_pls(mean_centering=0, n_perm=0, n_boot=0, n_split=0, seed=0)`,
  matches task matrices, spectra and retained subspaces for balanced/unequal
  groups. Fixed contrasts are checked against their direct formulas; no claim
  of a Rotman MATLAB or pyls nonrotated-contrast comparison is made.
- AddressSanitizer/UndefinedBehaviorSanitizer passed on the numerical unit
  tests and both CLI audits before the standard-reader simplification, with
  the application sources and table/sample adapters instrumented. Existing linked AFNI/EISPACK/NIfTI
  libraries were not instrumented. Audit logs and reports are under
  `/tmp/afni-pls-m3`; no generated result is a source artifact.

Reproduce the task audit after the focused build:

```sh
python3 src/pmolfese/tests/pls_audit/test_task_cli.py --bin "$PWD/src/3dPLS"
ctest --test-dir BUILD_DIR -R 'thd_pls:unit|3dPLS:' --output-on-failure
```

The optional `--pyls-root CHECKOUT --report REPORT.json` uses the same pinned
checkout and separate `requirements-pyls.txt` environment as M2. Linux,
large-data/compressed-input performance and inferential calibration remain
untested. M4 (permutation inference/calibration) is the next milestone.


## 13. Standard input loading and reusable mask follow-up (2026-11-30)

At the user's request, remove `thd_pls_io.{c,h}` and its Make/CMake entries.
`3dPLS.c` uses `DSET_load()` and `THD_extract_float_brick()` with a load-success
check. The PLS numerical module remains independent of dataset I/O. There are
no AFNI core edits or changes to the standard invalid-value policy.

### Separate follow-up: `3dFiniteMask` (name and scope confirmed)

Implement a reusable numerical-finiteness mask program for AFNI/NIfTI volumes,
independent of 3dPLS. This is separate follow-up work, not a prerequisite for M4.

- Inspect original stored values before invalid-value replacement; detect NaN,
  positive infinity and negative infinity without changing AFNI's loading policy.
- Default output is a binary keep-mask: **1 where every selected observation is
  finite; 0 where any selected observation is nonfinite**. Legitimate zeros and
  negative values remain valid. Finiteness does not imply useful brain signal.
- Support selected sub-bricks and multiple inputs on a common grid. Preserve
  grid/affine geometry and reject mismatches rather than resampling.
- Apply no intensity thresholds or morphology. The output can be intersected
  with a brain mask or automask and used by programs accepting ordinary masks.
- Report NaN and infinity counts; offer an inverse mask for inspecting excluded
  locations. Do not modify the source datasets.
- Specify supported scalar datatypes, compression, byte order and the treatment
  of scaling/conversion overflow during its own design review. Stored-value
  finiteness must remain distinguishable from problems introduced by conversion.
- Keep implementation in new/user-authored files, with the existing exception
  for Make/CMake, packaging and test registration. No AFNI core edits are planned.

`float_scan` is existing precedent for detection/reporting, but does not provide
dataset-aware mask output. `3dAutomask` remains responsible for intensity-based
brain coverage; `3dcalc` can combine masks after their creation. Neither can
recover original invalid locations once loading has replaced those values.

Status: named and scoped; not implemented. CLI spellings beyond the program
name remain to be designed when this follow-up begins.

### Standard-reader validation

The standard-reader audit exposed an existing scaling limitation: for float32
NIfTI with both a non-unit nonzero slope and a nonzero intercept, the current
AFNI reader scales the buffer but retains the slope as a brick factor. The
standard float extractor therefore applies the slope again. The fixture now
explicitly tests that existing convention; it is not evidence of correct NIfTI
scaling for this case. Integer slope/intercept, signed slope-only, and converted
float64 fixtures retain their direct numerical-reference checks. No core fix
or PLS-specific scaling workaround is included in this change.

Both Make/GCC14 and separate CMake/Homebrew LLVM builds passed. All six
focused CTest tests passed, as did the Make executable's fifteen behavioral
audit groups including the pinned pyls comparison and 3dAutomask comparison.
`git diff --check` passed, and the three core AFNI files remain unchanged.
Sanitizers were not rerun for this reader simplification. Logs and reports
are under `/tmp/afni-pls-standard-io`.


## 14. M4 scope and implementation sequence (2026-11-30)

### Confirmed inferential scope

- The primary confirmatory endpoint is the omnibus statistic `sum(s^2)` over
  the full thin spectrum, equivalently the squared Frobenius norm of R. The
  reporting rank cutoff does not change this statistic.
- The unrotated leading singular value is a secondary/exploratory endpoint.
  Label its p-value accordingly; a significant secondary result does not
  replace a nonsignificant primary test. No confirmatory two-endpoint family
  is claimed. No later-LV, voxelwise or contrast-specific significance is added.
- Cover global behavioral and within-subject task PLS. Behavioral permutations
  exchange complete Y subject profiles within group, preserving condition
  pairing and keeping all behavioral columns together. Task permutations
  exchange conditions within each subject, retaining group membership.
- These schemes require exchangeability under their respective nulls. Equal
  means alone do not justify task condition relabeling when condition variances
  or dependence differ. Family/site/longitudinal restrictions beyond the
  supported design require a separate scheme; do not silently infer them.
- Fixed-contrast significance testing is a separate follow-up. M3's signed
  patterns, norms and raw-pattern subject scores remain descriptive outputs.

### M4a — Resampling indices and replay

1. Reuse `THD_perm_scheme_new`, within-block restrictions and
   `THD_perm_set_build` from the user's `thd_permute` module. Build behavioral
   sets on subjects with groups as blocks; expand each subject assignment to
   all its condition rows. Build task sets on rows with subjects as blocks.
   Use permutations only, without sign flips or equivalence-class collapsing.
2. Keep immutable source-row mappings independent of matrix fitting. Validate
   bijectivity, bounds, group/subject restrictions and condition pairing before
   evaluating a draw, including imported mappings and interleaved table rows.
3. Define a versioned index export/import format with explicit destination-to-
   source direction, subject/condition identities and original row mapping.
   Compare these records directly; do not hash input files or the design.
   Import must validate the design and the
   sampling mode; an arbitrary index list must not masquerade as exact
   enumeration or as randomly sampled inference.
4. The shared builder already includes identity in slot zero for exact and
   random sets. Count it once. Make user-facing random draw counts distinct
   from total stored arrangements, and report the actual mode if the builder
   substitutes exact enumeration for a small finite group.
5. Construct sets serially before evaluating statistics; the existing random
   builder uses process-global RNG state. Store mappings so worker scheduling
   cannot change the sampled draws. Check memory costs before materialization.

Exit: explicit mappings match the independent oracle on independent/repeated,
unequal-group and interleaved designs; invalid mappings fail; export/replay
preserves mappings and statistics; tiny exact sets contain identity once and
all permitted arrangements with the correct multiplicity.

### M4b — Global null statistics and p-values

1. Add dataset-independent evaluation to `thd_pls.{c,h}` with input ownership,
   dimensions and failure contracts. Recompute the appropriate centered/scaled
   cross-block matrix for each mapping using the same definitions as the fit.
   Keep the analysis feature set fixed; no resample-specific feature selection.
2. Compute omnibus and leading-LV statistics without rotating null singular
   vectors toward the observed solution. Use all singular values for omnibus
   inference, including values below the display rank threshold. Handle zero
   matrices and tied spectra explicitly; do not redraw failed fits silently.
3. Use inclusive upper-tail comparisons with a documented numerical tie rule.
   For B random draws plus the observed arrangement, use `(1+exceedances)/(B+1)`;
   for complete enumeration, use the exact exceedance fraction. Do not add a
   second identity adjustment to the shared builder's identity-inclusive set.
4. Report actual draws, exact/random mode, group size when known, seed,
   exceedance counts and Monte Carlo uncertainty. Exact p-values have no Monte
   Carlo sampling uncertainty. Label the two endpoints' inferential roles.

Exit: exact tiny-design results match independently enumerated p-values;
identity, ties, zero matrices and failed fits have tested behavior; numerical
results match the oracle for identical explicit indices.

### M4c — CLI and provenance

1. Add opt-in permutation controls and index replay/export to `3dPLS.c`.
   Final option spellings and count semantics must be documented together.
   Existing runs without inference retain their descriptive behavior.
2. Print/save the null hypothesis, exchangeable unit, restrictions, statistics
   and endpoint roles. Write observed statistics, null distributions and
   p-value summaries with index provenance and explicit design identities.
3. Preserve output collision checks and map metadata. Global p-values belong
   in inference tables/provenance; salience maps do not become voxelwise tests.
   If descriptive contrasts are requested alongside global inference, explicitly
   identify them as untested rather than assigning them global p-values.
4. Update Make/CMake dependencies and focused test registration. Keep numerical
   code in user-authored/new files and developer tests in `src/pmolfese/tests`.

Exit: both build systems pass focused tests using their actual new executable;
CLI replay, reproducibility, malformed indices, output collision and scientific
metadata are covered by synthetic integration tests.

### M4d — Calibration report and release gate

1. Before simulation, freeze the scenario matrix in the audit manifest: behavior
   correlation/covariance; independent and repeated subjects; balanced/unequal
   groups; group-specific variance differences compatible with within-group
   exchangeability; and exchangeable task conditions with subject dependence.
2. Retain the existing prospective budget: 2,000 independent null datasets per
   scenario, 1,999 random draws per dataset, alpha 0.05, plus exact tiny designs.
   Apply the manifest's predeclared family-adjusted binomial diagnostic and
   report intervals, rejection rates, failures and conservative results. Merely
   failing to detect inflation is not proof of calibration.
3. Report the primary endpoint and secondary endpoint separately. Include
   leading-mode alternatives to verify that later-mode claims are not made.
   Keep power experiments and deliberate exchangeability violations separate
   from valid-null calibration scenarios.
4. Compare matched explicit-index results to the independent oracle. Explain
   reference-tool rotation/convention differences rather than adjusting the
   implementation solely to force agreement. Record seeds and versions.

Exit: publish the numerical and calibration results with their supported scope
and limitations. Smoke tests alone do not complete M4. M4a supplies mappings only; null statistics, p-values and calibration remain
for M4b onward.

### Separate follow-up: fixed-contrast significance testing

The user explicitly deferred this work beyond M4. Before implementation, define
whether inference targets each prespecified contrast alone or a joint family,
the contrast-specific null and valid resampling scheme, the pattern statistic,
and multiplicity correction across supplied contrasts. A global task-condition
null cannot automatically be reused as a test of one contrast in the presence
of other real condition effects. Add exact-reference and calibration tests for
that chosen contract. Existing M3 contrast estimates do not need to wait for it.


## 15. M4a implementation record (2026-11-30)

### Decisions and delivered behavior

- Versioned text files are approved. Accept only verified 3dPLS-generated replay
  files: regenerate the recorded scheme/seed, then compare every identity and
  mapping. Hand-authored diagnostic index lists are not supported.
- No SHA, checksums or other hashes of input files or designs. Files contain
  explicit Subj/Group/Condition records in original row order. The same design
  may be reused with different images or behavioral measurements; replay does
  not certify identical numerical inputs or identical fit statistics.
- `THD_pls_design` now owns subject membership and subject-by-condition row
  lookup indices. `THD_pls_permutation_rows()` validates unit bijections,
  restrictions and identity, then expands mappings to original-row indices.
  Numerical code remains dataset-independent in `thd_pls.{c,h}`.
- `3dPLS.c` reuses `thd_permute` for subject-within-group behavioral shuffles and
  row-within-subject task shuffles. No sign flips or equivalence collapsing.
  It constructs mappings serially and retains immutable row indices. Existing
  fitting remains unchanged; no null fits, p-values or contrast tests run yet.
- Make and CMake link the existing `thd_permute.c`. No shared permutation or
  core AFNI source was modified. Tests remain under `src/pmolfese/tests`.

### CLI contract

- `-permute B -permute_save FILE`: B random draws **plus identity**, with B >= 1.
  `-permute_seed S` defaults to 1 and accepts decimal 0..2147483647.
- When B+1 covers the finite group and that group has at most 200000
  arrangements, the shared builder enumerates exactly instead. Record both
  requested random draws and actual mode/count; do not mislabel exact draws.
- `-permute_exact -permute_save FILE`: require full enumeration. Exceeding the
  200000-arrangement cap fails explicitly rather than silently sampling.
- `-permute_load FILE`: regenerate and verify a stored mapping set. Generation
  and seed options are mutually exclusive with loading. An optional
  `-permute_save OTHER_FILE` writes the verified set without overwriting.
- Mapping materialization checks a 256 MiB allocation budget before calling
  the shared generator. Excessive requests fail with a smaller-draw suggestion.
- Existing table/mask/prefix options still apply; this stage also writes the
  ordinary descriptive fit outputs. JSON adds `permutation_mappings`, marked
  `mappings_only_no_inference`; top-level `inference` stays null.

Example option additions to an existing behavioral/task command:

```text
-permute 1999 -permute_seed 42 -permute_save draws.perm.txt
```

Replay against the same ordered design with a new output prefix:

```text
-permute_load draws.perm.txt
```

### Version-1 text format

The canonical LF-terminated file contains:

```text
3dPLS_PERMUTATIONS 1 behavior afni-perm-v1 auto 1999 42
dimensions NROW NSUBJECT NGROUP NCONDITION
sampling exact_or_monte_carlo NARRANGEMENTS GROUP_SIZE
direction destination_to_source
labels percent_encoded_utf8
row 1 SUBJECT GROUP CONDITION
...
map 1 1 2 3 ...
map 2 SOURCE_ROW_FOR_DEST_1 SOURCE_ROW_FOR_DEST_2 ...
...
end
```

All file indices are one-based; map 1 is identity. Random draws after it may
include additional identities or duplicate arrangements. Internal row indices
and the JSON identity-slot index are zero-based. `GROUP_SIZE=-1` means the
shared counter exceeded INT_MAX. An explicit exact request records `exact 0 0`
in the header instead of `auto B SEED`.

Safe label bytes remain readable; spaces, percent signs and other bytes use
uppercase percent encoding. Full design records and regenerated mappings are
compared directly, not by checksum. Reordered rows, altered labels, changed
mapping indices, mismatched modes/versions, extra or truncated content fail.
Generator identifier `afni-perm-v1` must change if the shared enumeration or RNG
convention changes; incompatible old files fail explicitly. Formatting edits,
including line-ending changes, are not accepted as canonical replay files.

### Validation

The C unit tests exercise interleaved behavioral profiles, within-subject task
maps, invalid sources, bijection/restriction/identity errors and allocation
failure cleanup. The independent Python audit enumerates tiny groups, checks
all mappings and multiplicities, verifies exact/Monte Carlo replay, and covers
changed seeds, corrupted metadata/indices, row order, unsupported headers,
count overflow, memory limits, no-overwrite and the no-input-checksum contract.
Validation passed on macOS arm64 with Make/GCC14 and separate CMake/Homebrew
LLVM builds: the core tests, all seven focused CTest tests, and nine mapping
CLI audit groups. Cross-build checks produced byte-identical exact and seeded
Monte Carlo mapping files and successfully replayed exports across builds.
AddressSanitizer and UndefinedBehaviorSanitizer passed the core unit tests
(including allocation failures) and the mapping CLI audit with application sources (including the shared permutation generator)
instrumented; linked AFNI/EISPACK/NIfTI libraries were not instrumented.
Logs and reports are under `/tmp/afni-pls-m4a`. Linux and concurrent generator
calls were not tested; construction is intentionally serial. No performance
claim is made. `git diff --check` passed.
Full M4 calibration remains outstanding; this is not a significance-testing
release.

## 16. M4b/M4c completion audit (2026-11-30)

Verified on `petepls` at `3c6333d17`. Dataset-independent permutation evaluation
refits the full cross-block matrix with fixed features. Omnibus sum(s^2) is
primary; leading singular value is exploratory. Inclusive relative ties,
identity-inclusive counting, exact denominators, Wilson Monte Carlo intervals,
and explicit failed-fit errors are implemented. No null rotation or later-LV,
voxelwise or fixed-contrast significance is claimed.

`-permute_test` opts into inference with generated/verified mappings. Outputs
include `.perm_null.1D`, `.perm_test.1D`, and JSON null/endpoint provenance with
`M4d_pending`. Mapping-only runs remain descriptive. Help, no-overwrite checks,
and Make/CMake test registration are implemented.

Fresh Make/GCC14 validation passed: PLS/SVD unit tests; seven analytic oracle
checks and 43 C/NumPy SVD comparisons; 14 behavior, eight task/contrast, nine
mapping/replay and 14 null-statistic audit groups. NumPy was 2.5.5 versus the
2.5.4 reference pin. External pyls and sanitizers were not rerun. Existing
CMake regeneration failed because `/tmp/afni-refactor-validation/bin/python`
no longer existed; this audit did not reconfirm build parity. The compiler
also found a literal percent in printf help; it is now escaped as `95%%`.

These numerical/exact-reference checks do not satisfy M4d calibration.

## 17. M4d calibration protocol and implementation (2026-11-30)

The frozen `m4d_protocol` in `pls_audit/manifest.json` defines 12 Gaussian
valid-null scenarios: ten behavioral (correlation/covariance crossed with
single-group independent, balanced/unequal independent groups, and
balanced/unequal repeated-condition groups) and two task designs. Each has
24 independent subjects, six brain features and two behavioral variables;
repeated designs have three conditions. Unequal groups have 8/16 subjects
and scale factors 1/3; balanced groups have 12/12. Subject random intercepts
contribute 60% of variance, and a shared within-block feature factor 25%.
X and Y are independent under the behavioral null. Task conditions are
exchangeable, including their covariance, within each subject. Behavioral
condition means may differ; profile reassignment preserves those conditions.

The budget remains 2,000 independent datasets and 1,999 random draws plus
identity per scenario. Dataset/seed streams derive from scenario and dataset
IDs, independent of worker scheduling. The diagnostic family has 24 members
(12 scenarios x two endpoints); flag inflation if the exact one-sided
Clopper-Pearson lower bound at 1-0.01/24 exceeds 0.05. This diagnostic family
does not make the exploratory leading-LV endpoint confirmatory. Report
pointwise two-sided 95% exact binomial intervals and conservative rates too.
No absence-of-inflation result is treated as proof of general validity.

`calibration_driver.c` calls the production generator, row-mapping, fit and
inference APIs; it does not implement a competing estimator. `calibrate.py`
generates float32 synthetic matrices, retains every failure without redrawing,
and flushes per-dataset counts/seeds/p-values. It compares all 2,000 explicit
arrangements in dataset zero of each scenario to the independent NumPy oracle.
Separate rank-one behavioral/task alternatives use 100 datasets each, with
no later-mode claims. Deliberate exchangeability violations are not simulated
and are outside this protocol's scope.

Build the non-installed adapter with `make -C src thd_pls_calibration` or
`cmake --build BUILD --target thd_pls_calibration`. Execute the full run:

```sh
python3 src/pmolfese/tests/pls_audit/calibrate.py \
  --bin "$PWD/src/pmolfese/tests/bin/thd_pls_calibration" \
  --out /tmp/pls-m4d-full --workers 4
```

The output directory must not already contain a run. `--smoke` explicitly
reduces the budget and never satisfies the gate. The new CTest smoke test
checks closed-form binomial bounds, deterministic data generation, all null
scenarios and separate alternatives. Long calibration is not part of CTest.

The local CMake Python cache was repaired to the available Homebrew Python;
no shared toolchain defaults changed. Focused Make and CMake builds pass and
all nine focused CTest tests pass. Help now follows 3dZipperZapper's uppercase
`~1~` headings, asterisk separators and spaced options, with the scientific
contracts preserved. The literal percent sign is escaped correctly.

### Completed calibration results

Full Make/GCC 14.4.0 run on macOS arm64: 24,000 null datasets, each with
1,999 random draws plus identity, and 200 separate alternative datasets.
Zero fit or oracle failures. All 24,000 explicit-index reference arrangements
(2,000 per scenario) match NumPy. CMake/Homebrew Clang 23.1.5 independently
passed the same 12 full-draw oracle comparisons; their counts and p-values
match Make. Python/NumPy versions and platform are saved in the run config;
NumPy is 2.5.5, not the historical 2.5.4 pin. Generation/inference is serial
per process; the runner used four independent worker processes.

Rates below are rejection percentages at alpha=0.05; brackets are pointwise
95% Clopper-Pearson intervals, also in percent. Each null row uses n=2,000.

| Null scenario | Omnibus primary | Leading LV exploratory |
|---|---:|---:|
| behavior_correlation_single | 5.00 [4.09, 6.05] | 4.85 [3.95, 5.88] |
| behavior_correlation_independent_balanced | 5.35 [4.40, 6.43] | 5.55 [4.59, 6.65] |
| behavior_correlation_independent_unequal | 4.75 [3.86, 5.78] | 4.75 [3.86, 5.78] |
| behavior_correlation_repeated_balanced | 5.25 [4.31, 6.32] | 4.95 [4.04, 5.99] |
| behavior_correlation_repeated_unequal | 5.60 [4.63, 6.70] | 4.85 [3.95, 5.88] |
| behavior_covariance_single | 5.20 [4.27, 6.27] | 4.95 [4.04, 5.99] |
| behavior_covariance_independent_balanced | 4.25 [3.41, 5.23] | 4.30 [3.45, 5.28] |
| behavior_covariance_independent_unequal | 4.80 [3.91, 5.83] | 4.90 [4.00, 5.94] |
| behavior_covariance_repeated_balanced | 5.30 [4.36, 6.37] | 5.15 [4.22, 6.21] |
| behavior_covariance_repeated_unequal | 4.85 [3.95, 5.88] | 5.10 [4.18, 6.16] |
| task_balanced | 5.10 [4.18, 6.16] | 5.20 [4.27, 6.27] |
| task_unequal | 4.95 [4.04, 5.99] | 5.15 [4.22, 6.21] |

No endpoint/scenario crosses the predeclared family-adjusted inflation
criterion; the largest adjusted one-sided lower bound is 0.04031. The lowest
observed rejection rates are 4.25%/4.30% for independent balanced covariance;
their intervals include 5%, so these are not evidence of systematic
conservatism. All pointwise intervals include the nominal rate. Absence of
flagged inflation is not proof of validity outside the tested family.

Separate rank-one alternatives (n=100 each): behavioral omnibus power 88%
[79.98%,93.64%], leading 90% [82.38%,95.10%]; task both 100%
[96.38%,100%]. These are sensitivity checks for these particular effects,
not general power/sample-size guidance or tests of additional modes.

Raw config, dataset seeds/counts/p-values and full intervals are under
`/tmp/pls-m4d-full`; CMake reference results are
`/tmp/pls-m4d-cmake-oracle.json`. These are local generated artifacts, not
committed test data; rerun the command above to reproduce. Exact tiny-design
results remain covered by the null-statistic CLI audit. Independent NumPy
formulas are the inference reference; no rotated pyls/Rotman permutation
comparison or claim of equivalence is made.

Scope limits: Gaussian six-feature fixtures with 24 subjects; no high-dimensional
whole-brain simulation, heavy tails, nuisance adjustment, nonexchangeable
conditions, bootstrap, later-LV, voxelwise or contrast-specific inference.
Linux, sanitizer reruns and large-data performance remain untested in this
work package. M4d completes this predeclared family, not the M6 release gate.

## 18. M5a bootstrap foundation and inline contrasts (2026-11-30)

M5 is in progress, not complete. The first increment adds dataset-independent
`THD_pls_bootstrap_rows` and `THD_pls_bootstrap_fit` in `thd_pls.{c,h}`.
Sample subjects with replacement within group using the existing stratified
resample generator, then expand each draw to the subject's full condition
profile. Destination slots retain their design identities; X and Y move
together. Draw zero is a bootstrap draw, not an inserted identity. Immutable
mappings can be evaluated in any order. The developer harness generates sets
serially before evaluation, so worker scheduling cannot change assignments.

The refit learns means/scales anew in each draw, preserving the observed
structural feature set. Behavioral retained-X/Y columns becoming constant
are separate degeneracy statuses in correlation AND covariance mode, following
the existing observed-fit policy. Task retains constant features. Loss of
observed retained rank is another explicit degeneracy. Invalid input,
allocation failure and numerical failure are errors, not sampling degeneracies.
Every non-success returns no model; there is no redraw or silent exclusion.
Successful fits are owned and UNALIGNED. There are no bootstrap CLI options,
BSR maps, percentile intervals or coverage claims in this increment.

C tests cover interleaved repeated rows, repeated sources, group restrictions,
paired X/Y refits, structural exclusions, constant-X/Y and rank-loss statuses,
input/model ownership and allocation-failure cleanup. The independent NumPy
audit covers independent/repeated subjects, single/unequal groups, correlation,
covariance and task fits. It checks all 250 draws, including degeneracies,
and reversed evaluation order. Run with:

```sh
make -C src thd_pls_unit thd_pls_bootstrap_audit
src/pmolfese/tests/bin/thd_pls_unit
python3 src/pmolfese/tests/pls_audit/test_bootstrap.py \
  --bin "$PWD/src/pmolfese/tests/bin/thd_pls_bootstrap_audit"
```

Next: mode matching with joint signs; explicit handling of near-degenerate
subspaces; streaming double moments of a documented salience convention;
aggregate failure/degeneracy policy that does not condition summaries on
successful fits; then bootstrap index replay/provenance and CLI. Bootstrap
uncertainty, split-half stability and held-out evaluation retain separate gates.

### User-requested contrast interface revision

The user replaced file-based contrast input with inline expressions; no file
compatibility is retained. This supersedes the earlier file-table CLI contract:

```text
-contrast faces_minus_houses 'SYM: +faces -houses'
-contrast young_faces 'SYM: +young/faces -young/houses'
-contrast faces_vs_rest 'SYM: +faces -0.5*houses -0.5*objects'
```

Repeat the option for each named contrast. Use Group/Condition with multiple
groups; condition-only shorthand is allowed with one group. Terms allow quoted
labels with spaces inside the shell-quoted expression. Omitted cells are zero;
duplicate cells/names, unknown/ambiguous labels and nonfinite weights fail.
Existing unit-L2, per-group zero-sum and rank checks remain unchanged. JSON
records `input: inline`, expression strings, names and normalized coefficients.
Contrasts remain descriptive even with global permutation tests. Help and
synthetic CLI tests now use inline contrasts; obsolete `-contrasts FILE` fails.

### Validation of this increment

Make/GCC14 and CMake/Homebrew LLVM focused builds pass. All ten focused
CTest tests pass. The Make binary passes eight task/contrast and 14 global
null-statistic audit groups. Both bootstrap audit builds match NumPy on
219 successful refits and 31 explicit degeneracies across 250 draws, with
identical results when evaluation order is reversed. PLS C unit tests,
including injected allocation failures, pass under ASan/UBSan with
`thd_pls` and `thd_linalg` instrumented; linked AFNI/EISPACK/f2c libraries
are not instrumented. No bootstrap coverage or BSR claim is made. Linux and
concurrent evaluation are not tested. `git diff --check` passes.

## 19. M5b mode matching and streaming bootstrap ratios (2026-11-30)

The numerical API now provides `THD_pls_align` and `THD_pls_bootstrap_run`.
This is still a developer/API increment: the command has no bootstrap options
or BSR datasets yet, and M5 is not complete.

### Frozen conventions

- Match the reference's retained modes one-to-one to retained draw modes by
  maximizing the sum of absolute joint cosines: `(Uref' Udraw + Vref' Vdraw)/2`.
  Each block has unit columns and equal weight. A rectangular shortest-path
  assignment solves the global optimum; a greedy nearest-mode rule is not used.
  Draws may have extra retained modes. Report source-mode indices, the joint
  sign, absolute similarity, and assignment margin without mutating factors.
  That sign applies to BOTH U and V and their scores. There is no Procrustes
  rotation and no change to the permutation-testing path.
- Saliences for BSR are **unit V columns**, in the same transformed-feature
  coordinates as ordinary salience maps. The numerator is the observed unit
  salience. The denominator is the sample standard deviation of aligned
  bootstrap saliences, with denominator B-1, not the Monte Carlo mean's SE.
  Means/scales are re-estimated in every paired refit; original feature
  exclusions remain fixed.
- Match ambiguity is explicit: flag a mode if its joint similarity is at most
  `match_tol`, or if forbidding its assigned edge yields a total assignment
  score within `match_tol` of the optimum. Default `match_tol=1e-8` is an
  absolute score tolerance. Exact assignment ties break deterministically by
  index but are not treated as uniquely identifiable modes.
- Spectral degeneracy is explicit on BOTH fits. A mode is flagged when any
  other thin singular value differs by at most `gap_tol*s_max`, including
  discarded modes. Default `gap_tol=1e-6`. These configurable tolerances are
  numerical/stability conventions, not confidence thresholds or a universal
  test of mode identifiability.
- Report retained-subspace overlap separately on U and V: average squared
  principal-angle cosines, computed from squared cross-basis inner products.
  Internal rotations of a tied block preserve this quantity. A tied cluster
  crossing the reference/matched draw selection boundary makes the subspace
  diagnostic undefined. Equally good assignments selecting different draw
  spaces also invalidate it; column-exclusion assignment checks detect this.

### Streaming and failure policy

Use double Welford mean/second-moment updates, holding one refit at a time.
Additional summaries occupy O(p*k+B), plus O(k*draw_rank) matching workspace,
not B full brain maps. Assignment and ambiguity checking cost O(k^3*draw_rank)
per draw in the worst case; no performance claim is made.

Individual-mode summaries require EVERY requested draw to be valid for that
mode. A constant-X/Y or rank-loss draw invalidates all BSR modes. A matching
or spectral flag invalidates its affected mode across the whole ensemble.
Invalid modes return NaN mean/SD/BSR and false validity. This intentionally
strict initial policy does not estimate success-conditioned bootstrap moments.
There is no redraw. Refit statuses, reason counts, mode flags and usable-draw
counts remain available. Numeric/allocation/input errors abort with a diagnostic
and no partial result. Zero SD returns NaN BSR and false validity, never infinity.

Subspace summaries explicitly report how many draws had valid subspaces;
they are conditional diagnostics when some draws fail, not unconditional
stability/coverage claims. A tied block can have valid subspace overlap while
all its individual-mode BSRs are undefined. No statistic code or p-value is
assigned to BSRs. Sensitivity/coverage validation of this strict policy remains
a release gate, especially for small or discrete-valued data with frequent
degenerate draws.

### Validation and remaining M5 work

C tests compare optimal assignments (including forbidden edges) with exhaustive
solutions on small rectangular cases. They cover joint signs, extra draw modes,
near ties on both fits, retained-boundary ties, rotated tied subspaces,
nonfinite factors, rank-zero references, zero SD, rank-loss draws and every
injected allocation failure. Streaming moments also match a stored two-pass
reference. Python independently enumerates assignments and compares NumPy
refits, flags, subspaces, means, sample SDs and BSRs for explicit draws in
forward and reversed order. The expanded fixtures include sufficiently large
groups to exercise valid BSRs as well as invalid summaries.

Still outstanding: optional Procrustes reference comparison, Y/cell percentile
intervals, bootstrap index export/replay and CLI/maps/provenance, split-half
stability, held-out evaluation and bootstrap coverage/sensitivity studies.
The M4 permutation calibration does not validate these bootstrap summaries.

Validation result: expanded explicit-index audit passes 468 successful refits,
32 degenerate refits and 105 valid BSR entries across 500 draws. Invalid modes
match the independently enumerated NumPy assignment/flag oracle too. The
subspace diagnostic covers the full retained space, not each tied cluster
separately. Build/test logs for this increment are under `/tmp/pls-m5b-*`;
generated audit binaries/results are not source artifacts.

Make/GCC14 and CMake/Homebrew LLVM builds pass, as do all ten focused CTests.
The Make unit test and expanded bootstrap oracle pass against the rebuilt
binaries. ASan/UBSan pass the C unit suite, including assignment and streaming
allocation-failure paths; linked AFNI/EISPACK/f2c libraries were not instrumented.
No Linux, concurrent-evaluation, performance or bootstrap coverage claim is
made. `git diff --check` passes.

## 20. M5c bootstrap CLI, replay and output maps (2026-11-30)

This increment exposes the M5a/M5b numerical APIs in `3dPLS`; it does not
complete M5. Both behavioral normalizations and task mode support:

```
-bootstrap B                 # B >= 2, evaluate all requested draws
-bootstrap_seed S            # generation only; default 1, 0..INT_MAX
-bootstrap_save FILE         # optional export; never overwrite
-bootstrap_load FILE         # verified replay instead of count/seed
-bootstrap_gap_tol T         # default 1e-6, finite [0,1)
-bootstrap_match_tol T       # default 1e-8, finite [0,1)
```

Bootstrap sampling preserves group sample sizes and complete subject condition
profiles. Behavioral X and Y move together. Mappings are materialized serially
using the shared stratified resampling generator before refitting; there is no
inserted identity. Random identity draws remain valid draws. The observed
structural feature set stays fixed and cell transforms are refitted each time.
Bootstrap can run alongside permutation inference and inline fixed contrasts;
BSRs summarize LVs, not contrast significance.

### Canonical index format and replay contract

Version 1 starts with `3dPLS_BOOTSTRAPS 1 MODE afni-bootstrap-v1 B SEED`.
Records include dimensions, sampling policy, destination-to-source direction,
percent-encoded labels, ordered subjects/groups and original table rows with
subject/group/condition identities. Each draw records both subject assignments
and expanded original source-row indices, all one-based on disk. An explicit
end marker terminates the stream.

Replay regenerates the recorded stream and compares every canonical record
and index, rejecting changed design/order/mode, altered indices, unsupported
versions, truncation and trailing content. The index format does not certify
measurements or model settings: changed image/behavior values are allowed and
the current normalization/rank/alignment settings apply. Tolerances and actual
fit settings are saved in output provenance. Verified sets may be exported to
a different, nonexistent file. Mapping storage is limited to 256 MiB before
allocation. Both index exports are checked against each other and all planned
output paths, including equivalent parent-directory spellings and AFNI
HEAD/BRIK names, before any export is created.

### Outputs and explicit degeneracy policy

- `.bsr`: observed unit V salience divided by aligned bootstrap sample SD.
- `.boot_se`: that sample SD, with B-1 denominator; not the Monte Carlo SE
  of the mean. Singular values do not scale these saliences.
- `.bsr_valid`: authoritative per-voxel/LV mask, 1 for defined BSRs.
- `.bootstrap.1D`: per-LV usable/requested counts, accumulated reason flags,
  valid-voxel counts and zero-SD counts.
- `.bootstrap_draws.1D`: every requested draw's refit status.
- `.json`: generator/seed, replay paths, alignment/tolerances, strict policy,
  refit and mode counts/flags, and conditional full-subspace overlaps/count.

The three volume outputs follow the existing prefix format, geometry and
history conventions, with one labeled sub-brick per retained observed LV.
They carry no statistical distribution tags. Undefined entries and voxels
outside the retained feature set are zero-filled; `.bsr_valid` distinguishes
these from valid zero ratios. Finite values outside float-map range stop output
rather than becoming infinities or underflowing silently.

Every requested draw must identify a mode for its BSR/SD summary to be usable.
In behavior mode, a resample-constant retained X feature or Y column in any
cell invalidates all mode summaries. In either mode, loss of retained observed
rank does the same. Near-tied spectra or ambiguous assignments invalidate the
affected modes. No failed draw is redrawn or silently omitted. Zero SD leaves
the BSR undefined even when all mode matches succeed. Numerical/allocation
errors abort rather than being treated as statistical degeneracies.

Mode flags are bitwise sums: 1 observed spectral gap, 2 draw spectral gap,
4 ambiguous assignment, 8 degenerate refit. Draw status 0 means a successful
refit, not necessarily a valid alignment; statuses 1/2/3 mean constant X,
constant Y and rank loss. Full retained-subspace overlap may remain meaningful
for internally tied modes and reports its own valid-draw count. This is a
conditional descriptive diagnostic, not a per-cluster result or coverage
guarantee. The help documents these distinctions and includes generation and
replay examples.

### Validation and remaining work

`test_bootstrap_cli.py` compares explicit-row refits, global mode matching,
flags, two-pass sample SDs and BSR maps against the independent NumPy oracle.
Cases cover behavioral correlation, repeated behavioral covariance, repeated
task fits, interleaved labels with spaces, changed measurements on replay,
strict degenerate refits, tied modes with valid full-subspace overlap, zero SD,
custom tolerance provenance, rank-zero refusal, malformed files/options,
reordered designs, path collisions, and combined permutation/bootstrap/inline
contrast output. Both NIfTI and native AFNI metadata are checked, including
absence of statistic codes. The test is registered in CMake.

Make/GCC14 and CMake/Homebrew LLVM builds pass on macOS arm64. The CLI audit
passes against the Make executable and replays its explicit indices against
the CMake executable. All eleven focused CTests pass (PLS, linear algebra and
permutation tests). Logs are under `/tmp/pls-m5c-*`; generated outputs are not
source artifacts. `git diff --check` passes. No new sanitizer or Linux run is
claimed for this CLI increment; Section 19 records the earlier core sanitizer
checks.

Remaining M5 work: Y/cell percentile intervals, split-half stability, grouped
held-out projection and leakage tests, optional Procrustes reference comparison,
and bootstrap coverage/failure-policy sensitivity studies. The strict policy
can produce many undefined maps in small or discrete-valued samples; its
statistical sensitivity remains unvalidated. M4's global permutation calibration
does not validate these bootstrap ratios.


## 21. M5d Y/cell bootstrap percentile intervals (2026-11-30)

Every bootstrap run now also summarizes the matched and jointly sign-aligned
unit-U saliences. Behavioral rows follow `cell*q + behavior`; task rows are
cells. These are the same weights as `.ysal.1D`, not structure correlations,
raw behavioral/cell means, predicted responses or singular-value-scaled patterns.
No extra CLI option is required: generation and replay both produce intervals.

### Estimator, storage and output contract

Retain `B * U_rows * retained_LVs` double samples while continuing to stream
brain-side V moments. Use the existing assignment/sign from each refit for
both factors. For each valid coordinate, sort its B U values and interpolate
linearly at zero-based indices `(B-1)*.025` and `(B-1)*.975` (type 7). The result
is a nominal pointwise 95% percentile interval, with no bias correction or
multiplicity adjustment. Few draws poorly resolve the tails; nominal 95% is
not a claim of achieved coverage.

Temporary U samples have a separate 256 MiB cap, checked without overflowing
size arithmetic before allocation/refits, and are released before return.
The returned API fields `u_rows`, `u_low`, `u_high` and `u_valid` describe
arrays in `[U_row][retained_LV]` order. Additional summary memory is now
O(p*k + B*U_rows*k), plus one fit and matching workspace; no B brain maps
are retained. All new allocations participate in failure cleanup.

The additional text file is `PREFIX.boot_y.1D`:

```
cell y_column lv observed_U lower95 upper95 valid usable_draws requested_draws flags
```

Cell/Y/LV identifiers and observed values match `.ysal.1D` exactly; task mode
uses y_column=0. Existing JSON cell and behavior axes identify the numeric
columns. Bounds are written in double precision. JSON records the unit-U
quantity, level, probabilities, interpolation convention, pointwise scope,
strict policy, undefined/constant conventions, storage cap and unvalidated
coverage. The new path participates in existing overwrite/collision preflight,
including coexistence with inline contrasts and permutation inference. Help
explains these conventions and the difference from BSRs.

### Degeneracy is shared with BSRs

The same all-draw mode flags and usable counts determine interval validity.
A constant retained X or Y in a behavioral resampled cell, or retained-rank
loss in either mode, invalidates all mode intervals. Spectral/matching flags
invalidate only the affected modes. Invalid bounds are NaN with valid=0;
there are no successful-draw-only intervals and no redraws. The observed U
estimate and all counts/flags remain available even when bounds are invalid.

An identified constant U coordinate gives a valid zero-width interval, since
percentiles do not divide by SD. This intentionally differs from a BSR with
zero denominator. Tied modes remain invalid even when their full retained
subspace is stable; an identified separated mode can still have valid
intervals alongside a tied pair. Numerical/allocation errors abort the whole
bootstrap result, preserving the existing failure contract.

### Validation and remaining M5 work

The explicit-index NumPy audit now compares unit-U bounds against
`numpy.quantile(..., method='linear')`, using independent exhaustive mode
matching, in forward and reversed draw order. It still covers 500 draws
(468 successful refits, 32 explicit degeneracies) and 105 valid BSR entries.
The CLI oracle checks both behavioral normalizations and task intervals,
row/column identity, counts, flags, invalid NaNs, valid constant intervals,
exact replay, changed measurements and Make-to-CMake replay.

C tests cover two-draw interpolation, repeated values, constant identified
weights, constant-X/Y draws, rank loss, tied modes, a separated mode alongside
a tied pair, storage-cap refusal, and every injected allocation failure in
bootstrap summarization. Existing BSR/SD results continue to match their
oracle. Make/GCC14 and CMake/Homebrew LLVM builds pass on macOS arm64;
all eleven focused CTests pass. ASan/UBSan pass the expanded C unit suite
with PLS and linear algebra instrumented; linked MRI/EISPACK/f2c libraries
are not instrumented. `git diff --check` passes. Logs and generated validation
artifacts remain under `/tmp/pls-m5d-*`, outside source control.

M5 remains incomplete: split-half stability, grouped held-out evaluation and
leakage tests, optional Procrustes reference comparison, and bootstrap
coverage/failure-policy sensitivity remain. No Linux, concurrent-evaluation,
performance or calibrated-coverage claim is made for this increment.


## 22. M5e subject-separated evaluation and split stability (2026-11-30)

Implemented `THD_pls_subject_fit`: select complete subjects from a validated
design, rebuild compact subject IDs while preserving group/cell axes, and
learn features/transforms/orientation exclusively on selected rows. Excluded
rows are not inspected by this API. Each training group requires two subjects.
`THD_pls_align_features` compares independently selected feature sets by
zero-padding V onto the original mask axis, preserving unit norms rather than
refitting on a data-selected intersection. Existing bootstrap alignment is
unchanged.

The CLI now accepts either `-cv_fold COLUMN` or `-split_half COLUMN`. Labels
must be predeclared, constant within subject, and are ordered by first
appearance. Evaluation requires an explicit prespecified mask; whole-sample
`-automask` is rejected. CV uses each label as held-out subjects, trains on
its complement, and projects using training-only transformations/weights.
Behavioral metrics are within-test-cell X/Y score correlations. Task CV
requires fixed inline contrasts and reports contrast-weighted held-out cell
mean brain-LV scores within each group. There is no component selection,
test-driven orientation/alignment, pooled-fold score, aggregate p-value or
implicit averaging across differently fitted modes.

Split-half mode requires exactly two labels and two subjects per group in
each half. Both halves fit independently; the first label is the reference.
Matching/signs use the default bootstrap tolerances. Lower reference-rank
support in the second half (or zero reference rank) yields explicit invalid
comparisons with flag 8. Ties/ambiguity invalidate affected mode cosines while
subspace diagnostics remain separate. This is stability, not prediction
accuracy. A single explicit split provides no confidence interval.

`PREFIX.eval_folds.1D` saves row/subject membership, roles and fold ranks.
`PREFIX.eval_scores.1D` saves held-out scores with training spectral flags
(empty for split-half runs); task Y scores are NaN. `PREFIX.eval_metrics.1D`
saves per-fold metrics or split U/V cosine/subspace stability. Undefined
metrics are NaN with false validity; rank-zero CV models have membership
records but no fabricated LV rows. Tied training modes have undefined CV
metrics. JSON saves each partition's training transforms, factors, feature
voxel indices and rank, without borrowing full-data model state. Fold models
are retained for audit export, so their storage scales with fold count; no
constant-memory CV claim is made.

Validation: `test_evaluation_cli.py` independently reconstructs training
cross-matrices, transforms and held-out projections for behavioral correlation,
covariance and task fits, checks cell correlations/prespecified task effects,
and checks split stability against exhaustive NumPy matching. Perturbing test
X or Y cannot change that fold's complete exported model. Tests include
training-only feature exclusion, cross-partition subjects, invalid labels,
missing training groups, tied modes, rank-zero folds, rank loss, combined
bootstrap/permutation/contrast output at maximum output-array occupancy, and
export collisions. Both Make and CMake executables pass. C tests exercise
excluded nonfinite rows, different retained feature axes and all injected
allocation failures in both new APIs. ASan/UBSan pass with PLS and linear
algebra instrumented; linked libraries are not instrumented. Existing eleven
focused CTests pass. New standalone tests remain under the user's authored
PLS audit directory; shared test registration has not been edited this turn.

## 23. M5f coverage/failure-policy audit: failed release gate (2026-11-30)

Frozen protocol `m5_gaussian_v1` is in `calibrate_bootstrap.py`: six scenarios,
1,000 independently seeded datasets each, 499 subject bootstrap draws per
dataset, seed 2026113005, three brain features and two behavioral variables.
Single-group cases have 64 subjects; two-group cases have 32 and 48. Repeated
cases have three conditions. Gaussian profiles share half their variance
within subject; two-group noise scales are 1 and 1.5. Behavioral population
cross-block spectra are .65 and .30 before cell stacking/scaling; task signals
have two separated population modes with centered cell means. Only the first
two population modes are coverage targets. Population/sample matching is used
solely to account for coverage; the production bootstrap remains aligned to
the observed sample fit.

The predeclared family has 74 coordinate/mode intervals. Flag undercoverage
when the one-sided 99% exact binomial lower bound on noncoverage exceeds .05,
with Bonferroni adjustment across the family. Undefined rates above 1% are
separate flags. Failure or degeneracy is never redrawn. Absence of a flag
would not establish universal coverage or validate BSR z/p interpretations.

| Scenario | Coordinate coverage range | Undercoverage flags |
|---|---:|---:|
| Behavior, correlation, single group | 93.9–95.2% | 0/4 |
| Behavior, covariance, single group | 92.0–94.2% | 2/4 |
| Behavior, correlation, repeated/two groups | 90.0–96.4% | 3/24 |
| Behavior, covariance, repeated/two groups | 89.0–95.8% | 13/24 |
| Task, single group | 94.1–96.5% | 0/6 |
| Task, two groups | 93.1–96.5% | 0/12 |

All 6,000 datasets completed: zero computational failures, zero undefined
intervals in this regular family, **18 undercoverage flags**. Full results,
protocol and per-dataset seeds/counts are at `/tmp/pls-m5f-full`. Independent
NumPy checks reproduce all 499 refits and percentile bounds for dataset zero
in every scenario (2,994 draws); `test_bootstrap_calibration.py` preserves
this audit with a configurable draw count. This is an empirical limitation
of these percentile summaries, not an observed discrepancy between the C
implementation and its oracle. Help and interval provenance now explicitly
identify the failed coverage gate; nominal 95% remains an exploratory label.

A separate frozen stress protocol (`m5_degeneracy_stress_v1`, seed 2026113006)
uses 200 datasets and 499 draws per case:

| Stress case | Usable individual-mode summaries | Draw counts: OK / constant X / constant Y / rank loss |
|---|---:|---:|
| Four-subject continuous behavior | 0/400 | 65166 / 1551 / 0 / 33083 |
| Eight-subject discrete behavior | 0/400 | 89936 / 3905 / 3178 / 2781 |
| Identical tied task profiles | 0/400 | 99800 / 0 / 0 / 0 |
| Equal population behavior modes, n=32 | 400/400 numerically | 99800 / 0 / 0 / 0 |

The first cases expose the strict policy's loss of usable summaries; none
was skipped/redrawn. The last case is crucial: empirical spectra can separate
even when population modes have no unique individual directions. A numerical
gap flag is not a statistical proof of population-mode identifiability.
No individual-mode coverage is claimed for that case. Results are at
`/tmp/pls-m5f-stress`. Bias correction or another interval method requires a
separate implementation/reference audit and a new frozen validation protocol;
the failed gate must not be relaxed retrospectively to obtain a pass.

M5's numerical functionality and sensitivity audit are present, but its
coverage release gate remains unresolved. Do not mark M6 complete or advance
M7/M8 as if these results validated 95% coverage. Optional Procrustes
comparison also remains unimplemented; no reference-compatibility claim is made.

## 24. M6 whole-repository baseline and file boundaries (2026-11-30)

The user requested M6–M8 sequentially, then explicitly authorized finishing
M5 prerequisites first. Edits are restricted to the user's authored `3d*`
and `thd_*` sources, plus their PLS tests and plan under `src/pmolfese`.
No shared build/test registration or other authors' analysis code was edited
in this turn. Existing unrelated working-tree changes were preserved.

The initial CTest baseline attempted all 444 registered tests: 350 passed,
94 failed/not run. Missing Python dependencies, unavailable NIfTI fixture
paths and stale binaries accounted for many failures. An isolated Python
3.13 environment was installed under `/tmp/pls-m6-testenv`, the official
NIfTI fixture download was enabled in the existing untracked CMake build,
and the entire configured CMake build was rebuilt successfully. The rebuilt
baseline passed **438/444**. Six remaining failures were:

- `install_linking`, `gifti_install_linking`: bundled-library tests invoke
  Ninja in a directory without `build.ninja`.
- `afni:start`, `do.examples`: configured `xvfb-driver` does not exist.
- `3dSRM:check-auto`, `3dSRM:check-gram`: two log-format assertions per test;
  their numerical comparisons pass.

After M5e changes the full suite reproduced these six failures and additionally
hit an existing NIfTI test's stale `f4.to.clear.nii` output. Moving only that
identified generated file to `/tmp` and rerunning `nifti_comment_test` passed.
No test assertion or numerical tolerance was relaxed. Logs are
`/tmp/pls-m6-rebuilt-ctest.log`, `/tmp/pls-m5e-all-ctest.log` and
`/tmp/pls-m5e-nifti-rerun.log`.

The separate pytest suite also needs `afni_ci_test_data`, fetched under `/tmp`.
Its unchanged asynchronous harness is incompatible with Python 3.13; an
isolated Python 3.9 environment was prepared. All 31 test files were attempted
separately after a whole-suite invocation aborted in fixture setup. Direct
prefetching resolved the declared input files, including broken annex symlinks
missed by the first inventory. On-demand fetching also has a macOS spawn/
DataLad incompatibility (`Dataset` has no `__call__`), so expected-output
fixtures were prefetched directly without editing the harness or assertions.
414 previously missing reference outputs downloaded; ten were reported
unavailable by the configured public remote. Their exact paths are recorded
in `/tmp/pls-m6-missing-reference-files.txt`: six are the command logs and
DAT/MAP NIfTI outputs for `ptaylor/test_3dClusterize` and
`ptaylor/test_3dClusterize_new`; four are `anat_3mm_no_skull_aligned+orig.BRIK.gz`
outputs for `dglen` alignment cases. This is missing public reference content,
not a requirement for a private user dataset.

Initial per-file logs are under `/tmp/pls-m6-pytest-files`; fixture-resolved
reruns are under `/tmp/pls-m6-pytest-retry`, `/tmp/pls-m6-pytest-fetched`, and
`/tmp/pls-m6-pytest-final`. Black 20.8b1 and autopep8 were installed only in the
temporary test environment. The read-only PEP8 check passed; Black's first
failure is existing formatting in `tests/scripts/check_3dSRM_lss.py`.
No formatting was applied to other authors' files. The final aggregate of
latest per-file runs is **64 passed, 47 failed, 10 skipped, 2 xfailed** across
31 files; `/tmp/pls-m6-pytest-latest.json` maps every result to its log.
This is an aggregate of targeted reruns, not a single clean suite invocation.
The last compatibility reruns used NumPy 1.26.4 in the temporary Python 3.9
environment; this resolved RetroTS's removed `numpy.Inf` import, after which
its six tests reached output-text comparisons and failed there.

Remaining failures include GUI/Xvfb startup, expected-output text differences,
Black formatting, missing public reference content, unsupported file-type
comparisons in the shared test harness, and numerical reference differences
(including five `3dTstat` cases and several `ptaylor` cases). They were not
silently skipped or repaired by loosening tolerances. The full pytest suite
is not clean, and these results do not prove every unrelated program is free
of regressions. The focused PLS numerical checks, both builds, allocation
failure coverage, and core ASan/UBSan checks pass independently.

Future M6 work still includes a pinned public-data comparison, benchmark,
durable suite registration, release documentation/history and Linux validation
(where an environment is available). M7 will need minimal shared build-list
changes to link `thd_regression` and grouped/nested-CV dependencies into 3dPLS;
those changes lie outside the current edit allowance and must be presented
explicitly before modification. M8 requires its own CCA fitting/inference
validation, including PermCCA; it has not started. None of these milestones
is being declared complete by the current implementation or test results.


### Files expected for subsequent milestones

- M5 coverage follow-up: `src/3dPLS.c`, `src/thd_pls.c`,
  `src/thd_pls.h`, and PLS unit/oracle/calibration tests and this plan under
  `src/pmolfese`. Any replacement interval method needs a fresh frozen
  validation protocol; the existing failed protocol/results remain recorded.
- M6: the same source/help and audit files; the originally proposed
  `tests/scripts/test_3dPLS.py` and registration in `tests/CMakeLists.txt`
  are outside the present edit allowance. Keep runnable audits under
  `src/pmolfese/tests/pls_audit/` until that exception is authorized.
  A history entry would also require an exception for the appropriate
  `src/afni_history*.c` file, chosen using the maintainer convention.
- M7: `src/3dPLS.c`, `src/thd_pls.[ch]`, `src/thd_regression.[ch]`
  (possibly `src/thd_regression_internal.h`), and `src/3dMVPA.c` help.
  Inspect/reuse `src/thd_crossval.[ch]` before deciding whether its API
  needs changes. Extend the user's regression/PLS equivalence tests under
  `src/pmolfese/tests/`. Minimal link/dependency updates are expected in
  `src/Makefile.INCLUDE` and `src/CMakeLists_binaries.txt`; these require
  an explicit exception to the present file boundary.
- M8: start in `src/3dPLS.c`, `src/thd_pls.[ch]` and PLS audit tests;
  touch `src/thd_linalg.[ch]` or `src/thd_permute.[ch]` only if the
  whitening/sequential-inference implementation actually needs shared API
  changes. Each such change requires rerunning affected existing consumers.
  Pin the external PermCCA reference and public input data in the audit
  manifest; downloaded reference code/data belong outside the source tree.

No new program is currently proposed, so no further packaging registration
change is assumed. `src/CMakeLists_mri.txt` is needed only if library ownership
changes. These are anticipated dependencies, not authorization to edit files
outside the user's stated boundary. No private dataset or user upload is
currently needed; the remaining external requirements are public reference
materials and an available Linux validation environment.


## 25. Interval correction investigation and recalibration (2026-12-01)

The user authorized investigating corrections while preserving degeneracy
handling and the existing test thresholds. The original failed percentile
study remains unchanged. `investigate_intervals.py` is an independent NumPy
prototype, checked against scalar SVD/exhaustive matching, SciPy's public BCa
API for unequal samples, analytic cap geometry, and finite-difference cluster
and SVD derivatives in `test_interval_investigation.py`.

The exploratory protocol `m5_interval_investigation_v1` uses seed 2026120101,
1,000 datasets per each of the original six scenarios, and 499 whole-subject
within-group draws. The old 74-coordinate, one-sided 99% Clopper-Pearson
noncoverage gate (Bonferroni .01/74, flag lower bound >.05) and >1% undefined
rate gate are retained. Exploration is explicitly separate from confirmation.

| Candidate | Undercoverage flags / 74 | Undefined-rate flags / 74 |
|---|---:|---:|
| Percentile baseline | 13 | 0 |
| Basic/reflected percentile | 68 | 0 |
| Bias-corrected and accelerated (BCa) | 30 | 53 |

BCa uses midrank bias probabilities and stratified subject jackknife
acceleration: d_gi=(n_g-1)/n_g*(mean_jack_g-jack_gi), then
sum(d^3)/(6*sum(d^2)^(3/2)). Complete repeated profiles are deleted together.
Invalid jackknives, zero acceleration denominator, singular BCa transform,
or requested tails beyond empirical order-statistic resolution are undefined;
there is no clipping to sample extremes or fallback to percentiles. These
additional BCa requirements do not alter production bootstrap flags/BSRs.
References: [Efron 1987](https://doi.org/10.1080/01621459.1987.10478410) and
[SciPy's multi-sample implementation](https://github.com/scipy/scipy/blob/v1.14.1/scipy/stats/_resampling.py).

### Directed angular regions

The cone candidate adapts the confidence-region construction of
[Fisher et al. 2016](https://doi.org/10.1080/01621459.2015.1062383) to PLS
unit-U vectors. Let c be the .05 type-7 quantile of aligned bootstrap U
cosines. The region is {u: ||u||=1, observed_U' u >= c}; the reported bounds
are its exact coordinate extrema. Joint U/V assignment and signs remain
unchanged: no absolute cosine, U-only reflection, Procrustes rotation, redraw,
or partial-draw summary. This is a within-one-mode vector region, not a
pointwise interval or a simultaneous region across modes. Its coordinate
projections are often conservative; whole-vector coverage must ALSO pass.

`THD_pls_bootstrap_run_interval` adds the explicit method choice while the
existing `THD_pls_bootstrap_run` preserves percentile behavior. The optional
CLI `-bootstrap_interval cone` is **exploratory**, not a calibrated replacement;
percentile remains the default. Both failed coverage protocols are identified
in help, JSON and `.boot_y.1D`. JSON records the cone cosine cutoffs. Cone
storage is B*k doubles instead of B*U_rows*k, with the same 256 MiB budget.
BSRs, refit statuses, mapping files, flags and validity policy are unchanged.
Index replay does not select an interval method; specify it again when loading.

The exploratory cone study passed both the 74-coordinate gate and an added
12-whole-vector gate. That did NOT establish calibration. The frozen production
confirmation `m5_cone_gaussian_v1` used fresh seed 2026120103, **2,000 datasets
per scenario (12,000 total), 499 draws**, and the same coordinate thresholds,
plus a separate .01/12 whole-vector family. Its result was **FAILED**:

| Scenario | Coordinate coverage range | Whole-vector coverage range |
|---|---:|---:|
| Behavior correlation, single group | 94.85–95.80% | 94.85–94.90% |
| Behavior covariance, single group | 92.65–93.95% | 92.65–92.80% |
| Behavior correlation, repeated/groups | 100–100% | 95.25–97.05% |
| Behavior covariance, repeated/groups | 99.95–100% | 95.80–95.85% |
| Task, single group | 97.60–100% | 94.20–94.20% |
| Task, groups | 99.80–100% | 94.10–96.05% |

There were two coordinate and two whole-vector undercoverage flags, all in
single-group covariance; zero computational failures and zero undefined
intervals. The calibration runner exits nonzero on a failed full gate.
Thresholds and datasets were not changed after seeing these results.
Artifacts: `/tmp/pls-interval-study-v1`, `/tmp/pls-cone-study-v1`, and
`/tmp/pls-cone-confirmation-v1`. Protocols and aggregate results are preserved
in the audit manifest; raw per-dataset records are reproducible from seeds.

### Studentization follow-up

`studentized_cones.py` independently estimates angular SE as the square root
of the trace of the unit-U differential covariance. Subject influence
contributions keep conditions together, use independent group weights, and
differentiate both scales in correlation mode. The SVD derivative includes
the part orthogonal to thin U. Bootstrap chord errors are divided by their
own estimated SE, and their .95 quantile is multiplied by the observed SE.
This prototype is not exposed in the production CLI. Finite-difference tests
validate the influence weighting and SVD derivative independently.
The exploratory seed had no gate flags but still only 93.3% whole-vector
coverage in the difficult covariance case. A separate frozen confirmation
`m5_studentized_cone_confirmation_v1` uses seed 2026120105 and 2,000 datasets
per scenario. It also **FAILED**: two coordinate and two whole-vector
undercoverage flags, all in single-group covariance. Whole-vector coverage
there was 92.90–93.05%; all other regular scenarios had no gate flags. There
were zero computational failures and zero undefined intervals. Full records
are in `/tmp/pls-studentized-cone-confirmation-v1`. This candidate remains
in the independent research harness, not production. No scientific release
gate has been relaxed, and M5/M6 remain open.

The negative conclusion is substantive: basic/BCa corrections and this
first-order studentization did not fix the coverage problem. A calibrated
double-bootstrap construction or inference by test inversion would be a
separate methodological investigation, with its own frozen confirmation;
raising the nominal confidence level or relaxing a gate to clear these failed
cases is not a correction.

### Implementation and regression checks

Make GCC14 and CMake LLVM builds pass. The existing bootstrap oracle passes
for both interval methods (468 refits, 32 explicit degeneracies); independent
NumPy checks reproduce all 499 refits and cone bounds for the first dataset
of all six confirmation scenarios, with both compiler builds. CLI tests cover
replay, malformed inputs, metadata, explicit-mask enforcement, and bitwise
unchanged BSR/SD/validity maps and diagnostic files between interval methods.
The core allocation-failure tests run both methods, including constant X/Y,
rank loss, full and partial ties, zero-SD ratios, unchanged unit-U vectors,
and memory-cap refusal. AddressSanitizer/UndefinedBehaviorSanitizer pass for
the PLS/linalg core; the linked MRI/EISPACK/f2c libraries are not instrumented.

The 800-dataset/499-draw degeneracy stress audit exactly reproduces the earlier
refit counts and mode flags with cone intervals. It additionally verifies that
all invalid intervals/cutoffs are undefined and no failed draw is discarded.
Equal population modes remain a separate non-identifiability stress case;
empirical numerical separation does not establish a population estimand.

All 444 registered CTests ran: **438 passed**, with the same six failures
listed in Section 24. The known stale NIfTI output was preserved under `/tmp`
before this run. Focused PLS/shared checks pass (12 tests). Logs are
`/tmp/pls-cone-all-ctest.log`, `/tmp/pls-cone-focused-ctest.log`,
`/tmp/pls-cone-cli-parity.log`, `/tmp/pls-cone-oracle.log`,
`/tmp/pls-cone-cmake-oracle.log`, and `/tmp/pls-cone-sanitize.log`.
The separate whole-repository pytest rerun attempted all 31 files. Latest
results are **64 passed, 47 failed, 10 skipped, 2 xfailed**, reproducing the
previous baseline. The first run had one extra system-check failure because
the sandbox prevented current-shell detection (`None` in `shell_list`);
rerunning that read-only file with process inspection allowed passed both
checks. Results and exact logs are mapped in
`/tmp/pls-cone-pytest-summary.json`. The help test's generated program-list
change was restored to its exact pre-run contents; no persistent edit outside
the authorized files was retained. The previously described reference, GUI,
formatting, text-comparison and numerical baseline failures remain unfixed.
Linux validation remains unavailable.

The original percentile calibration runner now also exits nonzero when a
full numerical/coverage/undefined-rate gate fails. Smoke runs still only
check execution wiring. This strengthens failure reporting without changing
any nominal level, threshold, scenario, seed or resampling policy. The full
6,000-dataset percentile rerun exactly reproduces the original per-scenario
counts, bounds and 18 undercoverage flags and now exits with status 1.
Artifacts: `/tmp/pls-percentile-regression-v1`.

## 26. Explicit mask requirement (2026-12-01)

At the user's request, every analysis now requires `-mask DSET`. `-automask`
is removed from accepted options and help. The old `automatic_mask` function
is retained inside a disabled `#if 0` block; it is not compiled or called.
Explicit-mask geometry, finite-value, empty-mask and feature-selection checks
remain intact. Provenance always records `mask_method=explicit` and the mask
input; the legacy automask exclusion counter is retained at zero for
schema-1 readers.

The CLI audit now requires a missing-mask error, rejects `-automask` both
alone and alongside `-mask`, verifies that failures produce no analysis
outputs, and checks that help documents the required mask without advertising
the removed option. Earlier automask validation records describe historical
behavior, not a currently supported workflow.

## 27. Undercoverage diagnosis with fixed acceptance rules (2026-12-01)

After the existing-program regression work, the user requested investigation
of the interval failures before returning to M6. `diagnose_intervals.py`
defines exploratory protocol `m5_interval_diagnosis_v1`, seed 2026120107:
2,000 datasets per arm, the six original scenarios at 499 draws, covariance
controls with 128/256/512 subjects, and paired 64-subject controls with 4,999
draws or Gaussian plug-in resampling. This is 22,000 dataset/arm evaluations
(18,000 distinct datasets) and 19,978,000 refits. The high-draw arm extends
the same initial 499 draws on the same datasets. The Gaussian control uses
the full empirical XY covariance and W_5(n-1, Sigma_hat)/(n-1), via
[SciPy's Wishart sampler](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.wishart.html).
It is a diagnostic for this Gaussian simulation, not a new assumption or
resampling option for 3dPLS users.

The coordinate family of 74, separate whole-vector family of 12, one-sided
99% Clopper-Pearson/Bonferroni noncoverage limits and >1% undefined-rate gate
are unchanged. All requested draws are retained; there is no redraw, dropped
failure, rotation, absolute-cosine sign handling, or partial-draw interval.
Numerical rank loss, ties, ambiguous joint U/V matching and nonfinite draws
invalidate affected mode summaries. Population alignment remains coverage
accounting only. No source/help/CLI interval change was made.

### Results and interpretation

The six original scenarios again FAIL: 23 percentile-coordinate flags,
four cone-coordinate flags and two whole-vector cone flags. All cone flags
are in the single-group covariance case. There were zero computational
failures and zero undefined intervals across all 22,000 evaluations.
The full diagnostic exits 1 for the failed original family and records
`release_validated: false`; extra exploratory arms cannot clear that gate.

| Covariance control | Whole-vector coverage, modes 1 / 2 |
|---|---:|
| n=64, 499 subject draws | 91.10% / 91.15% |
| Same n=64 datasets, 4,999 subject draws | 91.15% / 91.30% |
| Same n=64 datasets, 499 Gaussian plug-in draws | 91.35% / 91.50% |
| n=128, 499 subject draws | 94.25% / 94.35% |
| n=256, 499 subject draws | 95.25% / 95.25% |
| n=512, 499 subject draws | 93.90% / 93.90% |

Increasing B by tenfold does not resolve undercoverage. The Gaussian plug-in
control also fails, so changing only empirical subject draws to this fitted
Gaussian model is insufficient. Larger samples reduce the problem relative
to n=64 in these runs, but the results are not monotone and do not establish
a minimum sample size or a general coverage guarantee.

The estimated squared singular-value gap averages 1.2194 times its population
value in the n=64 covariance case. Descriptive quartiles of that estimated
gap have whole-vector coverage 93.4%, 93.6--93.8%, 92.2%, and 85.2%.
The highest-gap quartile has mean error chord 0.204 and mean bootstrap radius
0.405; the lowest-gap quartile has mean error chord 0.341 and radius 0.701.
Thus narrow regions in samples with apparently well-separated modes account
for many misses. This is an association supporting a finite-sample
mode-separation/uncertainty problem, not proof that a scalar gap adjustment
would correct it. These quartiles are diagnostic summaries, never exclusion
criteria or modified degeneracy thresholds.

Repeated/grouped covariance percentile coverage is 88.95--95.45%, with strongly
asymmetric coordinate-tail misses. For mode 2, the mean observed vector's
projection on the population direction is 0.8110; the mean bootstrap vector's
projection on its observed direction is 0.8163. The bootstrap coordinate bias
usually has the same sign as the observed coordinate bias. These measurements
are consistent with finite-angle/unit-vector curvature contributing to the
percentile problem. They do not rescue basic or BCa intervals, which already
failed the earlier studies. Cone projections cover those repeated-case
coordinates conservatively, but the single-cell covariance failure remains.

The next methodological experiment should address the confidence region's
finite-sample calibration (for example, nested-bootstrap calibration or test
inversion), rather than increasing B or applying a fixed inflation factor.
If nested resampling is implemented, preserve joint matching and all-draw
validity at both levels, validate against independent small examples, then
freeze a fresh confirmation across all six scenarios. See
[DiCiccio and Efron, Bootstrap Confidence Intervals](https://statistics.stanford.edu/technical-reports/bootstrap-confidence-intervals-0)
for calibration as a distinct inferential construction. No proposed method
is assumed to pass; M5/M6 remain open and M7/M8 have not begun.

### Reproducibility and verification

Artifacts: `/tmp/pls-interval-diagnosis-v1-final/{protocol.json,datasets.jsonl,report.json}`.
The initial run is retained at `/tmp/pls-interval-diagnosis-v1`; adding bias
diagnostics and strict full-run exit reporting reproduced every original
per-dataset diagnostic exactly. The audit manifest stores the protocol,
aggregate results and validation evidence.

- `test_interval_diagnosis.py` checks the previous coverage oracle for all six
  cases; scalar/exhaustive matching; rank loss, ties and nonfinite draws;
  identical directions; paired draw-count extension; and Gaussian covariance
  scaling against analytic Monte Carlo mean standard errors.
- The existing BCa/cap/influence/SVD-derivative investigation checks pass.
- Make GCC14 and CMake LLVM builds pass. Both interval methods pass the
  468-fit/32-degeneracy bootstrap oracle with both builds; all 499 refits and
  bounds for dataset zero of each frozen scenario match the NumPy reference
  (2,994 draws per method/build).
- All 10 CTests labelled 3dPLS pass. This checks implementation, not coverage.
- The 800-dataset/499-draw production cone stress audit exactly reproduces
  every earlier dataset record, including flags, refit counts and usable
  modes. Invalid endpoints/cutoffs remain undefined. Equal population modes
  still have no individual-direction coverage claim.
- No existing scientific threshold, frozen scenario or test tolerance changed.
  Linux validation remains outstanding.

## 28. Nested-bootstrap cone calibration experiment (2026-12-01)

The user requested nested calibration, independent verification with identical
degeneracy handling at both levels, and fresh confirmation in all six original
scenarios. This is implemented as a research prototype in
`tests/pls_audit/nested_bootstrap.py`, with a separate scalar/C replay oracle
`test_nested_bootstrap.py` and frozen runner `calibrate_nested.py`. Production
C, CLI options and interval defaults are unchanged by this experiment.

### Construction and validity contract

For each outer whole-subject resample, match its modes jointly in U/V to the
observed fit. Independently resample whole subjects from that outer sample
within each group, including its duplicated subject positions. Match each
inner fit to its immediate outer parent, using that parent's full retained
rank, including nuisance modes beyond the two population modes assessed here.
Groups, group sizes and repeated-condition profiles are preserved throughout.

For an observed mode, let e_b be its squared chord distance from the aligned
outer mode. Within outer sample b, compute squared chord distances e_bi from
its own aligned inner modes. Invert the inner type-7 quantile function to find
the smallest level t_b whose radius covers e_b. Select the ceil(0.95 B)-th
ordered t_b, which inverts the empirical inner-region coverage step function.
Use this calibrated level in the original outer error quantiles. Convert the
squared radius to directed cosine cutoff 1 - radius_squared/2 and project the
resulting spherical cap exactly onto each U coordinate. No absolute cosine,
Procrustes rotation, fixed inflation factor or nominal-level floor is used.
This applies the coverage-calibration principle described in
[DiCiccio, Martin and Young (1992), Section 2](https://www.math.wustl.edu/~kuffner/AlastairYoung/DiCiccioMartinYoung1992a.pdf)
to directed PLS cones; their scalar development does not prove this PLS
construction has the desired coverage.

Both levels use the existing relative rank tolerance 1e-10, singular-gap
threshold 1e-6, joint-match ambiguity threshold 1e-8 and failure flags.
Rank loss invalidates every retained parent mode. Ties and ambiguous matches
invalidate affected modes. Inner mode flags are mapped back through the outer
assignment, then accumulated across *all* requested fits. A failed inner draw
invalidates the affected final interval even if it lies below the calibration
coverage tail. No invalid draws are dropped or redrawn, and no interval uses
only the remaining draws. Nonfinite input is a hard error. A valid exactly
constant direction can retain a zero-width region.

An outer error exceeding the largest inner error requires an unattainable
inner quantile level, represented as infinity. If the selected calibration
level is infinite, the final interval is undefined. This unresolved-tail
condition is reported separately from numerical degeneracy; neither is
clipped, extrapolated or replaced with a fallback. Missing intervals remain
in the undefined-rate denominator.

### Frozen confirmation and independent checks

Protocol `m5_nested_cone_v1` uses fresh data seed 2026120110, 2,000 datasets
per original scenario, 499 outer draws and 199 inner draws per outer sample:
12,000 datasets, 5,988,000 outer refits and 1,191,612,000 inner refits. The
verification/smoke seed is separate (2026120109). The runner writes its protocol
and source hashes before generating confirmation data. All datasets are
recorded, including failures, and completeness/uniqueness is checked. The
original 74-coordinate and separate 12-whole-vector families, one-sided 99%
Clopper-Pearson/Bonferroni noncoverage gates and >1% undefined threshold are
unchanged. Non-smoke failures return exit status 1; the research runner never
sets `release_validated` true.

The independent oracle uses row-based fits, scalar exhaustive assignment,
bisection of quantile inclusion, and inversion of the outer coverage step
function. Explicit subject-index maps are replayed through both Make and CMake
C audit adapters at both levels. Tests include rank loss, constant X/Y,
partial/full ties, joint-sign ambiguity, permutations/signs, changing parent
ranks, batch-size invariance, constant directions, out-of-group indices,
nonfinite inputs and unresolved calibration tails. Additional small/discrete
repeated-profile cases compare 2,033 scalar refits and accumulated flags.
Synthetic report tests verify missing/duplicate cases, >1% undefined rates and
strong undercoverage cannot pass the inherited gates.

Confirmation artifacts: `/tmp/pls-nested-cone-confirmation-v1/` (protocol,
source snapshot, environment, per-dataset records and final report).

### Confirmation outcome: research gate passes; production work remains

The completed frozen run exits **0**: all 12,000 datasets are present exactly
once, with zero computational failures, zero undercoverage flags in the
74-coordinate family, zero undercoverage flags in the 12-region family, and
zero >1% undefined-rate flags in either family. All 1,197,600,000 requested
outer-plus-inner refits were evaluated. Wall time was 2,102.96 seconds with
8 workers and one BLAS/OpenMP thread per worker; this is a run record, not a
production performance benchmark.

An independent recount of the saved records agrees with every coverage count
and gate decision. It uses exact one-sided binomial tests against 5%
noncoverage instead of the report generator's beta-quantile calculation, and
checks dataset completeness, all refit counts, validity reasons, cap/coordinate
coverage consistency and frozen source hashes.

Coverage below is conditional on defined results for the **two predeclared
nonzero population modes**, using the unchanged population-to-sample matching
for coverage accounting. Undefined cases are retained in the separate rate
gate. A descriptive ordinary-cone control uses exactly the same datasets and
outer subject maps; it cannot rescue or change the nested gate.

| Scenario | Ordinary whole-vector coverage, modes 1 / 2 | Nested whole-vector coverage, modes 1 / 2 | Nested undefined rate, modes 1 / 2 |
|---|---:|---:|---:|
| Behavioral correlation, single | 95.95% / 95.95% | 96.59% / 96.59% | 0.20% / 0.25% |
| Behavioral covariance, single | 93.05% / 93.10% | 94.40% / 94.54% | 0% / 0.10% |
| Behavioral correlation, repeated/grouped | 97.10% / 95.40% | 96.00% / 95.97% | 0% / 0.70% |
| Behavioral covariance, repeated/grouped | 95.65% / 95.10% | 95.40% / 95.74% | 0% / 0.30% |
| Task, single group | 93.45% / 93.45% | 94.30% / 94.30% | 0% / 0% |
| Task, grouped | 94.70% / 96.60% | 95.20% / 95.65% | 0% / 0% |

The paired ordinary control still fails with two coordinate and two region
flags in single-group covariance. Nesting improves that case by about
1.35–1.44 percentage points and clears the fixed research gate. However,
covariance-single and task-single point estimates remain below 95%: absence
of a rejection is not proof of exact nominal coverage. Projected coordinate
coverage ranges from 94.40% to 100%; repeated/grouped coordinate bounds are
conservative (at least 99.95% in the behavioral repeated cases).

All regular-study refit statuses were successful, but the stricter two-level
matching audit still detected ambiguous assignments in six datasets when all
fitted modes are considered. A successful refit is therefore not equivalent
to a valid mode interval. Unresolved empirical calibration tails are likewise
kept distinct from numerical failure. For the observed third fitted mode,
tails were unresolved in 704/2,000 repeated-correlation, 571/2,000
repeated-covariance and 125/2,000 grouped-task datasets. These designs have
only two nonzero population modes, so no third-mode coverage claim was part
of the original gate. These results are reported, not discarded. When a
population target matches an observed third mode, its undefined result does
count against the corresponding predeclared target; this is included in the
rates above. Do not generalize the first-two-mode pass to every fitted mode.

Validation completed:

- Independent scalar nested oracle, 2,033 small/discrete scalar stress refits,
  analytic finite/zero-width/unresolved region checks, and gate regression
  cases pass. Partial ties at either level retain a valid leading interval
  while tied intervals remain undefined.
- Both Make and CMake C adapters pass 363 explicit-index outer/inner replay
  refits per build, including failure cases and their cone summary flags.
- Existing bootstrap oracles pass for both builds and both interval methods:
  468 successful fits and 32 explicit degeneracies per run. Existing six-case
  calibration oracles pass all 2,994 refits per build/method. The previous
  interval/diagnostic oracles also pass.
- All 10 CTest tests labeled `3dPLS` pass. The existing 800-dataset production
  stress records exactly match the prior audit. Focused Make and CMake builds
  pass, and `git diff --check` is clean.

The research prototype is limited to the small matrices in these audits
(three X features, two Y variables, at most three thin modes). It adds no
production nested-bootstrap API or CLI. **M5/M6 remain open**: the deployed
percentile/ordinary-cone paths have not inherited this research result. Next
production work would require `src/thd_pls.c`, `src/thd_pls.h`, `src/3dPLS.c`
and the user's PLS tests/plan: implement the calibrated method with explicit
inner counts/index replay and validity reporting, verify against this frozen
oracle, and validate the actual C implementation before treating the coverage
prerequisite as closed. M6's other release requirements remain outstanding;
M7/M8 have not begun.

## 29. Production nested calibration and prototype parity (2026-12-01)

The user requested implementation in 3dPLS, verification against the research
prototype, clear undefined-interval help, and existing regression tests before
M6. The production path is now available through:

```text
-bootstrap 499 -bootstrap_seed 42 -bootstrap_interval nested \
-bootstrap_inner 199 -bootstrap_save nested.txt

-bootstrap_load nested.txt -bootstrap_interval nested
```

The existing default remains `percentile`; `cone` and all v1 outer-only replay
files retain their behavior. This does not silently substitute a new method
in an existing analysis. The help retains the failed-coverage qualifications
for both old methods and states the limited coverage evidence for nesting.

### Implementation and output contract

`THD_pls_bootstrap_run_nested` in `src/thd_pls.c`/`.h` accepts explicit
outer `[B][subjects]` and inner `[B][I][subjects]` mappings. Inner indices name
positions in their outer sample, including duplicates. It uses the same
ordinary refit and joint U/V alignment machinery at both levels, including
parent-specific full rank, gaps against all thin modes and assignment-margin
ambiguity checks. It evaluates all requested refits, including after an outer
failure. No redraw, dropped failure, partial-draw interval or rotation was
introduced. A private refit path retains rank-deficient parent models only to
count their inner refits; the existing public refit contract is unchanged.

Scalar error/level samples and diagnostics have an overflow-safe 256 MiB
budget. Parent data and one inner refit are held at a time; inner voxel maps
are not accumulated. Calibration matches Section 28's type-7 squared-chord
inversion and directed cap projection. The generic C implementation has no
three-mode limit; a separate scalar oracle exercises rank four with six brain
features and four Y variables.

The CLI adds `-bootstrap_interval nested` and `-bootstrap_inner I` (default
199, minimum 2). A versioned, deterministically separated inner RNG stream is
derived from the outer seed; the outer ensemble is unchanged. The combined
explicit outer/inner mapping budget is 256 MiB. V2 replay files serialize both
levels and the inner seed/count, preserving destination identities and groups.
Loading regenerates and verifies all entries; corrupt, truncated, mismatched,
oversized and cross-method replay requests fail before outputs. Nested replay
requires a v2 file and the nested method; v1 behavior is preserved.

Output validity deliberately distinguishes different estimators:

- BSR/SD maps, `.bootstrap.1D` and `.bootstrap_draws.1D` retain their existing
  outer-ensemble definitions and validity rules. Inner-only failures do not
  change an outer-bootstrap ratio.
- For nested intervals, `.boot_y.1D` flags combine both levels. Its existing
  usable/requested columns count **outer** draws. Two appended columns report
  `calibrated_level` and `tail_unresolved`.
- `.bootstrap_inner.1D` reports inner valid counts/flags per observed mode and
  outer parent, plus all four refit-status counts. Status counts repeat across
  modes within a parent and must not be summed over modes. A failed parent has
  no usable observed-mode assignment: inner counts are zero and flags are 8,
  while all inner refits still contribute to status counts.
- A numerical failure gives NaN interval bounds, `valid=0`, numerical flag
  bits, and a NaN calibration level; its empirical tail is **not assessed**.
  For otherwise identified modes, an unattainable selected level remains
  infinity, with NaN bounds, `valid=0`, and `tail_unresolved=1`. JSON represents
  nonfinite levels as null and preserves the separate reason fields. There is
  no clipping, extrapolation, or fallback. Identified constant directions can
  retain valid zero-width regions.

The latter diagnostic convention is more explicit than the prototype's
intermediate levels for already-invalid modes. Tests compare numerical flags,
all final validity/bounds, every assessed level/cutoff, and status counts.
They do not treat meaningless intermediate levels of unidentified modes as
valid inferential quantities. The underlying failure rule is unchanged.

### Validation completed

Both local **macOS ARM64 Make (GCC) and CMake (Clang)** builds pass:

- Full 499-by-199 prototype parity for dataset zero in every original scenario,
  plus small/discrete cases. Comparison covers calibrated levels, cutoffs,
  coordinate bounds, numerical/tail validity and inner counts/statuses.
- Archived confirmation parity on **71 datasets per build**, selected from all
  six scenarios: fixed regular/end cases, every saved numerical-flag case,
  unresolved-tail cases and population/sample mode swaps. Each build evaluates
  35,429 outer and **7,050,371 inner refits** on exactly the prototype's maps.
  Both reports have the same selected cases and all comparisons pass. This is
  numerical parity validation, **not** a new coverage estimate or a rerun of
  all 12,000 confirmation datasets through the production executable.
- Independent rank-four/six-feature scalar nested oracle; forced constant X/Y,
  rank loss, partial ties at either level, and zero-width regions. A partial
  tie preserves the leading interval while invalidating the tied modes.
- Six-scenario CLI/prototype bounds, byte-identical v2 replay, Make/CMake
  agreement, preservation of excluded behavioral features, exact outer-BSR
  parity, and rejection of malformed/count/method/budget requests. Existing
  percentile and cone CLI tests pass with both builds. Held-out/split-half
  evaluation tests also pass in both builds, including combined nested,
  contrast, permutation and evaluation output families.
- All 10 CTest tests labeled `3dPLS` pass, including the expanded C unit test.
  Existing refit, 499-draw calibration, interval investigation, diagnosis and
  nested scalar oracles pass. The 800 production stress records are identical
  to the previous audit.
- Injected failures at every allocation in the nested unit fixture clean up
  correctly. Invalid inner indices, nonfinite input and memory/count overflow
  paths reject cleanly. AddressSanitizer/UndefinedBehaviorSanitizer run the C
  contracts successfully. Diff whitespace checks pass.

Extended reproducible commands are in `tests/pls_audit/test_nested_production.py`
(`--confirmation /tmp/pls-nested-cone-confirmation-v1 --report ...`) and
`test_nested_cli.py` (`--bin ... --compare-bin ...`). Make/CMake archived-case
reports are `/tmp/pls-nested-prod-archived-{make,cmake}.json`; remaining logs
use `/tmp/pls-nested-prod-*`. The audit manifest records these checks and source
hashes. No production coverage threshold or existing test tolerance was loosened.

### M6 handoff and remaining limits

The production nested-calibration work and its scoped validation are complete.
The evidence remains Section 28's frozen Gaussian confirmation plus the
production parity checks above. Point estimates below 95%, frequent unresolved
extra-mode tails, and conservative projected coordinate bounds remain visible;
passing the stated gate is not proof of exact nominal coverage for arbitrary
data, every fitted mode or across-mode inference.

M6 is **not complete**. Its remaining release work includes Linux validation
(not exercised on the current macOS host), durable main-suite test
registration, release/help/schema review, a reproducible benchmark and a pinned
public-data comparison. Future source work stays in `3dPLS.c`, `thd_pls.c/.h`
and the user's PLS tests/plan. Main-suite integration would additionally touch
`tests/scripts/test_3dPLS.py` and applicable test/build registration; broader
release/history files need their existing authorship/maintainer constraints
checked before editing. M7/M8 have not started.

## 30. M6 release checks started (2026-12-01)

The scoped M5 prerequisite in Section 29 is complete. M6 is **in progress,
not released**. This pass changed only `3dPLS.c`, this plan, and PLS audit
files. Existing unrelated working-tree changes were preserved. No numerical
algorithm, degeneracy rule, existing assertion or tolerance was changed.

### Completed release checks

- Rebuilt `3dPLS` and all four numerical/test adapters using the existing
  local macOS ARM64 Make and separate CMake configurations. Verified the
  explicit executable paths and recorded binary/source hashes and Python
  module versions. Make, CMake and packaging registration already exist;
  their shared files were inspected without modification.
- Added `release_checks.py`, a durable aggregate runner that preserves every
  failure, records each command/log and returns failure if any job fails.
  The final run passed **39/39 jobs**: both builds' C contracts, independent
  SVD/design oracles, behavioral/task/permutation/null CLI tests, grouped
  evaluation, percentile/cone bootstrap checks, nested production/prototype
  agreement and degeneracy checks, plus independent interval investigations
  and cross-build nested replay. The nested production checks use all six
  scenarios at 499 outer by 199 inner draws. This is numerical parity, not
  a rerun of the 12,000-dataset coverage confirmation.
- Reran the existing registered CTest label `3dPLS`: **10/10 passed**. This
  does not imply the unrelated whole-repository pytest/CTest suite is clean.
- Added `test_release_contract.py`: five synthetic cases check text column
  declarations, strict JSON, finite/no-statistic-intent maps, validity masks,
  and distinct numerical-failure versus unresolved-tail representations.
  It initially caught a real bug: nested `.boot_y.1D` had twelve fields but
  only ten names in its primary `# Columns:` declaration. The header now
  includes `calibrated_level tail_unresolved`; ordinary-method headers and
  all numerical values are unchanged. Both builds pass the new test.
- Fixed the nested help example's missing shell continuation and added
  explicit nested replay syntax. The new test checks both examples.
- Reviewed nested allocation bounds, per-parent cleanup, flags, outer-only
  moments and metadata encoding. Existing allocation-failure contracts ran
  in both builds. The PLS numerical loops remain serial (`fit_threads=1`);
  no new OpenMP scratch ownership is introduced. Prior sanitizer results
  remain in Section 29; sanitizers were not rerun for this text-only C change.
- `git diff --check` passed, including the pre-existing tracked changes.

The reproducible aggregate invocation is:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  /tmp/pls-m6-testenv/bin/python src/pmolfese/tests/pls_audit/release_checks.py \
  --make-bin src/3dPLS --make-adapters src/pmolfese/tests/bin \
  --cmake-bin build/macos-arm64/targets_built/3dPLS \
  --cmake-adapters build/macos-arm64/src/pmolfese/tests/bin \
  --out /tmp/pls-m6-release-audit-v2
```

Choose a fresh output directory when rerunning. Reports/logs are under
`/tmp/pls-m6-release-audit-v2/`; build logs are
`/tmp/pls-m6-release-{make,cmake}-build.log` and the final help/schema rebuild
logs are `/tmp/pls-m6-release-{make,cmake}-final-build.log`. CTest's log is
`/tmp/pls-m6-release-ctest.log`. The initial failing schema test is retained
at `/tmp/pls-m6-schema-before.log`.

### Reproducible synthetic benchmark

`benchmark_release.py` records end-to-end process wall time and per-child
peak RSS using `wait4`, with startup/I/O included and setup, oracle checks
and warm-up excluded. Seed 2026120111 creates 1,024 retained voxels, either
64 single-condition behavioral subjects with three Y columns or 32 task
subjects with three conditions (96 rows). There are three repetitions per
build for fit-only, 99-draw percentile and 39-by-39 nested bootstrap workloads:
**36 measured runs**, all passing output agreement. Both builds replay the
same saved mappings; order alternates between repetitions. The unchanged
existing fit oracles validate the reference fit before timing.

Local configurations: GCC 14.4.0 Make (`-O1`) and Homebrew Clang 23.1.5 CMake
(`-O3`); full flags, binary hashes, platform and thread settings are recorded
with the results. OMP/OpenBLAS/VECLIB thread settings are all one. CPU brand
lookup was unavailable under the sandbox; architecture is ARM64.

| Workload | Make median seconds / MiB peak RSS | CMake median seconds / MiB peak RSS |
| --- | ---: | ---: |
| Behavior fit | 0.097 / 11.48 | 0.088 / 6.92 |
| Behavior percentile, 99 | 0.197 / 12.22 | 0.172 / 7.70 |
| Behavior nested, 39 x 39 | 1.463 / 13.03 | 1.206 / 8.38 |
| Task fit | 0.094 / 11.67 | 0.088 / 7.06 |
| Task percentile, 99 | 0.128 / 12.69 | 0.114 / 7.94 |
| Task nested, 39 x 39 | 0.502 / 13.33 | 0.372 / 8.73 |

These are small-workload measurements, **not an optimization speedup claim,
whole-brain scaling estimate or interval calibration**. At the deliberately
small timing counts, all three behavioral nested intervals have unresolved
tails; both task intervals are defined. Those outcomes are retained in the
report, with no clipping, redraw or fixture replacement. Numerical flags are
zero in both nested fixtures. Full-count correctness is checked separately
above; coverage evidence remains Sections 28–29.

Artifacts: `/tmp/pls-m6-benchmark-v1/{protocol.json,report.json}` and
`/tmp/pls-m6-benchmark-build-info.json`. Reproduce with the benchmark script's
`--make-bin`, `--cmake-bin`, `--build-info` and a fresh `--out` directory;
the build-info JSON records the actual compiler versions and flags. Full
commands, all raw timings and min/max summaries are retained in the report.

### Outstanding at the end of this pass (updated by Section 31)

1. **Linux Make/CMake validation.** No Docker, Podman, Colima or Lima runtime
   is available on this macOS host. No Linux execution or build parity is
   claimed. Run the focused builds/aggregate audit on an available Linux host.
2. **Main-suite integration.** The new synthetic contract and aggregate
   runner are durable under the user's PLS tests, but integration into
   `tests/scripts/test_3dPLS.py` and shared registration remains open. Likely
   future files are that PLS test and `tests/CMakeLists.txt`; inspect the
   existing pytest fixtures before deciding whether any other file is needed.
3. **Pinned public-data comparison.** Record an accessible dataset release,
   preprocessing recipe, comparison implementation and estimator conventions.
   Synthetic oracle/prototype parity does not satisfy this item.
4. **Final release documentation/history and review.** Finish the broader
   help/interpretation review, add the maintainer's history entry in the
   appropriate authored history file, and review the complete release diff
   after the remaining checks. The focused schema/help review and synthetic
   benchmark above are complete, but are not a final release approval.

No shared registration, packaging, other authors' source, or unrelated tests
were edited in this pass. M7/M8 remain unstarted. The program version remains
M5f until the M6 release criteria are met.

## 31. M6 main-suite PLS integration (2026-12-01)

The user authorized the main-suite PLS test and its registration. This closes
Section 30's main-suite integration item. Edits are limited to the new
`tests/scripts/test_3dPLS.py`, the PLS block in `tests/CMakeLists.txt`, this plan
and the PLS audit manifest. No program source, existing numerical assertion,
tolerance, bootstrap count, degeneracy rule or reference output changed.

### Registered coverage

The new pytest entry point has nine individually reported synthetic contracts:
behavioral fits, task/fixed contrasts, permutation replay, null statistics,
percentile bootstrap, cone bootstrap, nested bootstrap, grouped evaluation,
and release schemas/undefined values. It invokes the existing audit scripts
unchanged in separate interpreters, preserving their independent oracles and
temporary NIfTI/table helpers without duplicating numerical checks. Per-case
logs record the executable, version, interpreter, command and audit output.
`AFNI_PLS_BIN` selects an explicit executable; otherwise it uses `3dPLS` on
PATH. An invalid explicit path fails rather than falling back. Inherited
`PYTHONOPTIMIZE` is removed from child environments so it cannot disable the
audits' assertions. OMP/OpenBLAS/VECLIB thread settings remain one.

CTest keeps all ten existing PLS registrations and adds four using the same
new entry point: `3dPLS:bootstrap-cone`, `3dPLS:nested`, `3dPLS:evaluation`,
and `3dPLS:release-schema`. They use `$<TARGET_FILE:3dPLS>` and carry the
`3dPLS;numeric;integration` labels. Direct execution uses `--bin` and `--case`
and does not require pytest or the broader AFNI fixture setup. NumPy and
SciPy remain audit dependencies. The long coverage studies remain under
`src/pmolfese/tests/pls_audit/` and are not run by these main-suite cases.

### Validation

- Focused Make and CMake builds of `3dPLS` and all four adapters succeeded;
  CMake regenerated its registration. No Make source/link rule needed changing
  because this adds Python tests, not a compiled target.
- **14/14 PLS CTest tests passed**, including all ten existing registrations.
- **9/9 pytest tests passed against Make and 9/9 against CMake**, with zero
  failures, errors or skips. Both runs loaded the normal, unchanged AFNI
  `conftest.py`. They used the existing Python 3.9 environment (pytest 8.4.2,
  NumPy 1.26.4, SciPy 1.13.1), separate `/tmp` output roots and the already
  fetched DataLad checkout required by the global harness. The PLS cases
  themselves use synthetic data and do not fetch or compare stored outputs.
- CTest used its configured Python 3.13/NumPy/SciPy environment. These checks
  therefore also exercise the entry point with both local test environments.
- Verified that an invalid explicit binary fails and that an executable
  returning success without producing PLS outputs still fails its audit.
- Black 20.8b1 and the existing autopep8 check passed for the new file;
  `git diff --check` passed. All source hashes recorded in Section 30's
  release manifest remain unchanged. No unrelated tests were edited.

Typical main-suite use from the repository root:

```sh
AFNI_PLS_BIN=/absolute/path/to/rebuilt/3dPLS \
  python -m pytest -v tests/scripts/test_3dPLS.py
ctest --test-dir build/macos-arm64 -L 3dPLS --output-on-failure
# Direct entry point, independent of the global pytest fixture setup:
python tests/scripts/test_3dPLS.py --bin /absolute/path/to/rebuilt/3dPLS \
  --case release-schema
```

Local logs are `/tmp/pls-m6-main-suite-{make,cmake}-build.log`,
`/tmp/pls-m6-main-suite-ctest.log` and
`/tmp/pls-m6-main-suite-pytest-{make,cmake}.log`. Pytest XML and per-case logs
are under `/tmp/pls-m6-main-suite-pytest-{make,cmake}/`. The manifest records
the exact local commands, binary hashes and results. The unrelated
whole-repository suite and long coverage confirmation were not rerun.

### Still outstanding for M6

1. Linux Make/CMake validation; no Linux runtime is available on this host.
2. An accessible public-data comparison with a pinned dataset release,
   preprocessing recipe and comparator/estimator conventions.
3. Final help/interpretation documentation, maintainer history entry and
   review of the complete release diff after the remaining checks.

M6 remains in progress. The scoped M5 calibration, focused macOS audit,
synthetic benchmark and main-suite integration are complete. M7/M8 have not
started, and the program version remains M5f.

## 32. Shared-representation PLS group comparisons (refocused 2026-12-08)

**Status: design/research proposal; no new option is implemented or calibrated.**
The user selected the scientific target: learn a shared PLS representation,
then test whether the brain–behavior relationship expressed in that
representation differs between groups. This replaces the earlier GC proposal
centered on group mean responses and raw voxelwise association differences.
Those tests are no longer GC deliverables. The earlier proposed `-mode group`,
`-compare_group`, `-compare_interaction` and `-compare_association` syntax is
withdrawn; none was implemented. Existing task contrasts remain unchanged.

The current behavioral fit stacks group/condition cross-block matrices and has
group-specific behavioral weights and scaling. Its global permutation p-value
tests X–Y pairing, not equality of associations between groups. It cannot simply
be relabeled as the new shared-representation comparison. Significance in one
group but not another, differences between separately fitted LV1s, or overlap
of existing bootstrap intervals do not answer the new question.

### 32.1 Scientific target and first supported scope

**Question:** for the same learned brain pattern and the same learned behavioral
composite, is their within-group correlation different between patients and
controls? PLS learns the two projections; the comparison tests their relationship
in independent evaluation subjects. It does not test mean activation, mean
brain scores, group classification, or equality of spatial loading maps.

Recommended first scope:

- Behavioral PLSC, whole-mask volumes, two independent groups, one condition,
  one or several prespecified behavioral variables, and one isolated leading
  latent pair (`K=1`). One behavior is a useful reference case, not a requirement.
- A separate discovery cohort or one prespecified subject-level discovery /
  evaluation split. Both groups occur in discovery and evaluation. The split
  is fixed before inspecting X/Y or testing alternative splits.
- No nuisance adjustment, missing conditions, imputation, related/matched
  subjects or site/family clustering in the initial inferential contract.
  Those require separately specified adjusted targets and independent units.
- Unequal group sizes and unequal distributions are development requirements;
  the supported sample sizes/moment regime are determined before confirmation.
- Complete repeated conditions and multiple named group contrasts follow in
  GC3 using the joint-subject construction below. Multiple LVs, covariance or
  slope comparisons, and group-specific pattern/subspace tests remain deferred.

Let `A` denote the entire frozen discovery artifact: mask/feature order,
transforms, condition/behavior order, shared weights, rank/gap diagnostics,
chosen component, and selection rules. For a new subject in group `g`, condition
`c`, let `t` be the projected brain score and `u` the behavioral score. Define

```text
rho[g,c | A] = Corr(t, u | group=g, condition=c, frozen artifact A)
delta[h,c | A] = sum_g a[h,g] * rho[g,c | A]
H0[h | A]: delta[h,c | A] = 0 for every prespecified condition c in test h
```

The first contrast is `a[patients]=+1, a[controls]=-1`. The effect is a difference
in Pearson correlations, reported on the raw correlation scale. This is not
slope equality, covariance equality, or equality of every original voxel–behavior
correlation. A nonsignificant result is not evidence of equivalence; a formal
negligible-difference claim would require an equivalence margin/test.

The inferential target is **conditional on the learned artifact**. It describes
these frozen scores in new subjects from the evaluation populations; it is not
inference for unique population-optimal PLS weights or the average result of
rerunning the learning algorithm. Discovery uncertainty affects which question
is learned and its power/stability. It is not added to a conditional test's SE.
To address a population-optimal or repeated-learning target later, define that
new target and propagate training uncertainty with its own validation.

Worked interpretation: discovery learns a shared hippocampal/frontal pattern
and a Memory/Accuracy composite. Evaluation correlations of .60 in controls and
.20 in patients yield `delta=-.40`. Test that difference directly; testing each
correlation against zero is a different hypothesis. The numbers illustrate
reporting only and make no significance claim without the data and uncertainty.

### 32.2 Learning a genuinely shared representation

**Proposed research baseline: group-balanced, within-cell centered covariance
PLS with common feature scales.** This is a new explicit fitting contract, not
an alias for the existing cell-standardized/stacked behavioral fit.

For discovery matrices `X[g,c]` of shape `nD[g] x p` and `Y[g,c]` of shape
`nD[g] x q`, estimate cell means and unbiased sample covariance blocks. Define
common diagonal scales for each condition using equal group weights:

```text
SX[c,v]^2 = (1/G) * sum_g Var_D(X[g,c,v])
SY[c,j]^2 = (1/G) * sum_g Var_D(Y[g,c,j])
B[g,c] = diag(SY[c])^-1 * Cov_D(Y[g,c], X[g,c]) * diag(SX[c])^-1
Bbar[c] = (1/G) * sum_g B[g,c]                    # q x p
R = vertical_stack_c(Bbar[c] / sqrt(C))           # (C*q) x p
R = U diag(s) V'
```

`C` is the number of conditions. Equal
weights give groups and conditions equal design importance regardless of sample
size; do not substitute row pooling. Within-cell centering excludes correlations
created solely by between-group mean offsets. Common scales make the same raw
linear combination apply in both groups. Individual `B[g,c]` entries are
common-scale covariances, not necessarily within-cell Pearson correlations.
The fitting criterion and the evaluation correlation are different quantities.

For the first component, `v=V[:,1]` is shared across groups/conditions and
`u_c=U[condition c's q rows,1]` is shared across groups within condition. Store
training group-balanced mean offsets `mx[c]=(1/G)sum_g mean_D(X[g,c])` and the
analogous `my[c]`. Freeze projection for every evaluation subject as

```text
t[i,c] = ((X[i,c] - mx[c]) / SX[c]) dot v
u[i,c] = ((Y[i,c] - my[c]) / SY[c]) dot u_c
```

The projection does not require an evaluation group label. Sample centering of
the resulting scalar scores when calculating a within-group correlation is
part of estimating that correlation, not refitting the representation. Do not
restandardize voxel/behavior columns separately by evaluation group: that would
change the raw projections and therefore the compared quantities. Report raw
projection coefficients `v/SX[c]` and `u_c/SY[c]`, as well as standardized weights.
Group differences in score means may be displayed descriptively, without a
new inferential claim. For several conditions the behavioral composite can
vary by condition; cross-condition differences then need that interpretation.

**Analytic worked example (population reference, not a simulated result).**
Take one condition, two brain features and two behaviors, with zero means and
identity within-block covariance in each group. Let `v=(.8,.6)` and
`u=(.6,.8)` be unit vectors, and set `Cov_g(Y,X)=rho_g*u*v'`, where
`rho_controls=.6` and `rho_patients=.2`. These define valid Gaussian joint
covariances because their cross-block singular values are less than one.
All common scales are one. The group-balanced cross-block matrix is

```text
R = .4 * u * v' = [ .192  .144 ]
                  [ .256  .192 ]
leading singular value = .4; brain weights = v; behavior weights = u
t = .8*X1 + .6*X2; behavioral score = .6*Y1 + .8*Y2
Var_g(t) = Var_g(behavioral score) = 1
Corr_controls(t, behavioral score) = .6
Corr_patients(t, behavioral score) = .2; delta = -.4
```

Here both composites genuinely combine variables, and PLS supplies their common
weights. Changing the patient correlation to .6 gives a nonzero-association
null. Changing it to -.6 cancels R and exposes the shared learner's sensitivity
limit. Finite-sample discovery will estimate different weights: simulations must
use the actual learned weights to compute the true conditional effect rather
than assuming that the population value -.4 remains the target of every fit.

Implementation details to freeze during GC0/GC1:

- The analysis mask is prespecified. Training-only eligibility removes X
  features with zero common discovery variance in any required condition;
  nonfinite discovery inputs and zero common Y variance are errors. Do not use
  evaluation data to choose the mask, remove voxels or choose behaviors.
- Reject rank zero, a non-isolated selected singular mode, or a zero behavioral
  block `u_c` for a required condition. Freeze numerical rank/gap/near-zero
  policies before confirmation. A numerical gap check is not proof of sampling
  stability. Do not pick a different LV after observing evaluation results.
- Use one deterministic joint sign convention on U and V. Their simultaneous
  sign reversal leaves score correlations unchanged. Discovery-only stability
  diagnostics may supplement maps but must not become an unrecorded filter.
- `K=1` is prespecified for the first release. Any tuning or stability-based
  selection is entirely inside discovery and part of A. No evaluation-driven
  choice of LV, mask, scale, contrast, or split. Discovery includes no objective
  that maximizes the group difference.
- Averaging cross-block matrices can cancel equal-and-opposite associations;
  a common strong relation can also obscure weaker group-specific directions.
  Report these as sensitivity limits and include cancellation/orthogonal-effect
  stress tests. Do not silently replace the fit by an SVD of the group-difference
  matrix. Alternative shared-subspace learners need separately named contracts.

A serialized discovery artifact must contain its own axes/transforms and
provenance; existing `.json` fit output is not assumed to be a portable model.
External artifacts need the same strict schema and compatible units, geometry,
behavior definitions and training provenance. Detect overlapping subject IDs;
require a declaration of independent discovery/evaluation cohorts because IDs
alone cannot detect renamed participants or relatives. Freeze explicit subject
roles, including all conditions, before running the analysis. Do not choose a
convenient split percentage or minimum n silently; show counts at design review.

### 32.3 Evaluation, independence and scope of conclusions

All feature selection, centering/scaling for projection, SVD, rank decisions,
and any tuning use discovery subjects only. A subject's complete profile stays
in one role. The initial implementation accepts explicit roles or an external
frozen artifact, not repeated split searching. No shared full-data preprocessing
that learns parameters from evaluation subjects is allowed in the confirmatory
path; preprocessing provenance must disclose upstream leakage outside the tool.

Evaluate fixed scores separately within each group/condition. Report sample
sizes, each group's `r`, signed `delta`, its SE/validity, and the comparison test.
The reference null permits a nonzero common correlation. It also permits group
mean offsets and unequal distributions consistent with equal score correlation.
In particular, equal original X–Y cross-covariances do NOT alone imply equal
projected score correlations: the projected X and Y variances matter too.

The first method does not concatenate out-of-fold scores from different fitted
PLS bases. Cross-fitting is deferred: different folds define different weights,
signs and scales, and overlapping training sets induce dependence. Neither
naively pooling their scores nor averaging fold p-values has the proposed
conditional-test interpretation. A later cross-fit method needs its own target,
alignment/aggregation rule, dependence treatment and confirmation study.

A full-data refit for visualization, if ever offered, must be a separate
explicitly descriptive artifact. Its maps/scores cannot inherit the held-out
p-value. For the initial implementation, report the actual discovery maps used
for evaluation so the inferential result and displayed representation agree.
No BSR or LV uncertainty result from the current program automatically becomes
a group-difference test or interval.

### 32.4 Candidate null test, multiplicity and uncertainty

**Research priority: studentized subject-level multiplier inference on frozen
scores.** This tests equality of score correlations under specified moments and
sample sizes, without asserting exchangeability of group distributions. It is
an asymptotic candidate to derive and calibrate, not a validated production test.
Conditional on A, inference operates on a small fixed number of score endpoints;
high voxel dimension affects discovery stability and power but does not create
p separately tested score coordinates. Growth in conditions/LVs would require
additional theory/calibration rather than automatic high-dimensional claims.

For endpoint `c` in group `g`, use evaluation scores standardized with empirical
means and variances defined with divisor `n_g`. Let `z_t,z_u` denote these
standardized scores and `r_gc=mean(z_t*z_u)`. The correlation influence function
candidate, including estimation of both variances, is

```text
phi[i,g,c] = z_t[i,g,c]*z_u[i,g,c]
             - (r[g,c]/2) * (z_t[i,g,c]^2 + z_u[i,g,c]^2)
psi[i,g,c] = phi[i,g,c] - mean_i(phi[i,g,c])
SE[h,c]^2 = sum_g a[h,g]^2 * sum_i psi[i,g,c]^2 / (n_g*(n_g-1))
delta_star[b,h,c] = sum_g a[h,g] * sum_i xi[b,g,i]*psi[i,g,c]
                    / sqrt(n_g*(n_g-1))
T[h] = max_c abs(delta[h,c] / SE[h,c])
T_star[b,h] = max_c abs(delta_star[b,h,c] / SE[h,c])
```

Start development with independent Rademacher multipliers `xi=+1/-1` with equal
probability, fixed observed studentization, and the finite-sample variance
factor shown. The same subject multiplier is shared across all of that subject's
conditions and all named hypotheses. Different independent subjects get
independent multipliers. The null replicates are centered at zero, not at the
observed group difference. These formulas and finite-sample choices must pass
independent analytic/perturbation/parity checks before being frozen; covariance
and slope influence functions cannot be substituted for correlation.

For `K=1,C=1`, this is a two-sided standardized correlation-difference test.
For a declared condition family, the maximum statistic supplies one omnibus
p-value per named group contrast; it does not supply per-condition p-values.
If later offered, prespecified condition-specific tests must join the declared
multiplicity family. No voxelwise or latent-subspace significance is implied.

Use conservative `>=` ties and `(1 + exceedances)/(B + 1)` for the Monte Carlo
candidate; record B, tail counts, seed and Monte Carlo uncertainty. The plus-one
formula does not make multiplier inference finite-sample exact. Start calibration
with B=9,999; freeze B or its supported range and tolerances before confirmation.
Apply Holm adjustment across every named comparison requested in a run. Shared
multipliers retain dependence but do not alone justify a max-T correction
across hypotheses under partial nulls. Separate runs/splits are not one corrected
family. First production scope can expose only the single two-group comparison;
GC3 must validate multi-contrast FWER before enabling the generalized syntax.

**Narrow exact reference:** with A fixed independently, whole paired score
profiles can be reassigned between groups if their joint distributions are
exchangeable (or the design justifies the randomization). Preserve group sizes
and X/Y pairing; recompute group correlations and SEs for each assignment.
Never shuffle Y against X to test equal nonzero associations. Enumerate all
unique assignments for tiny designs, including the observed assignment once,
and count ties conservatively. This route is an exact reference under its
stronger null, not the robust method's calibration substitute. Equal correlations
alone do not justify it. Initially retain it as a research oracle rather than
adding a second production method without independent evidence.

**Degeneracy:** zero score variance, perfect correlation with zero influence
variance, zero contrast SE, nonfinite arithmetic, insufficient independent
subjects, incompatible artifact and failed learning have distinct reasons.
No epsilon SE, clipped correlation, dropped coordinate or redraw-until-valid.
If any required endpoint/draw is undefined, its comparison has no p-value;
retain diagnostics. Invalid hypotheses remain in the declared Holm family
(using p=1 internally only for bookkeeping, never reporting a valid p=1).
Freeze roundoff versus genuine-boundary policies and test extreme magnitudes.

**Intervals are a separate GC4 deliverable.** Report point estimates and SEs
first; do not automatically turn the asymptotic SE into an advertised interval.
Research conditional-on-A pointwise and simultaneous intervals using joint
within-group subject resampling or validated multiplier inversion. Hold A fixed,
retain the same coordinate/failure policy, and explicitly test coverage, width
and boundary behavior. Refitting discovery changes the uncertainty target and
is not part of these intervals. Existing nested U intervals do not apply.

### 32.5 Proposed user workflow and output contract

The following illustrates a proposed interface only. All new options and the
artifact format need a parser/schema review before implementation:

```sh
# Discovery subjects only; common image/mask/table options omitted.
-method pls -mode behavior -behav Memory,Accuracy \
  -shared_fit balanced_within_covariance -shared_components 1 \
  -shared_save discovery_model.json

# Independent evaluation subjects only; load weights and transforms unchanged.
-shared_load discovery_model.json \
  -compare_relationship patients_vs_controls 'SYM: +patients -controls' \
  -compare_test multiplier -compare_draws 9999 -compare_seed 42 \
  -compare_save subject_multipliers.txt
```

The proposed `shared_fit` name deliberately distinguishes the new training
criterion from existing `-normalization correlation|covariance` semantics.
Model loading fixes behavior order, mask/geometry and transforms; conflicting
fit/normalization options are errors. Require an explicit method for inference;
loading/projecting alone is descriptive. A later combined fit/evaluate command
may accept a subject-role manifest, with identical isolation and output. Do not
reuse old permutation/within-group bootstrap indices for new null multipliers.
Reject simultaneous legacy `-permute_test` or unsupported mean/group modes.

Before calculation, a design-only report must expose discovery/evaluation
counts and disjoint identities, input/behavior/condition order, the learning
criterion, model identity, chosen component, group coefficients, endpoint
family, inferential target and unsupported-design errors. Contrast expressions
retain the familiar `SYM:` grammar; finite nonzero zero-sum coefficients,
unique names and unambiguous known labels are required. Do not unit-normalize
user coefficients. Scaling a contrast scales delta/SE; reversing it reverses
delta, leaving its two-sided p-value unchanged.

Candidate artifacts (exact schema/version to freeze in GC0):

- `.shared.json` plus referenced weight maps/tables: complete portable model,
  coordinate conventions, masks, transforms, axes, training roles/counts,
  selection and gap diagnostics, version and integrity/provenance metadata.
- `.shared_scores.1D`: subject/group/condition/role, brain and behavior scores,
  artifact identity and validity. Discovery/evaluation rows remain distinguishable.
- `.relationship.1D`: per-group r/n, signed contrast delta/SE, omnibus statistic,
  raw and Holm p-values, endpoint/family IDs, method and failure reasons.
- `.relationship.json`: matching structured design/results, conditional-target
  statement, Monte Carlo details and unsupported/invalid diagnostics.
- Versioned multiplier replay: subject IDs/order, group/condition mappings,
  artifact/endpoint identity, multiplier law/values, seed/count and method.
  Validate finite allowed draws and exact agreement of axes before replay.

Unavailable numbers use JSON null, text NaN with explicit validity, and finite
map storage with companion validity masks where applicable. Weight maps are
not significance maps and receive no unjustified statistic codes. Preserve all
existing PLSC/PLSR output names, semantics, numerical thresholds and metadata.

### 32.6 Validation and prospective acceptance gates

**A. Deterministic construction and estimator references.** Build a small
hand-computable discovery/evaluation fixture (two groups, several voxels, two
behaviors), with independently derived means/scales/cross-block matrix, thin
SVD, raw projection coefficients, held-out scores, correlations and contrasts.
Use independent scalar and vectorized references, not wrappers around C or each
other. Match nondegenerate SVDs after joint signs; verify reconstruction and
subspaces for tied fixtures rather than asserting unique tied vectors. Test:

- Row/subject order invariance, group relabeling with coefficient remapping,
  feature/behavior reorder with matching axes, and contrast sign/scale rules.
- Common positive feature-unit rescaling with a corresponding model refit;
  known fixed-model projection calculations; geometry and selected sub-bricks.
- Equal-group weighting versus an intentionally unequal row-pooled reference;
  mean-offset examples with zero within-group association to expose pooling
  artifacts; opposite-sign cancellation and training rank/gap boundaries.
- The analytic population score correlation for fixed raw weights `w_x,w_y`:
  `rho = w_x' Sigma_XY w_y / sqrt((w_x' Sigma_XX w_x)*(w_y' Sigma_YY w_y))`.
  Distinguish equal covariance, equal correlation and equal regression slope.
- Influence-function derivation using the delta method and independent
  finite-weight perturbations of empirical distributions; known bivariate
  Gaussian asymptotic variance `(1-rho^2)^2/n` as a check, not a nonnormal SE.
- Explicit identical multipliers against scalar/vectorized references;
  within-subject repeated-condition covariance, ties/tails, Holm bookkeeping,
  failure propagation, zero/extreme scales, replay and all rejection paths.

**B. Leakage and selection tests.** Mutating evaluation X/Y must leave the saved
model, scales, mask, selected component and discovery diagnostics byte-identical.
Permuting evaluation group labels must not alter projected scores. All rows of
a subject stay together; overlaps/duplicate role assignments fail. Fail closed
on missing/misordered/incompatible artifact fields. Include negative controls
that intentionally fit/select on evaluation data or try many splits, to show
what the protected path prevents; never include those as supported procedures.
No relabeling of descriptive full-data results as held-out inference is allowed.

**C. Exact references and conditional calibration.** Enumerate tiny eligible
label assignments independently, verifying statistics, identity/tie counts and
p-values. Test robust inference separately with a fixed artifact and known score
distributions. Freeze a scenario manifest with actual numerical parameters,
seeds, replication counts, B, thresholds and endpoint families before running
confirmation. The following is the development grid, not a completed manifest:

| Axis | Required development coverage |
| --- | --- |
| Associations | Equal zero and equal nonzero correlations (e.g. 0, .3, .7); signed alternatives, reversed associations and correlations near the boundary. |
| Sample sizes | Evaluation smaller-group n=20, 40, 80, 160 with 1:1, 1:2 and 1:4 ratios. Small-n failures may restrict support only before fresh confirmation. |
| Distributions | Gaussian, skewed and heavy-tailed score pairs with the required finite fourth moments; t with df=5 and 8 as stress/development cases. Infinite-fourth-moment examples are explicitly outside the proposed regular assumptions. |
| Nuisance differences | Large mean offsets, unequal score variances and distributional shapes at equal score correlation; dependence within each paired score must be preserved. |
| Families | C=1 first; then C=2/4 repeated conditions, correlated endpoints, three-group/all-pairwise contrasts and partial-null mixtures for GC3. |
| Failures | Constant/near-constant scores, perfect correlations, zero influence SE, nonfinite inputs, invalid draws, learning rank loss/ties, canceled common signal and incompatible models. |

In a fixed-artifact study, construct paired score laws with known correlations
and unequal marginals; provide an analytic construction or independent numerical
verification of their true targets. A scenario labeled null must satisfy the
*score-correlation* null, not merely equality of a latent parameter or of raw
X–Y covariance. Do not discard simulations whose fitted model is inconvenient.

**D. End-to-end learning plus evaluation.** Repeat independently generated
discovery/evaluation samples, fitting A anew each time, with known joint X/Y
models. Vary p below/near/above discovery n (including thousands of features),
q=1/3/10, discovery n=40/80/160 per group, group imbalance, signal rank/gaps,
voxel correlation and planted shared versus orthogonal group-specific effects.
Record actual projected population correlations using the covariance formula
above for each A. For size studies, use constructions proving H0[A] for every
eligible learned A (e.g. common standardized joint covariance with group-specific
block-wide scales/offsets), or independently justified conditional constructions.
Equal raw cross-block matrices with unequal within-block covariance need not be
null after projection. Never classify replicates as null by noisy estimated r.

Measure discovery failure/stability, conditional type-I error, unconditional
rejection, evaluation failure, effect bias and power separately. Cancellation
and effects outside the learned representation quantify sensitivity limits;
a lack of power there does not establish population equality. Include strong
shared-signal positive controls as well as weak/noisy discovery. A fixed-model
calibration alone cannot validate the full split/selection implementation.
For repeated conditions, every simulation/resample preserves subject profiles.

**E. Frozen confirmation gates.** Retain the earlier proposal's stringent
new-family gates; no existing M4/M5 threshold is changed:

- Separate development and untouched confirmation seeds. At least 10,000
  independent datasets per regular null scenario, increasing that count
  prospectively if needed for the number of endpoints and interval precision.
- At alpha .01/.05/.10, require family-adjusted one-sided 99% Clopper–Pearson
  upper bounds for type-I error/FWER no larger than alpha+.005/.01/.015.
  Predeclare the full scenario/alpha/endpoint count and use Bonferroni allocation
  of the .01 confidence error budget. Flag lower bounds above alpha; report
  bounds and conservatism as well as pass/fail.
- Evaluate rejection among defined comparisons and unconditional rejection;
  separately require at most 1% undefined analyses in the regular family,
  counting discovery failures. Use a prospective simultaneous upper-bound gate
  for this rate as well. Degenerate fixtures have exact expected failure rules.
- Predeclare power alternatives/positive controls and numeric acceptance levels
  before confirmation (recommended strong-control power lower bound >=.80,
  with the same prespecified confidence accounting). Examine ordered effect/n
  power trends with Monte Carlo uncertainty; do not demand noisy pointwise
  monotonicity. Report low power and effect bias, not only false positives.
- Freeze method, finite-sample factors, B, moment/sample-size scope, gap/rank
  rules, tolerances, families and source versions. A failed gate triggers
  diagnosis and fresh confirmation after a justified change, never relaxed
  tolerances, dropped failing scenarios or a renamed successful smoke test.
- GC4 intervals need separate nominal coverage, width and undefined gates,
  specifying pointwise versus simultaneous families before confirmation.

**F. Production parity and release.** Only after a method passes research
confirmation, compare C against both independent references with identical
models/data/draws, including every invalidity case. Validate Make and CMake on
macOS and Linux; test allocations, sanitizers, model round trips, serialization
precision, short writes and metadata. Reuse existing main-suite fixtures and
small synthetic cases; register extended research scripts separately. Run
existing PLSC/PLSR regressions and shared-helper consumers without weakened
assertions. Benchmark equivalent inputs with fixed compiler/thread settings,
including discovery feature dimension and evaluation/draw costs. A pinned
public-data illustration must use independent roles and matched reference
calculations; it supplements, rather than replaces, null/coverage calibration.

### 32.7 Milestones, remaining decisions and subsequent queue

The user has selected the shared-representation scientific objective. The
specific learner, conditional test and interface above are recommended research
contracts, not completed evidence. GC0 should produce a decision record, worked
fixture and executable versioned development/confirmation protocol. Open items
before freezing are: required covariates/dependence in the intended application;
external discovery versus explicit internal split/counts; common-scale learner
acceptance; numerical gap/near-zero rules; supported sample sizes; and final
schema/power scenario parameters. Do not invent dataset properties to close them.

| Milestone | Refocused deliverable | Completion gate |
| --- | --- | --- |
| GC0 | Shared learner, frozen-score correlation target, role isolation and protocol | Worked design, exact contracts, interface/schema and prospective validation manifest reviewed/frozen. |
| GC1 | Independent shared-fit and correlation-difference research | Deterministic references, influence derivation, leakage controls, fixed-artifact and end-to-end confirmation pass for K=1/C=1/two groups. |
| GC2 | First production shared-representation group comparison | Fit/save/load/project plus robust comparison and diagnostics; reference parity, regressions and both build systems. M6 release checks remain prerequisites for release, not for current research planning. |
| GC3 | Complete repeated conditions and multiple group contrasts | Joint-subject endpoint inference, partial-null/Holm FWER and condition/composite interpretation independently confirmed before enabling. |
| GC4 | Conditional effect intervals and release | Separate coverage/width/undefined confirmation, documentation/history, public-data illustration and cross-platform release review. |

Expected implementation work stays in `3dPLS.c`, `thd_pls.c/.h`, the PLS tests
and audit manifest, and applicable build/test registrations. Reuse the design,
SVD, rank/gap and projection infrastructure where contracts match. The current
`THD_pls_behavior_fit` and `THD_pls_project` use group-specific cell transforms
and U blocks; a common-model contract requires an explicit adapter/new API,
not passing differently interpreted arrays through the old API. Current
`THD_pls_score_correlation` is an estimation helper, not a group test. Audit
`thd_permute` for RNG/replay support; old within-group permutation rows do not
implement these nulls. Preserve existing API ownership and behavior, and update
both build systems if actual new compiled files are added.

The subsequent extension queue remains:

1. **GC0–GC4:** shared-representation brain–behavior relationship comparisons.
2. **M11 plus trial-level M12:** distinguish continuous series from trial beta
   images; define subject/run/trial/stimulus units, lags/censoring, temporal
   dependence, beta uncertainty, held-out units and nulls. Their relative
   implementation order remains open; unrelated M12 QC/interoperability is
   not automatically promoted.
3. **M10:** ROI summaries versus patterns, surface correspondence/area weighting,
   searchlight neighborhoods/boundaries, local statistics and spatial correction.

M6 still requires Linux Make/CMake validation, a pinned public-data comparison
and final documentation/history/release review. This refocus does not close it.
Mean-response comparisons, slope/covariance targets, spatial-pattern equality,
multiple-LV/subspace inference, cross-fitting and nuisance/dependence models are
separate future proposals, not hidden additions to the first GC release.

Methodological grounding: [Krishnan et al., 2011](https://doi.org/10.1016/j.neuroimage.2010.07.034)
for PLS brain/behavior scores; [Kriegeskorte et al., 2009](https://doi.org/10.1038/nn.2303)
for selection/inference independence; [Chung and Romano, 2013](https://arxiv.org/abs/1304.5939)
for the distinction between distributional exchangeability and parameter-null
inference. These sources motivate the design, not validate the particular
common-scale learner/multiplier procedure proposed here. The correlation
influence function and finite-sample method require the independent derivation
and confirmation described above.

Planning validation: reviewed the current design/fit/projection/evaluation
contracts in `thd_pls.h/.c`, resampling declarations, main test setup, and the
methodological sources. This change adds no code, supported options or claimed
calibration results. Validation is limited to documentation consistency, the
analytic example and `git diff --check`; no numerical executable tests or
confirmation simulations were run for this planning-only update.

## 33. M7 shared PLS-regression front end (2026-12-01)

The user explicitly authorized M7 before the remaining M6 release checks close.
This implements the M7 estimator/output/evaluation scope; it does not turn the
uncompleted Linux/public-data/release-review gates into completed work.

### Estimator and output contract

- `-method plsr -mode behavior -behav Y1,Y2` fits the existing
  `THD_regression` PLS1/PLS2 NIPALS estimator. There is no second NIPALS
  implementation. All input rows are pooled, with training-only X/Y centering
  and no SD scaling. All masked columns are retained, including constants.
  The complete subject-by-condition table contract still applies. Group and
  Condition define paired resampling profiles, not separate group fits or
  formal group effects.
- `-pls_components K` (default 2) controls the descriptive full-data fit and
  fixed-count CV. `-reg_tol` and `-reg_max_iter` use the existing shared solver
  contract. Effective components clip to the design capacity and covariance
  exhaustion; solver nonconvergence fails explicitly.
- Opt-in `THD_regression_enable_pls_state` / `THD_regression_get_pls_state`
  expose borrowed component-major weights, X loadings, rotations, scores,
  response loadings and explained response SS with active fit dimensions.
  Existing callers allocate no extra component storage. Failed fits invalidate
  the view; refits/free end its lifetime. Capture leaves coefficients and
  intercepts bit-identical to an uncaptured fit in the C contract test.
- Separate `.plsr_*` maps/tables and `.plsr.json` report coefficients and
  intercepts in input units, component state, fitted and held-out predictions,
  requested/effective counts, solver settings, input/subject/voxel/response
  identities and command provenance. Maps preserve spatial geometry/history
  and have no statistical distribution intent.
- Joint-response VIP uses unit predictor weights and
  `VIP_j = sqrt(p * sum_h SSY_h*w_jh^2 / sum_h SSY_h)`, where
  `SSY_h = ||t_h||^2 * sum_y Q_yh^2`. Responses are weighted by their unscaled
  explained SS; changing response units can change the joint fit and VIP.
  Zero explained SS produces JSON null / zero map with validity zero.
  Intercept-only fits export no invented component maps. Individual weak/tied
  directions need not be unique; no component confidence claim is made.

### Grouped selection and uncertainty

`-cv_fold COLUMN` keeps every subject's rows together. With
`-pls_components_grid K,...`, the existing `THD_mvpa` nested engine evaluates
candidates only within each outer training set. `-inner_cv_fold COLUMN` supplies
subject-consistent inner groups; otherwise inner CV leaves each training subject
out. The shared loss is response-averaged, pooled normalized MSE; ties take the
first candidate. Training means are refit within each split. Outer test values
do not select a full-data model: that descriptive fit always uses the explicit
fixed `-pls_components` count. In-sample predictions are labeled accordingly.

Optional bootstrap generation/export/replay reuses the existing within-group,
whole-subject paired mappings at fixed K. Streaming coefficient/intercept means
and sample SDs give **descriptive SEs only**. No confidence intervals, normal
approximation, BSR, p-value or tuning-uncertainty claim is made. Coefficients are
in original feature coordinates and therefore need no component sign matching.
If any draw changes the observed effective component count, **all** coefficient
and intercept SEs are undefined: text NaN, zero maps and validity zero. No draw
is discarded/replaced. Per-draw counts and the total mismatch count remain
visible; zero SE is valid and solver failure aborts. This conservative rule does
not claim that equal counts establish well-identified component directions.
PLSC normalization/rank, contrasts, permutations, split-half and bootstrap
interval/alignment options are rejected explicitly for PLSR.

### Validation and boundaries

The new audit is `src/pmolfese/tests/pls_audit/test_plsr.py`; the main pytest
entry is `test_pls_regression`, and CTest registers
`3dPLS:regression-shared-oracle`. External comparisons are mandatory when that
audit is invoked with `--external`; routine CTest does not require scikit-learn.
The allocation-injection test is registered in both build systems.

Both macOS ARM64 Make (GCC) and CMake (Clang) builds passed. Results:

- 48/48 registered PLS/MVPA CTests, followed by 16/16 focused PLS CTests.
- 10/10 synthetic main-suite PLS pytest cases on each build. This run uses
  `--noconftest`; it does not repeat the global DataLad harness validation from
  Section 31 or the whole-repository pytest suite.
- 39/39 unchanged PLSC audit jobs across both builds, including nested
  production/reference parity and cross-build replay.
- New independent/external PLSR audit passes on both builds; regression unit
  contracts and allocation-injection checks pass, including ASan/UBSan.
- Existing MVPA regression audit passes before/after the change. CMake surface
  regression and searchlight tests pass; the Make surface-regression audit and
  standalone beta pipeline also pass. The beta pipeline uses rebuilt MVPA with
  existing unmodified Picard/XmatMaker/XmatTool/RSA companion executables;
  it is not a fresh Picard build validation.

The temporary environment uses Python 3.15.2, NumPy 2.5.5, SciPy 1.18.1,
scikit-learn 1.9.1 and pytest 9.2.0. The external estimator is
`PLSRegression(scale=False, max_iter=50000, tol=1e-24)`, matching AFNI's
`-reg_tol 1e-12` weight-vector change via sklearn's squared-change criterion.

Validation records and commands are stored in `manifest.json` under
`m7_plsr_v1`. Tests cover independent SVD-deflation and scikit-learn PLS1/PLS2
references, direct 3dMVPA fitted coefficient/intercept equivalence through
held-out affine-basis probes, shared/independent nested selection and prediction,
held-out response perturbations, paired-subject split checks, exact bootstrap
index replay, rank-loss invalidity, constant data, wide/rank-deficient fits,
map geometry/intent and overwrite rejection. C unit tests exercise component
reconstruction, ownership, refit strides, exact uncaptured-fit equivalence and
failed-fit invalidation. Allocation injection and address/undefined-behavior
sanitizers exercise all four added allocations and recovery. Existing numerical
thresholds and coverage gates are unchanged.

M7 does not add group-difference inference (Section 32), CCA (M8), surface/
searchlight PLSR (M10), or continuous time-series processing (M11). The existing
3dMVPA workflows remain the broader predictive interface. M6 still needs Linux
Make/CMake validation, the pinned public-data comparison, and final release
history/documentation/review. No new full Monte Carlo coverage run is claimed;
PLSR SEs have no interval-coverage claim. Existing historical M6/M7 status notes
above describe their dates rather than superseding this current entry.

## 34. Frontend readability and shared numerical boundaries (2026-12-01)

Following the M7 code review, the user authorized the proposed refactor. The
frontend now separates PLSR fitting, CV, bootstrap driving, provenance, tables,
maps and cleanup; PLSC table/map/bootstrap writers have corresponding helpers.
Function-purpose comments and expanded control flow target readers familiar
with AFNI and C who are learning PLS. Named PLSR map kinds replace optional-map
position arithmetic. Mask-to-feature axes, training-only transforms, repeated
subject profiles and ownership are explained at the relevant operations.
The disabled automatic-mask function remains disabled as previously requested.

Numerical responsibilities moved into existing authored shared modules:

- `thd_regression.[ch]`: joint-response VIP and a streaming PLSR coefficient/
  intercept bootstrap accumulator. The latter stores mean, M2 and final SE in
  separate arrays, requires every requested draw, and preserves the original
  all-SE-invalid policy when effective component counts change. PLSC bootstrap
  rules remain separate. The NIPALS estimator and nested tuning engine are
  unchanged.
- `thd_pls.[ch]`: the singular-gap predicate used by both alignment and
  evaluation, reference-mode flags, within-cell held-out correlation, held-out
  task effects, and matched split-half cosines. Gap comparisons still include
  discarded singular values. The frontend computes and caches evaluation
  summaries before opening output files; writers only serialize those results.
- `thd_sampleset.[ch]`: optional whole-subject partition encoding shared by the
  PLSC and PLSR callers. Generic within-subject MVPA CV behavior is unchanged.

Local frontend helpers consolidate prefix handling, collision checks and map
finalization. Integer/comma-list parsing names now describe their actual use;
component-grid errors identify their option. Evaluation provenance uses the
actual gap/matching constants rather than repeated numeric literals.

### Write-failure finding and local protection

The new forced short-write test found that checking `DSET_write()` alone was
insufficient: the bundled NIfTI write engine reports a short data write but
ignores the return from `nifti_write_all_data()` (currently
`src/nifti/nifti2/nifti2_io.c`, around lines 7959/7991). A partial file could be
reported as a successful 3dPLS run. That bundled source is outside the user's
authorship boundary and was **not modified**. A future upstream repair would
need review of NIfTI write/error/close propagation and its AFNI callers.

The 3dPLS-local map finalizer now checks the returned write status and verifies
the output byte count. Existing NIfTI APIs determine header/extension offsets;
no header layout is reconstructed. Uncompressed maps use file size; compressed
maps are streamed through a 64 KiB buffer, including decompressor error checks.
Other AFNI BRIK compressors use the existing AFNI stream adapter. This adds a
read/decompression pass for compressed outputs; it is not a performance claim.
Failure aborts explicitly; partial outputs are not silently reported as usable.

### Validation contract

`test_frontend_refactor.py --bin NEW --baseline OLD` compares explicit builds
using the same synthetic inputs and paths. Eight cases cover behavioral
percentile/cone/nested intervals, task contrasts and inference, fixed/nested
PLSR, intercept-only fits and bootstrap rank loss. Text tables and index streams
must match byte-for-byte, maps and their geometry/scaling/intent must match
exactly, and parsed JSON must match except for the executable path in argv.
Command history and consequent NIfTI extension offsets are not numerical output.
The help output also matches the pre-refactor executable exactly.

The short-write test imposes a file-size limit with SIGXFSZ ignored, forcing an
uncompressed map to fail after small text outputs have completed. Both PLSC and
PLSR must exit unsuccessfully and identify the write failure. It is included in
the registered PLSR audit, not only the optional baseline comparison.

Additional C tests independently check analytic coefficient means/sample SD,
zero SE, incomplete/failed ensembles, effective-count invalidity, VIP at zero
explained SS, ties across the retained-rank boundary, cell-specific correlations
and missing-condition effects. Allocation injection covers all new accumulator
allocations. Existing numerical tolerances and coverage gates are unchanged.
The manifest entry `frontend_refactor_v1` records exact commands, source/binary
hashes, baseline identity and results. M6's Linux/public-data/final-review gates
remain open; this work does not add inference or rerun full Monte Carlo coverage.

Recorded results: both macOS ARM64 builds pass; 48/48 PLS/MVPA CTests and a
16/16 final frontend PLS rerun pass; the final 39/39 PLSC audit passes across
Make/CMake; 10/10 synthetic PLS pytest cases pass per build. Mandatory external
PLSR comparisons pass for both builds. The baseline parity and both forced
write-failure cases pass; the registered regression test was rerun after adding
that failure check. Standalone ASan/UBSan tests, the beta pipeline and Make
surface-regression audit pass. `git diff --check` passes. Linux, the global
DataLad pytest harness and full coverage Monte Carlo were not rerun.

## 35–37. CCA implementation and validation — moved to the CCA plan

The M8a/M8b/M8c contracts, reference pins, calibration protocols and results now
live in [3dCCA_PLAN.md](3dCCA_PLAN.md). Historical milestones retain their original
identifiers there. CCA code is extracted into `3dCCA` and `thd_cca`; it is no
longer a method implemented by `3dPLS`. See that plan for extraction validation.
