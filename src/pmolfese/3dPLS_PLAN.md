# 3dPLS: design recommendations and implementation milestones

Status: M0, the approved minimal M1 SVD extraction, M2 behavioral PLS, and
M3 task PLS/fixed contrasts and M4a permutation mappings/replay are implemented
and tested locally. M4b global null statistics and p-values are next; the M4
endpoint scope is confirmed in Section 14.
`3dFiniteMask` and fixed-contrast significance testing are separate follow-ups.
Prepared: 2026-11-30.
Repository inspected: branch `petepls`, commit `61d1828a4`.
Starting material: the supplied `3dPLS_PLAN.md` design draft.

## 1. Recommended direction

Build a scientifically testable PLS-correlation (PLSC) program first, with
whole-mask volume input, task and behavioral designs, subject-aware resampling,
and explicit output semantics. Follow with PLS regression, then classical CCA,
regularized CCA, and sparse CCA as separate milestones. Preserve the broader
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

### Classical CCA (`cca`)

Specify centered covariance normalization, whitening, retained rank, PCA
back-projection, and both blocks' dimensions. Checking only `p < n` is inadequate:
check each block after nuisance removal and each training fold. When retained
block ranks sum beyond the effective observation-space dimension, sample
subspaces must intersect and unit canonical correlations can be structural.
Diagnose this explicitly and recommend dimension reduction or regularization.

Implement fitting first, then inference. Winkler-style inference requires
stepwise testing, null-space completion when needed, and closed testing across
ordered hypotheses. Huh–Jhun is appropriate for the unrestricted setting;
restricted exchangeability requires a compatible construction such as Theil's,
not blindly carrying original blocks into a rotated residual basis.
Use the [Winkler et al. paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7573815/)
and [PermCCA implementation](https://github.com/andersonwinkler/PermCCA) as references.

### Ridge CCA (`rcca`) and sparse CCA (`scca`)

For rCCA, freeze the objective with separate X and Y ridge parameters and their
units. Implement primal/dual whitening or equivalent factorizations with
low-dimensional equivalence tests. Existing ridge solves can support this, but
regressing Y on X is not itself rCCA. Tune both penalties inside grouped nested
CV, refit on training data, and evaluate in outer folds. A large-ridge limit can
approach PLS directions under specified scaling; it is not blanket equality of
scores, singular values, or canonical correlations.

For sCCA, explicitly select the PMD variant, normalization, L1 constraints,
initialization, convergence checks, and multiple-component deflation. Reuse
small numerical primitives where appropriate; an elastic-net regression call
is not the PMD algorithm. PMD imposes its own constraints rather than full
classical covariance whitening; label outputs accordingly. Reference:
[Witten, Tibshirani, and Hastie (2009)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2697346/).

Do not assume classical CCA's sequential permutation validity transfers to
tuned rCCA/sCCA. Initially prefer a separately calibrated global held-out
association statistic with full retuning in each null fit. Modewise inference
is a separate research gate. Report structure loadings, weights, fitted score
correlations, held-out correlations, and stability as distinct quantities.

## 6. Outputs and architecture

Proposed files (freeze exact names and headers at M0):

| Output | Contents and interpretation |
|---|---|
| `PREFIX.salience` AFNI dataset | Per-LV brain saliences in documented coordinates; no statistic code |
| `PREFIX.bsr` AFNI dataset | Bootstrap ratios plus validity information; no automatic z code |
| `PREFIX.loading` AFNI dataset, when defined | Structure correlations, distinct from weights |
| `PREFIX.lv.1D` | LV index, singular value, squared-norm fraction, inference fields with named null/family, stability |
| `PREFIX.ysal.1D` | Y or task-cell labels, saliences/loadings, intervals with their conventions |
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

### M7 — Add the shared PLS-regression front end

1. Expose component state in `thd_regression` without changing existing fits.
2. Implement PLSR outputs, VIP, and method-appropriate uncertainty summaries.
3. Reuse grouped/nested evaluation for component selection and any CV null.
4. Add direct 3dMVPA/3dPLS coefficient, intercept, and prediction equivalence
   tests plus correctly configured external PLS1/PLS2 comparisons.

**Exit:** same-estimator equivalence holds; no duplicated NIPALS or tuning
implementation; both help texts explain their complementary purposes.

### M8 — Add classical CCA fitting, then valid inference

1. Implement rank-aware whitening/PCA and original-feature loadings.
2. Validate deterministic fits and train-only projection on both blocks.
3. Implement unrestricted sequential inference, then nuisance handling and
   restricted exchangeability as separately tested submilestones.
4. Compare with PermCCA, including unequal block dimensions, nuisance ranks,
   later modes, and mixed null/non-null mode simulations.

**Exit:** each enabled inference configuration controls its declared family;
unsupported nuisance/block combinations fail explicitly. Fitting-only support
can precede inference, but must be labeled clearly.

### M9 — Add rCCA, then PMD sparse CCA

1. Implement and compare primal/dual rCCA; tune both penalties with nested CV.
2. Validate scaling/penalty units and limiting cases on low-dimensional data.
3. Add PMD separately with convergence, sparsity, deflation, and loading tests.
4. Validate full-pipeline global null tests and report selection stability.

**Exit:** matched-objective reference results agree, no test fold influences
tuning, and regularized inference is supported by its own calibration report.
Classical CCA validation is not counted as validation of these methods.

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

Begin with M0 and the thin-SVD portion of M1. The first implementation review
should contain the frozen simple behavioral contract, tiny oracle fixtures,
the minimal shared SVD API, and both build-system changes needed by that API.
The next review should produce a deterministic whole-mask behavioral PLS fit.
This gives an early runnable result while inference, repeated designs, and
additional estimators retain explicit validation gates.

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

- Require exactly one of `-mask DSET` and `-automask`; do not silently use the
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
`--pyls-root CHECKOUT --automask-bin PATH_TO_BUILT_3dAutomask --report REPORT.json`
to `test_cli.py`. Upstream pyls currently uses `np.row_stack`, so this external
reference environment intentionally uses NumPy 2.2.6 instead of the separate
M0 oracle's NumPy 2.5.4 pin. These packages are test dependencies only.

Example first analysis:

```sh
src/3dPLS -method pls -mode behavior -behav Memory,RT \
  -dataTable @subjects.txt -mask group_mask.nii.gz -prefix behavior.nii.gz
```

Replace `-mask group_mask.nii.gz` with `-automask` when explicitly desired;
add `-normalization covariance` for the centered covariance estimand. Inspect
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
