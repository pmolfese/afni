# 3dCCA: implementation, validation and future milestones

## Current scope and milestone overview — updated 2026-12-07

`3dCCA` supports classical CCA and nested held-out ridge CCA evaluation. It was extracted from the CCA
branch of `3dPLS`; PLS correlation/regression stay in `3dPLS`. This is a command
and module separation, not a new estimator. Historical M8/M9 identifiers are
retained below so earlier validation records remain traceable.

| Milestone | Description | Complete? | Prerequisites / remaining work |
| --- | --- | --- | --- |
| C0 | Separate command, shared CCA module, tests and plan | Yes | Both macOS builds, 31 exact pre-split comparisons, legacy replay, existing PLS/CCA regressions and frozen calibration passed; see extraction record below. No numerical or threshold changes. |
| M8a | Classical fitting, PCA, loadings and shared projection | Yes — scoped | Original rank/degeneracy and reference contracts preserved. CLI held-out evaluation is separate work. |
| M8b | Unrestricted sequential inference | Yes — independent single rows | Null-space completion, closed testing, PermCCA references and frozen calibration passed. |
| M8c | Common-nuisance partial CCA | Yes — scoped | Shared numeric nuisance plus intercept, residual-coordinate replay, independent references and frozen calibration passed. |
| M8d | Restricted-exchangeability inference | Yes — equal-size whole clusters, bounded nuisance scope | C API, frozen exact/calibration gates, row alignment, strict replay and CLI/output/help tests pass in macOS Make/CMake. General nesting, unequal clusters and arbitrary row nuisance remain unsupported; Linux release validation remains in C3. |
| C1 | Separate nuisance designs (part/bipartial CCA) | In progress — candidate C inference API validated; calibration protocol frozen | Descriptive CLI/replay and one-sided external comparison are complete. Production C candidate inference passes numerical/native/negative/allocation tests. Fresh null/FWER calibration and inference integration remain pending; CLI inference is disabled. |
| C2 | Held-out evaluation and nuisance projection | Yes — scoped, completed 2026-12-07 | Fixed holdout/grouped K-fold CLI, train-only common-nuisance/PCA transforms, signed metrics, complete-fold aggregation, full JSON provenance/state and strict replay. Positive/leakage/negative/legacy replay tests pass in macOS Make/CMake; three executable help examples. Nested tuning and role-specific transforms remain separate extensions. |
| M9a | Ridge CCA | Yes — scoped fitting and nested held-out evaluation, 2026-12-07 | Objective/reference, frozen C state, grouped tuning/refits, provenance, CLI/help/examples and strict serialized replay pass in macOS Make/CMake. Fixed/tuned inference requires its own contract and calibration; Linux release validation remains C3. |
| M9b | PMD sparse CCA | No — not started | Freeze PMD variant, normalization, constraints and deflation; C2 for tuning; matched-objective reference, convergence and separate inference checks. |
| C3 | Standalone release review | No — in progress | Supported-scope macOS validation, Linux Make/CMake, pinned public-data comparison, final help/history/package review. Does not require every future estimator. |
| C4 | Matrix/connectome and surface inputs | No — proposed | Explicit feature identity, row alignment, surface geometry and output contracts; equivalence to the existing volume/matrix numerical core. |

M8d and C2 are complete for their declared scopes. C2 now includes the CLI,
help/examples, serialized evaluation output and strict replay, validated in both
macOS builds. M9a's objective/penalty and nested-tuning contract/reference stage
and frozen C ridge fit/project implementation are now completed, as is production
nested tuning with row/schema/parent/grid provenance. The bounded M9a scope now
also includes CLI/help, three worked examples and strict serialized output/replay,
with positive, negative, leakage and legacy compatibility checks in both builds.
C0 extraction is complete. C3 remains a separate release
track for the supported scope. PLS release work is tracked independently in
[3dPLS_PLAN.md](3dPLS_PLAN.md). Completing CCA extensions is not a prerequisite
for the PLSC M6 release.

## Remaining work at a glance — 2026-12-06

The current release gate is **C3**, separate from future method development.
The records below document macOS Make/CMake validation of the supported scope;
this documentation update does not rerun or extend the frozen calibrations.

- [ ] Validate the standalone command and supported numerical/inference cases
      with **Linux Make and CMake**; retain explicit binary paths and results.
- [ ] Complete a **pinned public-data CCA comparison**, recording input versions,
      preprocessing, dimensions/nuisance choices and an independent reference.
- [ ] Finish the **standalone release review**: supported-scope validation
      evidence, help, maintainer history entry, build/install/package registration
      and migration behavior. Both build targets and the package entry already
      exist; final review remains. The current history file has no 3dCCA entry.
- [x] Add three worked examples with full tables and interpretation guidance to
      this plan and the command help.

**M8d**, **C2** and **M9a** are completed for their declared scopes. Remaining
features include **C1** separate X/Y nuisance designs, **M9b** PMD sparse CCA,
**C4** additional input adapters and separately contracted ridge inference.
These extensions are not prerequisites for the C3 release review.
Historical statements below that M8c is outstanding describe earlier milestones;
the current milestone table supersedes them.

## Neuroimaging CCA toolbox comparison — reassessed 2026-12-07

**Assessment updated for the C1 descriptive CLI on 2026-12-08:** 3dCCA now combines a native AFNI
volume/table workflow, scoped classical permutation inference and nested
held-out ridge evaluation. The previous table's statement that regularization
and tuning were absent was stale. C1 adds independently validated separate-space
fitting to the C API and command line, with outputs and descriptive mapping
replay. Separate nuisance held-out evaluation and calibrated permutation tests
remain unavailable. External package information below was checked on 2026-12-07.

This is a review of the current development checkout and upstream documentation,
not a new cross-package benchmark. Upstream links were checked for this review;
version-pin software before numerical comparisons. Existing frozen references,
calibrations and their historical source hashes remain unchanged. A feature
being documented elsewhere does not establish equivalent objectives, defaults,
statistical guarantees or end-to-end usability.

### What is available in 3dCCA now?

| Capability | Availability | Boundary that matters for comparison |
| --- | --- | --- |
| Classical CCA and optional separate PCA caps | Command and C API | Prespecified caps, rank and tied-cut guards; no automatic feature standardization. |
| Common-nuisance partial CCA | Command, C API and validated scoped inference | Same numeric nuisance columns plus intercept on both blocks; residual-coordinate inference has stated exchangeability assumptions. |
| Separate X/Y nuisance designs: part/bipartial CCA | **Descriptive command and C fit/score API** | Own bases, dimensions and normalization; outputs and strict descriptive mapping replay. New-row transforms and inference/calibration remain pending. |
| Sequential classical permutation inference | Command and C API | Complete remaining-mode spaces and closed testing; undefined tied/unit cases remain explicit. This does not validate ridge inference. |
| Restricted permutations | Command and C API, bounded scope | Equal-size whole clusters with fixed roles and supported role nuisance. Not arbitrary nesting, unequal clusters or arbitrary row-level nuisance. |
| Held-out evaluation | Command and C API | Prespecified grouped K-fold/fixed holdout; train-only common-nuisance/PCA transforms; signed score correlations and complete-fold aggregation. Grouped splitting and exchangeability are different contracts. |
| Ridge CCA and nested tuning | Command and C API | Prespecified alpha-pair grid; inner leading-mode signed correlation criterion; complete outer refits. Does not tune masks, nuisance sets, PCA caps or mode count; no calibrated ridge p-values. |
| Volume weights/loadings, scores and provenance | Command | Explicit mask/table/geometry checks, validity output, numerical state and strict replay binding. These are not voxelwise significance maps. |
| General matrices/connectomes/surfaces | Numeric arrays in the C API; broader command adapters pending C4 | The current image frontend should not be described as a general matrix or surface command. |
| Sparse, spatially constrained, kernel/deep or multiset CCA | Not implemented | M9b proposes PMD; PMD alone would not reproduce SCCAN spatial penalties or multimodal fusion. |
| Stability/uncertainty and study-design tooling | Direction flags and held-out metrics exist; broader tools pending | No CCA bootstrap confidence intervals or sample-size planning workflow. 3dPLS features do not automatically belong to 3dCCA. |
| Release readiness | Development validation, not completed C3 | macOS Make/CMake and independent synthetic/reference evidence exist. Linux validation, a pinned public-data comparison and final release review remain open. |

### Packages, inputs and scientific roles

“Neuroimaging capable” has several meanings. **Image-aware** tools integrate
images/masks or imaging experiments. **Neuroimaging-oriented matrix** tools were
designed for or demonstrated on brain data, but receive extracted numeric
features. **General matrix** tools can analyze imaging-derived matrices without
understanding voxel geometry, surfaces or subject identities. **Study-design**
tools support planning and evaluation rather than replacing the analysis
workflow. Extraction, row alignment, feature identity and mapping results back
to brain space remain the caller's responsibility for a matrix API.

| Package / environment | Neuroimaging relationship and input route | Main method/workflow strengths | Inference/evaluation and comparison caveat |
| --- | --- | --- | --- |
| **3dCCA / AFNI — C command and C API** | Image-aware volume X plus behavioral table Y; numerical APIs take matrices. | Classical/PCA, common nuisance, scoped restricted inference, grouped evaluation, nested ridge, strict state/replay; C1 descriptive separate-space fitting in command/API. | Strong documented local validation for declared scopes. C1 inference, general matrix/surface adapters, sparsity and C3 release gates remain open. |
| **[PermCCA — MATLAB/Octave](https://github.com/andersonwinkler/PermCCA)** | Neuroimaging-oriented methodology; paired matrices, nuisance designs and optional supplied permutations. | Classical sequential CCA; partial, part and bipartial nuisance; Huh–Jhun/Theil constructions. | Closest inferential reference. Valid restricted permutations require compatible residualization and exchangeability; not an image I/O or nested predictive-model workflow. See the [methodology](https://pmc.ncbi.nlm.nih.gov/articles/PMC7573815/). |
| **[UCL CCA/PLS Toolkit — MATLAB](https://anaston.github.io/cca_pls_toolkit/)** | Neuroimaging-oriented matrix workflow; X/Y/C `.mat` arrays, imaging examples and PALM exchangeability information. | CCA/PCA-CCA, ridge CCA, PLS and sparse PLS; train-only preprocessing, parameter search, model-stability criteria and visualization. | Statistical/holdout frameworks and restricted permutations. Closest overall workflow comparator; its choices of optimization/deflation and test target require matching. Documented sparse PLS is not evidence of a classical sparse-CCA implementation. [Configuration](https://anaston.github.io/cca_pls_toolkit/cfg/), [inputs/PALM](https://anaston.github.io/cca_pls_toolkit/analysis/), [plots](https://anaston.github.io/cca_pls_toolkit/visualization/). |
| **[SCCAN / ANTsR](https://antsx.github.io/ANTsR/reference/sparseDecom2.html), also [ANTsPy](https://antspyx.readthedocs.io/en/latest/learn.html) — R/Python with ANTs** | Image-aware matrix decomposition: paired feature matrices with optional ANTs image masks. | Sparse components, spatial cluster constraints, mask-based smoothing, initialization/prior controls. | Empirical per-vector permutation significance is documented; input scaling affects results. Strong spatial-interpretability comparator. Its estimator, spatial constraints and p-values must not be equated with PMD or classical closed testing. |
| **[Pyrcca — Python](https://github.com/gallantlab/pyrcca)** | Matrix library with published fMRI/cross-subject examples; imaging extraction belongs to the workflow around it. | Regularized/kernel CCA and relationships among datasets; useful nonlinear and cross-dataset prediction comparator. | Cross-validation over regularization/component count and held-out prediction in its [methods paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC5118469/). Prediction of another dataset's variables is a different endpoint from 3dCCA's held-out canonical-score correlation. |
| **[Fusion ICA Toolbox (FIT) — MATLAB](https://github.com/trendscenter/fit)** | Image-aware multimodal fusion; examples combine fMRI, EEG and genetic features. | Joint/parallel ICA and CCA–joint ICA workflows; broader modality-fusion objective. | Relevant when the scientific goal is shared multimodal sources. CCA combined with ICA is not a drop-in estimator or inferential reference for two-block brain–behavior CCA. |
| **[CCA-Zoo — Python](https://github.com/jameschapman19/cca_zoo)** | General multiview matrix library; imaging features can be supplied after extraction. | Broad classical/ridge/partial, PMD and other sparse, multiset/generalized, kernel, deep and probabilistic methods. | Estimator/model-selection ecosystem and many candidate algorithm references. Model availability does not by itself supply imaging metadata handling or the exact nuisance/block/sequential-test guarantees of the AFNI scope. Match the particular class/objective, not the package name. |
| **[PMA — R](https://cran.r-project.org/web/packages/PMA/PMA.pdf)** | General matrix methods with genomics-oriented examples; imaging-derived features are usable. | Penalized matrix decomposition, sparse CCA and MultiCCA; useful explicit comparator for planned M9b. | `CCA.permute` selects sparsity penalties; its `standard` and ordered/fused penalties are specific objectives. Ordered genomic-feature smoothness is not general 3-D spatial regularization, and penalty-selection permutations are not automatically sequential closed-testing inference. |
| **[scikit-learn CCA — Python](https://scikit-learn.org/stable/modules/generated/sklearn.cross_decomposition.CCA.html)** | General paired-array estimator; caller provides imaging extraction, splits and mapping. | Convenient fit/transform/predict interface within Python pipelines; useful classical baseline. | No built-in nuisance/block permutation contract in this estimator. Default `scale=True` and iterative tolerances need matching; `score()` reports prediction R², not canonical-score correlation. |
| **[MATLAB `canoncorr`](https://www.mathworks.com/help/stats/canoncorr.html) — Statistics and Machine Learning Toolbox** | General paired-matrix function; imaging preparation is external. | Classical coefficients, roots and scores; useful independent numerical fit reference. | Returns approximate parametric sequential F/chi-square tests. These are not PermCCA permutation p-values or a substitute for nuisance-aware restricted inference; tuning/evaluation requires surrounding code. |
| **[gemmr — Python](https://gemmr.readthedocs.io/en/latest/)** | Study-design and simulation companion, with matrix estimators and a PMA wrapper. | CCA/PLS sample-size calculations, generative data and parameter-dependence studies. | Useful for power/stability/sample-size planning around imaging studies. Not an image-analysis frontend or evidence that a fitted association will generalize in a particular real dataset. |
| **[CCA-fMRI for SPM — MATLAB/SPM](https://cca-fmri.sourceforge.net/)** | Image-aware, specialized within-run fMRI activation analysis with a GUI. | Adaptive local spatial filtering followed by comparison with expected temporal activation. | Different observation unit and scientific target from across-subject 3dCCA. The website lists 2007 releases; compatibility with current MATLAB/SPM was not tested here. |

These tools are therefore **not all neuroimaging packages in the same sense**.
Most estimators can operate on voxel, parcel or connectivity features once
converted to matrices; that does not imply direct NIfTI/CIFTI/GIFTI handling,
spatial constraints, valid repeated-subject inference or a turnkey imaging study.
FIT and CCA-fMRI also solve meaningfully different scientific problems.

### 3dCCA strengths supported by the current implementation

- **AFNI integration:** explicit volume-mask/table processing, geometry checks,
  original-row scores and spatial coefficient/loading outputs reduce the glue
  code needed for the supported brain–behavior workflow. No MATLAB runtime is
  required for the command; MATLAB is used for external validation.
- **Explicit inferential scope:** classical sequential tests complete the
  remaining spaces and apply closure, with common-nuisance and bounded cluster
  cases separately validated. Rank, ties, zero/unit roots and failed fits have
  stated behavior rather than silently producing an apparently valid result.
- **Generalization is now a substantive capability:** grouped holdout/K-fold,
  train-only nuisance/PCA transforms and nested ridge selection/refits address
  a major earlier gap. Provenance and strict replay make these choices auditable.
- **Evidence is unusually concrete within this repository:** frozen protocols,
  independent algebraic/external comparisons, calibration records for supported
  classical inference, leakage/negative tests, allocation failures, sanitizers
  and Make/CMake comparisons. This is evidence about our implementation, not a
  claim that competitors lack tests or have less valid statistics.
- **C1 establishes a reusable extension point:** separate residual spaces and
  their normalization are implemented without weakening existing ordinary,
  common-nuisance, ridge or inference contracts. Command options now expose
  descriptive part/bipartial fitting with the existing volume/table outputs.

### Current weaknesses and limits

- **Breadth and input coverage:** no sparse/spatial, kernel/deep or multiset
  estimator; no general matrix/connectome or surface frontend. CCA-Zoo, SCCAN,
  Pyrcca and FIT are useful comparators for different parts of that gap.
- **Incomplete combinations:** separate nuisance is descriptive fitting/scoring only;
  ridge inference, C1 held-out transforms and C1/M8d combinations are not
  validated extensions. A feature implemented in one path must not be advertised
  as available in every other path.
- **Restricted designs remain narrow:** equal-size whole clusters and supported
  nuisance are not general family trees, arbitrary repeated-measures structures
  or unequal clusters. UCL/PALM and PermCCA motivate broader design work, but
  cannot establish validity merely by providing a permutation matrix.
- **Stability and workflow breadth:** no CCA bootstrap intervals/sample-size
  planning, and no dedicated CCA diagnostic-plot workflow comparable to UCL's
  documented [visualizations](https://anaston.github.io/cca_pls_toolkit/visualization/).
  Existing maps can still be viewed with AFNI tools. Mask/PCA/nuisance/mode
  selection must be prespecified; ridge tuning is not general pipeline search.
- **Scale and external maturity are not established:** the C1 basis/union
  operations use dense observation-space matrices and a 256 MiB per-array
  bound. Compiled C and avoiding voxel-square covariance do not establish that
  it is faster or more memory-efficient than another implementation. C3 still
  needs Linux builds, a pinned public-data demonstration and final release
  review; this remains a development-checkout assessment.

### Practical priorities after this pause

For making the current work useful and credible, prioritize **C3 release
validation and a reproducible public-data example**, then **C1 command/output/
replay integration with inference gated separately**. C4 matrix/connectome and
surface inputs would broaden the audience without requiring a new estimator.
Sparse/spatial modeling and stability/QC would then address concrete workflow
needs; kernel/deep/multiset expansion should follow an explicit scientific use
case rather than a feature-count contest. This is an assessment, not a change
to frozen protocols or authorization to resume implementation.

For a fair package benchmark, freeze the same rows/features, nuisance designs,
scaling, PCA ranks, penalty objective/units, tuning splits and test target.
Compare roots and identified score/subspaces before coefficients, then held-out
metrics or p-values only when their estimands agree. Record wall time and peak
memory separately. A permutation option, a function named `CCA`, or a high
in-sample correlation alone does not demonstrate equivalent inference,
prediction or scientific usefulness.

## Feature priorities and dependencies — 2026-12-07

The ordering below is a development recommendation based on the gaps above,
scientific scope and dependencies. Completion status is explicit in each row;
a completed reference stage does not imply a production implementation.
**C3 remains the release priority for the existing supported command:** Linux
Make/CMake validation, a pinned public-data comparison and final release review.
Future feature work does not close those checks, and C3 need not wait for it.

| Feature order | Milestone | Why this comes next | Required scope and completion gate |
| --- | --- | --- | --- |
| 1 | **M8d — restricted-exchangeability inference — Completed** | Closes the bounded equal-size whole-cluster gap relative to PermCCA. | Completed contract, C implementation, independent exact references, frozen null/FWER calibration, row/role alignment, replay binding and CLI/help/provenance tests in both macOS builds. General nesting, unequal clusters and arbitrary row nuisance remain unsupported. |
| 2 | **C2 — held-out evaluation and nuisance projection — Completed** | Addresses the largest workflow gap relative to UCL/Pyrcca and establishes the foundation for tuning. | Completed contract, frozen C train/project state, grouped evaluation, signed metrics/aggregation, row/schema/geometry binding, CLI/help/examples and serialized output/replay tests in both macOS builds. Nested tuning, role-specific transforms and stability/intervals remain separate gates. |
| 3 | **M9a — ridge CCA with nested tuning — Completed for evaluation scope** | Adds a high-dimensional alternative to prespecified PCA truncation. | Completed objective/penalty units, references, frozen C state, nested selection/refits, row/schema/parent/grid binding, CLI/help/examples and strict serialized output/replay. Positive, leakage, failed-candidate/refit, negative and legacy tests pass in both macOS builds. Ridge inference remains a separate full-retuning calibration gate. |
| 4 | **C1 — separate X/Y nuisance designs** | Completes the part/bipartial nuisance gap relative to PermCCA. Lower initial priority than generalization and regularization. | Separate-space fit/score, descriptive CLI/replay, full-loop external comparison and candidate C inference API are complete. Global/partial-null calibration protocol is frozen; calibration and CLI inference integration remain. If held-out use is exposed, extend C2 explicitly. M8d does not automatically validate this combination. |
| 5 | **M9b — PMD sparse CCA** | Adds feature selection and more compact maps; SCCAN and CCA-Zoo motivate comparisons. | C2 is required for tuning. Freeze the PMD objective, constraints, initialization, convergence and deflation; use a matched-objective reference and separate inference calibration. Spatial constraints and bootstrap intervals are additional work. |
| 6 | **C4 — matrix/connectome and surface inputs (proposed)** | Broadens applicability beyond masked volume features without changing the estimator. | Begin with explicit matrix rows and feature labels, then surface identity/geometry and map output. Test fit equivalence, row ordering and metadata; update both build systems if targets/files change. No numerical dependency on M9a/M9b. |

M8d and C2 are distinct contracts: keeping related rows in the same validation
fold does not establish exchangeability for a permutation test. C2 can begin
with independent rows without waiting for every restricted design; inference
on dependent designs must remain within M8d's validated scope. Likewise, C1 is
not a prerequisite for common-nuisance C2 or ridge CCA. C4 is lower in product
priority, not mathematically dependent on the preceding estimators.

Kernel/deep CCA, multiset fusion and SCCAN-style spatial penalties stay outside
the near-term milestones. Resampling stability can inform C2, but confidence
intervals for individual directions require a separate contract, especially
when canonical modes are tied. No existing calibration thresholds are changed
to obtain feature parity with another toolbox.

## C1 frozen calibration protocol and candidate C inference API — 2026-12-08

**Completed: protocol freeze and numerical/API validation. Calibration has not
been run; command-line inference remains disabled.** `3dCCA.c` is byte-for-byte
unchanged in this stage, including rejection of `-permute_test` with either
separate-design option. Existing calibrated inference scopes are unchanged.

### Frozen calibration

`tests/pls_audit/cca_separate_calibration_protocol.json` was written and hashed
before implementing the C inference API. Protocol ID is
`c1_separate_global_partial_null_calibration_v1`; SHA256 is
`eff8e7a1d10c83404e7c99fefd9f2b069a60eb08af9f32ee783b88f47e4d42b8`.
`cca_separate_calibration.py` enforces the hash and implements deterministic
data/design/seed generation and the endpoint inflation diagnostic.

The budget is **20 scenarios × 2,000 datasets = 40,000 datasets**, each with
**1,999 random X residual-coordinate permutations plus identity**, at alpha
`.05`. Ten global-null scenarios cover intercept-only, either one-sided design,
equal-rank distinct spaces, unequal residual dimensions in both directions,
overlapping/common/redundant designs and smaller n. Eight partial-null scenarios
have rank-one/rank-two Gaussian latent associations with genuinely null later
tail hypotheses. Two further scenarios cover prespecified PCA under global and
partial nulls. Fixed nuisance effects, feature mixing, float32 conversion,
dataset/permutation seeds and the production map generator are specified fully.

There are **40 fixed diagnostics**: true-null closed-family FWER and rejection
of the first true-null raw hypothesis in each scenario. Flag inflation when
the one-sided exact binomial lower confidence bound at `1-.01/40` exceeds `.05`.
Every scenario must complete all datasets with zero numerical failures and zero
unexpected undefined families. No dropping/redrawing, post-result adjustment
of seeds/budgets/scenarios/thresholds, or conditioning on successful earlier
tests is permitted. Power is descriptive. Passing these diagnostics would
support only the declared Gaussian/fixed-design scope.

Only deterministic generator/budget checks were run in this stage; no
calibration rejection rates were inspected. The production calibration runner
and archived per-dataset calibration results remain subsequent work.

### Production API and numerical implementation

`THD_cca_separate_test(fit,nperm,rows,is_exact,err,nerr)` borrows owned C1 fit
state and identity-first `[nperm][dx]` destination-to-source mappings. It returns
an independently owned `THD_cca_null`, released with `THD_cca_null_free`.
Monte Carlo repetitions remain in the denominator. Exact sets must contain all
`dx!` distinct maps exactly once (cap 100000); a Lehmer-rank bitmap verifies
completeness/uniqueness. Dimensions, mappings and 256 MiB array limits are
checked before numerical testing. No RNG or caller mutation is introduced.

The implementation recovers the retained PCA coefficient coordinates from the
fit's owned residual coordinates and weights, checks that the retained support
is unchanged, and reuses coefficient-space completion and twice-reorthogonalized
QR. For each hypothesis it caches `Qx'Qy Uy`, then evaluates
`(P Ux)'(Qx'Qy Uy)`. The cached projection is **not whitened**: doing so would
remove the angles between the spaces and change the statistic. Each QR tail
retains its own full coordinate dimension; no pairing, padding or recentering.
Only the shared product-to-log-Wilks operation was factored out of the old
engine; legacy summation order and permutation side are preserved.

Existing zero/tied/unit/blocked-closure conventions, inclusive `64*eps` counts
and infinite permuted unit-root statistics are retained. A rank/SVD/allocation
failure aborts the family with hypothesis/arrangement context. The API is a
candidate implementation pending calibration, not authorization for inference
in the command, ridge, restricted designs or adaptive model selection.

### Validation and the identical-basis compiler boundary

Both macOS builds pass **26 numerical fixtures / 1,954 arrangements** against
the frozen reference on their actual fitted bases, plus malformed maps,
incomplete/duplicate exact sets, arbitrary exact ordering and repeated Monte
Carlo identities. The fixtures include PCA/wide/deficient/explained blocks,
near-overlapping spaces, minimum residual dimensions, zero/tied/unit roots and
blocked closure. Fit state and maps remain unchanged across repeated calls;
inference output remains valid after freeing the fit and maps.

The unmodified pinned PermCCA full-loop adapter also passes on **14 continuous
fixtures / 1,032 arrangements / 2,480 statistics per build**, now using C API
inference results as the expectations. Counts and raw/closed p-values agree
exactly; maximum statistic discrepancies are `4.09e-14` (Make) and `5.42e-14`
(CMake), within the unchanged `rtol=1e-9`, `atol=1e-10`.

A direct comparison using each compiler's independently generated Q exposed
different valid basis orientations and hence different finite permutation
streams. Identical integer maps alone are **not identical transformations**.
The non-installed adapter now supports an exact numeric fit-state copy for
compiler comparison, including both bases/coordinates/weights and observed
roots/flags. With identical stored state and maps, counts, p-vectors and flags
agree exactly across Make/CMake on all 26 fixtures. Each build's own bases are
also independently validated against the QR/eigen and native references.

The frozen protocol's exact compiler-confirmation requirement must likewise
use identical stored fit/basis state and maps; independent native-basis runs
are separate permutation streams whose outcomes must be reported separately.
This is an execution requirement, not a relaxed p-value tolerance or a changed
calibration endpoint. No protocol bytes or acceptance thresholds were changed.
There is no production model-loading API in this stage; state copying exists
only in the non-installed audit driver.

The C unit test exhausts **167 local inference allocation failures**, including
exact-group storage and cleanup after numerical failure. ASan/UBSan passes the
unit tests and numerical/negative API audit, including identical-state compiler
comparison. Linked EISPACK/f2c is not instrumented and LeakSanitizer is disabled
on macOS; local allocation counters check cleanup. Both build targets pass;
all **21/21 CCA CTests** pass. Saved pre-stage binaries match **23 legacy
ordinary/common command cases per build** exactly. The C1 CLI rejection audit
passes in both builds. No installed target or packaging change was needed.

Reproduction:

```sh
make -C src 3dCCA thd_cca_unit thd_cca_separate_audit
cmake --build build/macos-arm64 --target 3dCCA thd_cca_unit \
  thd_cca_separate_audit --parallel 4
python src/pmolfese/tests/pls_audit/test_cca_separate_inference.py \
  --driver /absolute/path/to/make/thd_cca_separate_audit \
  --compare-driver /absolute/path/to/cmake/thd_cca_separate_audit \
  --export-matlab /tmp/c1-inference.mat --report /tmp/c1-inference.json
ctest --test-dir build/macos-arm64 -L 3dCCA --output-on-failure
```

Use the existing `cca_separate_native_loop` MATLAB adapter on the export.
Hashes and validation scope are archived in
`tests/pls_audit/cca_separate_inference_manifest.json`; logs/exports/sanitizers
are under `/tmp/cca-c1-inference/`. Next: execute the frozen calibration with
complete failure accounting and identical-state compiler confirmation, then
finish inference integration checks. CLI enablement requires both gates.
Linux/C3 remains independent and incomplete.

## C1 unequal-basis permutation method — historical external comparison stage, 2026-12-08

**The external comparison gap is resolved for the declared one-sided candidate
operator, through an equivalent call to the full unmodified PermCCA loop.**
This is numerical/operator validation, not calibration or a production inference
implementation. `3dCCA.c` and `thd_cca.[ch]` were not changed in this stage;
`-permute_test` remains disabled with either separate-nuisance option.

### Why one supplied basis is sufficient for this comparison

The prior adapter supplied individual tails to `permcca(...,nP=1)`; it did not
exercise upstream's complete permutation procedure. Its single `Sel` argument
cannot directly inject two unequal explicit bases. However, C1 permutes only
X and leaves Y fixed. The fixed side can therefore be residualized independently
before the external call, without changing any sequential tail space.

Write `Xr = Rx X Vx` and `Yf = Ry Y Vy`, where `Vx,Vy` are the prespecified
retained feature supports, and use the actual C1 orthonormal basis `Qx`.
Let `Zc` be centered X nuisance without the intercept, and
`R0 = I-Zc pinv(Zc)`. Upstream's public matrix-valued selection path computes:

```text
Sel = Qx
Qexternal = R0 Qx (Qx' R0 Qx)^(-1/2) = Qx
```

The equality follows from `R0 Qx=Qx` and `Qx'Qx=I`; `Qx` also annihilates the
intercept. The adapter calls:

```matlab
permcca(X*Vx, Yf, nP, Zleft, [], Qx, false, Pset)
```

AFNI's X is the first (named Y) argument in upstream's convention. For omitted
X nuisance, a nonempty constant placeholder enters upstream's `semiortho`
branch; upstream `center()` removes that column, giving `R0=I`, while `Sel=Qx`
still removes the intercept. The fixed right side uses upstream `Qw=I` after
independent preprocessing. Its centering leaves the already centered `Yf`
unchanged. The initial fit is consequently on `(Xr,Yf)`, and each permuted
tail has the intended form `(Qx P Cx A_tail, Yf B_tail)`.

Upstream performs its own initial CCA, coefficient completion, sequential
refits, counting and closure. Its coefficient normalization differs from C1's
separate df normalization, but nonsingular column scaling does not alter tail
spaces or their canonical roots. The MATLAB adapter imports raw data/designs,
bases/maps and expected results, **not canonical coefficients or supplied
sequential tails**. It independently residualizes and chooses PCA supports.
The pinned external source is hash-checked before and after the run.

This tests the complete native loop via equivalent **part-CCA arguments**. It
does not claim injection of two bases through one `Sel`, or equivalence of
finite permutation streams under upstream's default Huh–Jhun basis (which
handles centering differently) or its default two-sided random permutations.
The method context is [Winkler et al. (2020), Sections 2.6–2.8 and Algorithm 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7573815/);
the exact implementation is [pinned PermCCA](https://github.com/andersonwinkler/PermCCA/blob/f08f686c3cf47742320a0707e03effca8b896ebf/permcca.m).

### Operator checks and statistical boundary

For a residual permutation P, define the full-row action
`T(P)=I-Qx Qx'+Qx P Qx'`. The new tests verify its orthogonality, composition
law, preservation of the nuisance space and residual covariance, and
`T(P)Xr=Qx P Cx Vx`. Row permutations leave the feature Gram matrix unchanged,
so a prespecified residual PCA support need not be selected anew for each map.
A rotation of the fixed Y basis leaves every statistic unchanged; rotating the
permuted X basis can change a finite stream's statistics. Negative controls
detect direct pairing of equal-sized but different residual coordinates and
ordinary subject-row permutation outside the residual space.

With fixed designs and independent homoscedastic Gaussian blocks under the
global null, X's residual coordinates have identity row covariance and are
independent of fixed-side Y. Permuting those coordinates preserves that null
law. This argument does **not** automatically establish finite-sample validity
for later hypotheses formed using estimated canonical directions. The
remaining-mode assumptions and fresh partial-null/FWER calibration are still
required; this stage supplies no rejection-rate evidence. Arbitrary
non-Gaussian errors, ridge, adaptive PCA selection and restricted/repeated
designs remain outside this scope.

### Evidence and reproduction

`cca_separate_method_protocol.json` freezes this audit (seed `2026120801`),
separately from the unchanged original reference and calibration protocols.
`test_cca_separate_method.py` compares all candidate statistics against
independent covariance/eigen tails and exports raw fixtures for
`cca_separate_native_loop.m`. The latter compares the full native-loop closed
p-values, uses upstream's own coefficients for additional statistic checks,
and obtains each raw count from the first hypothesis of a native tail run.
The latter checks supplement, not replace, the complete original-family call.

All **16 fixtures, 1,192 arrangements and 2,800 statistics per basis set** pass
in MATLAB R2026a Update 3 for SciPy bases and the actual Make/GCC and
CMake/Clang fit bases. Raw counts, raw p-values and full-loop closed p-values
agree exactly. Maximum statistic discrepancies are `7.82e-14`, `6.75e-14`
and `3.89e-14`, respectively, within unchanged `rtol=1e-9`, `atol=1e-10`.
The cases include both unequal nuisance/feature directions, one-sided designs,
equal-rank distinct/common/nested/redundant nuisance, PCA, rank-one/rank-two
signal examples and both basis rotation controls. Signal examples are
deterministic method fixtures, **not a partial-null calibration sample**.

Upstream uses strict `>=` counting without C1's `64*eps` allowance. These
continuous fixtures agree under both policies; native parity is not claimed
for the analytic zero/tied/unit cases, which retain C1's separate guard tests.
Both macOS build targets succeed; **4/4 focused C1 CTests** pass, including
the CLI tests that require inference rejection for every fixture. The new
operator audit is registered with CTest; MATLAB is an explicit external check,
not an implicit CI dependency. There are no new compiled/installed sources.

```sh
python src/pmolfese/tests/pls_audit/test_cca_separate_method.py \
  --driver /absolute/path/to/thd_cca_separate_audit \
  --export-matlab /tmp/c1-method.mat --report /tmp/c1-method.json
ctest --test-dir build/macos-arm64 -R '3dCCA:separate' --output-on-failure
```

In MATLAB, add the audit directory and call
`cca_separate_native_loop(input_mat, output_json, pinned_reference_dir)`.
The adapter verifies SHA256
`61902bc80dcc0e30a28301db251a721f2a4475ff0c8c8ae917aa55501a77ad60` for the
unmodified `permcca.m`. Results/source hashes are archived in
`tests/pls_audit/cca_separate_method_manifest.json`; local logs/exports are in
`/tmp/cca-c1-method/`. Earlier manifests remain historical evidence.

**Next gates:** freeze a fresh C1 global/partial-null calibration protocol;
implement and validate the production C inference API without enabling the
CLI; run the unchanged frozen calibration against both builds; then complete
inference output/replay and regression checks. Any failed gate keeps inference
disabled. Linux/C3 release gates remain independent.

## C1 separate-space command, outputs and replay — completed descriptive stage, 2026-12-08

`3dCCA -nuisance_x COLS [-nuisance_y COLS]` now uses the owned separate-space
C fit/score API. Either option selects C1; an omitted side is intercept-only.
Each supplied design includes its own intercept. Independent rows, one Group
and one Condition are required. `-nuisance` cannot be combined with these
options. Cluster, C2 evaluation and ridge combinations are rejected rather than
silently using the common-nuisance path.

**C1 inference remains disabled.** Every `-permute_test` request with either
separate-design option fails before fitting or writing outputs, including
identical designs and constant-only designs. No new null/FWER calibration had
been completed at this stage; the subsequent one-sided external comparison is
recorded above. The
existing ordinary/common and restricted inference scopes are unchanged.

The usual `.cca.1D`, `.cca_scores.1D`, `.cca_y.1D`, weight/loading/validity/mask
maps and `.cca.json` are written. Scores retain original input-row order;
both maps and voxel identities retain the input geometry/feature selection.
C1 JSON has program marker `C1`, separate nuisance columns/ranks/dimensions,
the residual-space union dimension, separate XX/YY/XY covariance denominators,
and an explicit disabled-inference status. The legacy single denominator and
means are `null` for C1: there is neither a common residual df nor a fitted
new-row projection transform. A borrowed rendering view shares only dimensions
and descriptive arrays with the existing map/table writers; it is never passed
to numerical projection, inference or model-free APIs.

Optional generation uses the existing `-permute N`, `-permute_seed S`,
`-permute_exact`, `-permute_save FILE` and `-permute_load FILE` controls.
**These are candidate mappings only:** destination-to-source permutations of
the X residual coordinates, with Y fixed. They produce no permuted statistics,
p-values, inference table or null table. The stream starts with
`3dCCA_SEPARATE_RESIDUAL 1 x_residual_y_fixed` and binds:

- Generator version/settings, exact/Monte Carlo status and every map, identity first.
- Both raw float32 nuisance designs and column names, including omitted sides.
- Both complete double residual bases and `normalized_design_svd_householder_v1`.
- Row subjects, dataset paths/bricks, Group/Condition labels, selected voxel
  indices, behavior names and their order.
- Dimensions, nuisance/feature/retained ranks, union rank, structural bound,
  requested PCA caps, rank tolerance and gap tolerance.

Replay regenerates and verifies every canonical byte, including the complete
header and terminating record. Changed bases across builds are rejected; old
subject/common/cluster streams cannot be reinterpreted. This is mapping
provenance, not archived fit replay: image and behavior contents are not
checksummed. The numerical fit is recomputed from the supplied inputs.

Example (all table columns numeric except subject/dataset identities):

```sh
3dCCA -behav Memory,RT -nuisance_x Age,Motion -nuisance_y Age \
  -cca_pca_x 2 -mask mask.nii.gz -dataTableFile subjects.txt \
  -permute 99 -permute_seed 13 -permute_save separate.idx \
  -prefix separate.nii.gz
3dCCA -behav Memory,RT -nuisance_x Age,Motion -nuisance_y Age \
  -cca_pca_x 2 -mask mask.nii.gz -dataTableFile subjects.txt \
  -permute_load separate.idx -prefix separate_replay.nii.gz
```

Omit permutation controls entirely for a descriptive fit without mappings.

### CLI validation

`tests/pls_audit/test_cca_separate_cli.py --bin /absolute/path/to/3dCCA`
passes **22 numerical fixtures** in both macOS Make/GCC and CMake/Clang builds.
The frozen reference, protocol and tolerances (`rtol=1e-9`, `atol=1e-10`) are
unchanged. Cases cover either side omitted, both directions of unequal residual
dimensions, equal-rank distinct designs, common/nested/redundant designs,
near-overlapping spaces, explained/constant features, wide/PCA blocks,
zero/tied/unit roots and minimum residual dimensions. Checks cover roots,
identified coefficients/loadings, original-row scores and Grams, separate
normalization, noncontiguous voxel mapping/geometry, validity flags, text/JSON
agreement, exact/Monte Carlo maps and byte-identical replay output.

Negative checks cover both bases/designs, replay identities/settings/maps,
truncation/trailing bytes, old stream incompatibility, inference refusal for
every fixture, unsupported combinations, missing/duplicate/non-finite nuisance,
insufficient residual dimensions, zero residual blocks and output collisions.
All **19/19 CCA CTests** pass. After adding non-finite CLI rejection cases and
final help wording, the expanded CLI test was rerun successfully in both builds.
The saved pre-change binaries match **23 ordinary/common command cases per
build** exactly, including numerical tables, maps, normalized JSON and replay.
The expanded C1 CLI audit also passes ASan/UBSan with all ten command translation
units instrumented; linked AFNI/EISPACK/f2c/NIfTI libraries are not instrumented,
and LeakSanitizer is disabled on this macOS run.

The new Python audit is registered with CTest and `tests/scripts/test_3dCCA.py`.
No new installed or compiled source/target was introduced; existing Make and
CMake command targets both build. Logs and sanitizer artifacts are under
`/tmp/cca-c1-cli/`. Linux validation remains part of C3. No inference or
calibration completion is implied by descriptive fitting/replay validation.

## C1 separate-space C fit/score API — historical completed stage, 2026-12-07

**The numerical C API is implemented; C1 remains incomplete.**
`THD_cca_separate_fit`, `THD_cca_separate_scores` and NULL-safe
`THD_cca_separate_free` now live in `thd_cca.[ch]`. The distinct owned
`THD_cca_separate` type holds each block's nuisance rank, residual dimension,
full basis, residual coordinates, numerical/retained feature ranks, SDs,
weights and loadings, plus roots, direction flags, ambient union rank and
structural unit-root bound. It is not a `THD_cca_model` and cannot be passed
to existing projection/inference functions. Both nuisance designs may be
omitted independently; omission means intercept-only on that side.

The implementation follows the frozen contract below. It reuses normalized
nuisance-design construction, residual-coordinate exclusion, SVD/PCA checks
and coefficient/loading helpers. The legacy Householder complement loops were
extracted into one private helper without changing their arithmetic. C1
determines rank from the complete normalized design, then constructs its
complement with algorithm ID `normalized_design_svd_householder_v1`.
This differs from the reference's arbitrary SciPy null-space basis; validation
compares projectors, residuals and identified scores/coefficients, not raw basis
entries. Each side's retained left singular vectors are lifted into original
rows before their crossproduct is decomposed. Separate `sqrt(dx)`/`sqrt(dy)`
normalizations and paired signs are retained.

The union is ranked by directly decomposing `[Qx,Qy]`, avoiding the loss of
small singular values that a squared Gram matrix would introduce near
overlapping nuisance spaces. Dimensions are checked before reading input;
each dense array/SVD workspace is bounded to 256 MiB, including the union.
The fit owns all arrays after return. Scoring requires two caller-owned outputs,
uses local scratch, restores original row order and leaves fitted state unchanged.
There is no new-row nuisance projection, permutation testing or replay API for
this type, and no new `3dCCA` command option.

### C API validation

`tests/pls_audit/cca_separate_driver.c` is a non-installed numeric adapter,
registered in both platform Make and CMake. It destroys input buffers before
scoring, exports all owned state before/after, and requires repeated scores to
match exactly. `test_cca_separate_production.py` checks it against the frozen
reference and independent original-row QR nuisance/covariance-eigen fits.

Both macOS builds pass **24 numerical fixtures** and **14 negative adapter
cases**. These include the ten reference fixtures, explained/duplicate/constant
features, wide full-rank/PCA blocks, zero/tied/unit roots, minimum residual
dimensions, rank cutoffs, row-order/nuisance recoding, and almost-overlapping
nuisance spaces on both sides of the union-rank threshold. Comparisons retain
`rtol=1e-9`, `atol=1e-10`; maximum root errors are `2.03e-15` (Make/GCC) and
`2.56e-15` (CMake/Clang). Nonidentified individual directions are compared via
normalization/score crossproducts rather than arbitrary coefficient bases.

The C unit test checks compatibility with ordinary/common fits, ownership
contracts, invalid/oversized requests, **94 local fit allocation failures**
across ordinary/part/common/bipartial cases, and score-scratch failures.
ASan/UBSan passes for the unit test and all 24 adapter fixtures/14 negatives.
The SVD adapter is instrumented; linked EISPACK/f2c is not. LeakSanitizer is
disabled on this macOS run; explicit allocation counters check local cleanup.
Existing ordinary/common command outputs and replay streams match saved
pre-change binaries exactly in **23 cases per build**. All **18/18 CCA CTests**
pass, including the existing ridge, held-out, restricted, common-nuisance and
ordinary checks. `git diff --check` passes. Evidence is recorded in
`tests/pls_audit/cca_separate_implementation_manifest.json`.

```sh
make -C src 3dCCA thd_cca_unit thd_cca_separate_audit
cmake --build build/macos-arm64 --target 3dCCA thd_cca_unit \
  thd_cca_separate_audit --parallel 4
python src/pmolfese/tests/pls_audit/test_cca_separate_production.py \
  --driver /absolute/path/to/thd_cca_separate_audit --report REPORT.json
ctest --test-dir build/macos-arm64 -L 3dCCA --output-on-failure
```

The frozen reference protocol/implementation and previous external-reference
evidence are unchanged; MATLAB was not rerun for this C API stage. Logs and
reports are under `/tmp/cca-c1-c-api/`. No new null/FWER calibration or Linux
validation was run. Next are the native unequal-basis external inference gate,
a frozen fresh calibration protocol, and separately scoped CLI/replay support.
C2 held-out and M8d restricted combinations remain separate extensions.

## C1 separate X/Y nuisance designs — historical reference stage, 2026-12-07

**Completed reference stage; the subsequent C fit/score implementation is above.** This first stage freezes the
fitting and candidate inference algebra in
`tests/pls_audit/cca_separate_protocol.json` (`c1_separate_nuisance_reference_v1`,
SHA256 `709658177052f9d70ca977b297b97d8152bcef2bf01e2610548c75a563092a82`).
It adds a Python reference, numerical/negative audit, MATLAB adapter and CTest
registration. `3dCCA.c`, `thd_cca.[ch]`, existing command options and frozen
calibration protocols are unchanged. There are no new installed targets or
Makefile source/object lists in this stage; the Python audit also runs directly.

### Separate spaces, fitting and original-row scores

Inputs share the same ordered independent observations, with separate optional
numeric `Zx` and `Zy`. An omitted design means intercept-only on that side, so
part CCA is expressed by supplying only one design. Both supplied designs are
handled independently, including intercepts, centering/unit-normalizing nuisance
columns, rank determination and constant/redundant columns. As before, finite
float32 inputs are promoted to double, with rank tolerance `1e-10` and gap
tolerance `1e-6`; no thresholds change.

For side b, define `D_b=[1/sqrt(n), normalized centered Z_b]`, orthonormal
residual basis `Q_b`, and `d_b=n-rank(D_b)>=2`. Let `C_b=Q_b' centered(B)`.
Apply the existing relative explained-feature exclusion and prespecified
rank/PCA truncation separately. **Do not truncate, pad or pair residual rows**,
even when `d_x=d_y`: their axes need not describe the same subspace.
If `C_b=U_b diag(s_b) V_b'` on the retained support, solve:

```text
U_x' (Q_x' Q_y) U_y = L diag(rho) H'
A = sqrt(d_x) V_x diag(1/s_x) L
B = sqrt(d_y) V_y diag(1/s_y) H
X scores = Q_x C_x A             Y scores = Q_y C_y B
```

The scores retain original row order. Their crossproducts are `d_x I` and
`d_y I`, with cross-block crossproduct `sqrt(d_x*d_y) diag(rho)`.
Equivalently, use covariance denominators `d_x`, `d_y` and `sqrt(d_x*d_y)`
for XX, YY and XY. Score Pearson correlations equal the roots; weights have
minimum norm in the retained feature supports. Loadings are original-row
residual feature/score correlations, undefined for explained/constant columns.
The paired sign is anchored to the first largest absolute X weight.
These original-row residual scores are **not held-out nuisance projection**.

The ambient capacity is `rank([Q_x,Q_y])`, not `min(d_x,d_y)`.
The structural lower bound on unit roots is
`max(0,retained_x+retained_y-rank([Q_x,Q_y]))`; observed unit roots also block
inference under the existing rule. Common designs recover M8c fitting and
normalization, while intercept-only designs recover ordinary centered fitting.
This is not permission to replace existing ordinary subject-row permutation
streams with intercept-residual-coordinate streams.

### Candidate sequential inference and external-reference boundary

The reference permutes X's `d_x` residual coordinates, holding Y fixed. Complete
both canonical coefficient bases in their retained feature coordinates, remove
earlier modes, lift each permuted tail through its own Q, and refit in the
common original-row space without recentering. Use the existing sequential
log-Wilks statistic, identity-inclusive counts, closed testing, zero/tied/unit
guards and `64*eps` statistic tie policy. Exact maps must enumerate all `d_x!`
unique arrangements (bounded to 100000); Monte Carlo maps may repeat.
Invalid or failed fits/maps are never dropped or redrawn.

The reference bases use sign-oriented full SciPy SVD. A future production basis
algorithm must have its own identity; replay must bind **both** complete bases,
raw designs/names, ranks, ordered row/feature identities, PCA/tolerances and
permutation side/maps. Subject-row and existing common-nuisance streams cannot
be silently reinterpreted. Basis-dependent Monte Carlo results need not agree
under different rotations, even though observed fits do.

Independent homoscedastic Gaussian errors and fixed nuisance designs justify
residual-coordinate exchangeability under block independence at the global
null. Sequential partial-null validity still requires the remaining-block
independence assumptions and fresh calibration. Non-Gaussian independent rows
need not remain exchangeable after rotation. Exact numerical agreement is not
a statistical calibration result.

The pinned unmodified PermCCA commit
`f08f686c3cf47742320a0707e03effca8b896ebf` has only one `Sel` argument;
it cannot directly synchronize two supplied unequal-dimensional bases.
`cca_separate_permcca_reference.m` therefore distinguishes its native
separate-nuisance **fit-root** comparison from independent `nP=1` fits of every
supplied, lifted sequential tail. Those tail fits check the statistic/count
algebra against the external solver, **not its native unequal-basis permutation
loop**. Resolving that external inference gate remains explicit future work.

### Validation and next stages

Fixed seed `2026120723`; comparisons retain `rtol=1e-9`, `atol=1e-10`.
Ten continuous fixtures cover part CCA in both directions, both unequal-space
directions, equal-rank distinct nuisance spaces, ordinary/common designs,
nested designs, redundant/constant nuisance and separate residual PCA.
Independent original-row pivoted-QR nuisance regression plus feature covariance
eigen-whitening checks roots, weights, scores, normalization and loadings.
Separate eigen-whitened tail fits check every statistic and exact counts/p-values.
Additional guards cover nonfinite/empty/misaligned inputs, exhausted residual
spaces, explained/duplicate/constant features, tied PCA cuts, zero/tied/unit
roots, blocked closure, the ambient-capacity bound and invalid/exact maps.
Row-order and nuisance recoding invariance, ordinary/common compatibility and
a deliberately incorrect paired-residual-coordinate fit are also checked.

Reproduction (the external reference must have the pinned SHA recorded in the
manifest; MATLAB uses a canonical absolute reference directory):

```sh
python src/pmolfese/tests/pls_audit/test_cca_separate.py \
  --export-matlab /tmp/cca-c1-fixtures.mat --report /tmp/cca-c1-python.json
ctest --test-dir build/macos-arm64 -R '3dCCA:separate-nuisance-contract' \
  --output-on-failure
```

In MATLAB, add the audit directory to the path, then call
`cca_separate_permcca_reference(input_mat, output_json, pinned_reference_dir)`.
Evidence, source hashes and exact scope are recorded in
`tests/pls_audit/cca_separate_manifest.json`.

**Results:** all ten Python fixtures pass: 512 arrangements (312 exhaustive
arrangements across five small fixtures) and 1000 sequential statistics.
Maximum absolute discrepancy against independent covariance/eigen tails is
`6.31e-14`; inclusive counts and raw/closed p-values agree exactly. MATLAB
R2026a Update 3 executes the unchanged pinned PermCCA for all ten native
separate-nuisance fits and all 1000 supplied-tail fits; maximum tail-statistic
discrepancy is `2.63e-14`, with exact count/p-value agreement. This validates the
adapter scope described above, not native unequal-basis inference or calibration.
Both macOS `3dCCA` build targets are current (Make/GCC and CMake/Clang; no
production source recompilation needed). All **17/17 CCA CTests** and the Make
binary's existing common-nuisance CLI audit pass. `git diff --check` passes.
No Linux build or fresh null/FWER calibration was run. Local reports/logs are
under `/tmp/cca-c1-reference/`; the manifest retains their hashes and results.

At this reference stage, the next work was the separate-space C fit/score state
(now completed above). Remaining: resolve the
native unequal-basis external inference gate and freeze/run a fresh null/FWER
calibration protocol before exposing inference; then add table roles/options,
strict replay, outputs/help and Make/CMake integration. C2 held-out projection,
ridge and M8d restricted combinations require explicit separate extensions.
C1 remains incomplete and closes none of C3's release gates.

## M9a ridge objective and nested-tuning references — Completed stage, 2026-12-07

**Completed: objective/penalty contract, executable primal/dual references and
nested leakage/failure tests. M9a was still in progress at this stage.** This historical
stage added reference Python and test registration only; production sources and
binaries were unchanged. The subsequent frozen C ridge fit/project stage is
completed below, followed by the now-completed production nested and CLI/replay
stages. New ridge inference remains pending.

Frozen protocol: `tests/pls_audit/cca_ridge_protocol.json`, identifier
`m9a_ridge_nested_reference_v1`, SHA256
`9aa0e47a33dbd4f2e15f4f33b88a1c9a9b2cd6a9589a3f61e9766f91fb35c9c3`.
Seed `2026120719`; rank tolerance `1e-10`, gap tolerance `1e-6`;
reference comparisons use `rtol=1e-9`, `atol=1e-10`. The large-penalty limit
check separately uses relative error `1e-7` at alpha `1e8`, because it tests a
finite approximation to an asymptotic limit, not solver parity. Neither parity
tolerance was relaxed. C2's frozen sources/protocol remain unchanged.

### Objective, support and units

Use additive covariance ridge, following the objective and high-dimensional
reduction in [Tuzhilina, Tozzi and Hastie, sections 2.2–2.4](https://arxiv.org/html/2011.01650#S2.SS2).
The numerical scaling, support restrictions and validation choices below are
**this implementation's contract**, not asserted package defaults. Pyrcca's
[neuroimaging work](https://www.frontiersin.org/journals/neuroinformatics/articles/10.3389/fninf.2016.00049/full)
is broader context; its kernel/prediction penalties are not interchangeable
with this objective without an explicit mathematical conversion.

Start with finite float32 X/Y and optional common numeric Z, promoted to double.
Reuse C2 training-only centering, normalized nuisance design with intercept,
feature exclusion, estimability guards and numerical support. Set
`df = ntrain - rank(D) >= 2` (ordinary: `ntrain-1`). Optional PCA caps are fixed
before outcomes and fitted separately inside each training partition. No
feature standardization, PCA/mask/nuisance selection or tuning of modes occurs.
Retain the same SVD rank threshold and tied-PCA-cutoff rejection as C2.
Numerically discarded directions remain excluded even with positive ridge;
this is explicitly ridge on that retained support, not a promise to recover
arbitrarily ill-conditioned directions using a penalty.

Let R_X, R_Y be residual training matrices projected into their retained
orthonormal feature supports, with ranks r_X, r_Y. Define:

```text
Sxx = R_X' R_X / df     Syy = R_Y' R_Y / df     Sxy = R_X' R_Y / df
Mx  = Sxx + lambda_X I  My  = Syy + lambda_Y I
maximize a' Sxy b subject to a' Mx a = b' My b = 1
subsequent pairs: a_i' Mx a_j = b_i' My b_j = 0 (i != j)
```

Return `k=min(r_X,r_Y)` pairs and minimum-norm original-feature weights in the
retained supports. Both penalties may be zero; one-sided zero is also allowed.
Zero/zero must reproduce C2/classical CCA on the same training support, modulo
nonidentified tied/zero bases. This is not regression of Y on X.

The user-level/reference grid contains finite, nonnegative **dimensionless**
`alpha_X, alpha_Y`. For each training partition independently:

```text
tau_X = trace(Sxx) / r_X       tau_Y = trace(Syy) / r_Y
lambda_X = alpha_X * tau_X    lambda_Y = alpha_Y * tau_Y
```

Tau is the mean retained covariance eigenvalue, not a feature standard deviation,
maximum eigenvalue, or quantity estimated from validation rows. Lambda is in
numeric covariance/variance units; a crossproduct formulation must use
`df * lambda`. Reject unrepresentable physical/crossproduct penalties. The
retained-rank denominator makes appended zero features irrelevant and gives
alpha meaning relative to the fitted support's typical variance; ranks and
physical penalties may differ across folds and at refit, which must be recorded.
Whole-block rescaling X by c scales lambda_X by c² and weights by 1/c, preserving
scores up to the paired sign convention. Individual-feature rescaling is **not**
invariant: an isotropic penalty depends on the prespecified numeric coordinates,
particularly for heterogeneous behavior units. This slice introduces no automatic
standardization. These alphas are not a `[0,1]` covariance-shrinkage mixture or a
kernel ridge coefficient. Comparisons to other packages must match all of these
normalization choices first.

### Primal/dual equivalence, outputs and degeneracy

The primal solve takes the SVD of `Mx^(-1/2) Sxy My^(-1/2)` and back-projects
whitened vectors to original features. For thin residual SVDs
`R_b=U_b diag(s_b) V_b'`, the equivalent compact problem is:

```text
F_b = diag(s_b / sqrt(s_b² + df*lambda_b))
M   = F_X (U_X' U_Y) F_Y = L diag(theta) H'
A   = sqrt(df) V_X diag(1/sqrt(s_X²+df*lambda_X)) L
B   = sqrt(df) V_Y diag(1/sqrt(s_Y²+df*lambda_Y)) H
```

`cca_ridge_reference.py` implements feature-covariance eigen-whitening and a
separate row-Gram eigensolver, and the test adds a symmetric generalized
eigenproblem with off-diagonal Sxy blocks and block-diagonal Mx/My. It checks
stationarity, cross-block diagonalization and penalized orthonormality. All
three share the frozen C2 preprocessing; they are independent **ridge solves**,
not three independent nuisance/PCA implementations. Row-Gram eigenanalysis
squares conditioning; it uses the already-declared support rank and is a small
reference oracle. Prefer a stable thin-SVD production path without p-by-p voxel
covariances, with memory budgets and rank diagnostics validated separately.

Store **objective roots theta**, **actual training score Pearson correlations**,
**held-out signed correlations**, and weights/loadings as distinct quantities.
Penalized-unit normalization stays frozen; raw training scores generally have
variance below one and need not be mutually orthogonal. Do not renormalize them
to unit raw variance. Pair order follows descending objective roots; signs use
the largest-absolute original X weight (first feature index on ties), flipping
both members together. The reference's internal `rho` alias exists solely for
C2 metric adapter compatibility and means objective roots; it is not an output
label proposal. `support_intersection` counts the unregularized support
intersection, not forced unit ridge roots.

For zero/tie flags, first remove the trivial maximum ridge contraction:

```text
h = sqrt(e_X_max/(e_X_max+lambda_X)) * sqrt(e_Y_max/(e_Y_max+lambda_Y))
zero: theta_k/h <= rank_tol
tied: abs(theta_i-theta_j)/h <= gap_tol
```

Here e_b_max is the largest retained training covariance eigenvalue; h=1 at
zero ridge. This prevents uniformly large penalties alone from declaring all
roots zero or tied. This scale-aware ridge convention is explicit; it does not
change classical CCA flags. Missing/flagged modes, fewer than three test rows,
constant held-out scores and fit/projection failures keep C2 undefined-metric
flags and complete-fold coverage rules. A training score correlation of one is
not itself a failed held-out metric. Large **two-block** penalties approach
covariance-SVD/PLS directions under fixed scaling, while roots shrink and score
normalizations differ; no blanket PLS equivalence is claimed.

### Nested selection and leakage contract

1. Declare outer grouped complementary K-fold or a fixed `train`/`test` holdout
   before outcomes. For each outer-training parent, independently declare a
   complementary grouped inner K-fold plan, using **only that parent's rows**
   in original parent order. Explicitly map inner-local indices back to global
   row IDs. C2 unique-row, whole-unit, subject/resolved-source and minimum two
   train/test-unit rules apply at both levels. Unequal unit/fold sizes are allowed.
   No exclusions, custom arbitrary split lists, random split search, or plan
   generation based on outcomes is exposed. The Python reference uses already
   resolved opaque source identities; real file/row/schema binding remains a
   production integration gate.
2. Fix an ordered, nonempty grid of distinct `(alpha_X,alpha_Y)` pairs, fixed
   PCA caps and requested outer mode count. For **each candidate/inner fold**,
   refit means, nuisance coefficients/scales, exclusions, PCA, ranks, tau/lambda
   and ridge weights from inner training rows only. Project inner validation
   with that immutable state. Never preprocess the outer-training parent once
   and reuse those fitted transforms across its inner folds.
3. Score candidates by the **equal-inner-fold arithmetic mean of signed
   leading-mode held-out Pearson correlations**. All inner folds must be valid;
   any undefined/failed fold makes that candidate ineligible. Keep every score,
   flag/error and finite coverage count. Do not drop folds, use absolute/Fisher-z
   correlations, pool out-of-fold scores, reorder modes, or tune mode count.
   Select the **first declared grid entry within absolute 1e-12 of the greatest
   eligible mean**. This fixed tie rule is deterministic; it does not privilege
   stronger penalties or inspect outer scores.
4. Refit the selected pair **from scratch on all outer-training rows**,
   recomputing transforms and tau/lambda. Evaluate the outer test once. No eligible
   candidate means a retained failed outer fold. Failed selected refits or
   non-estimable outer nuisance projections also remain failed; never try another
   candidate using outer-test success/performance. Report selected grid index,
   physical penalties, all selection evidence and the final model/result.
5. Report outer per-mode metrics with C2 equal-fold complete coverage. Different
   outer folds can choose different penalties; no score pooling, mode matching,
   or global winner chosen from outer performance. A final deployment fit needs
   a future explicit contract; it is not produced here. Changing requested outer
   mode count must not change leading-mode tuning. Held-out X projection cannot
   inspect held-out Y (and vice versa).

These are descriptive association estimates, not prediction of Y from X,
confidence intervals or permutation p-values. Classical sequential inference
and M8d calibration do **not** transfer to fixed or tuned ridge CCA. Any future
inferential scope needs its own null/statistic and calibration, including full
nested retuning under each null rearrangement if tuning is part of the procedure.

### Completed validation and next gates

`tests/pls_audit/test_cca_ridge.py` and `cca_ridge_reference.py` provide:

- **60 primal/dual/generalized-eigen cases**, including ordinary/nuisance,
  prespecified PCA, both-wide blocks, duplicate/constant features, deficient Z,
  scalar, zero and tied roots; zero/zero and one-sided zero penalties.
- Analytic scalar roots versus Pearson correlations, penalized score variance,
  block-scale/zero-padding invariance, intentional feature-unit dependence,
  covariance/crossproduct df conversion and large-ridge directional limits.
- **40 outer-test X/Y/Z poisons** preserving all candidate inner scores,
  model fingerprints, coverage/selection and refitted outer model, plus
  **150 inner-validation poisons** preserving the candidate training state.
  Opposite-block projections are unchanged. Four ordinary/nuisance/full/PCA
  nested configurations match dual selections and fresh direct outer refits.
- Deliberately pooled centering/nuisance/PCA/tau/lambda, outer-score selection,
  wrong crossproduct penalty and row-weighted inner aggregation canaries;
  training-row changes do alter fitted state. Invalid grids/penalties/rows/
  identities/parent plans are rejected. Signed/tie/coverage rules, ineligible
  wide zero-ridge candidates, fixed/unequal folds, missing modes and retained
  all-candidate/outer-projection failures are tested.
- Four zero-ridge fits match each explicitly selected existing Make/CMake
  `3dCCA` binary; proposed ridge/tuning CLI options remain rejected. These are
  **existing classical compatibility checks, not production ridge validation**.

Evidence and deterministic per-case expected roots, penalty scales, training
score correlations and flags are recorded in
`tests/pls_audit/cca_ridge_manifest.json`. Maximum absolute comparison error in
the tested identifiable/parity quantities is **6.26e-13**, below the frozen
tolerances. Both build targets remain valid and CMake registers
`3dCCA:ridge-contract`; all **13** labeled CCA tests pass. No scientific source
or existing executable was changed, and neither sanitizers nor long null/FWER
calibration were rerun for this reference-only stage. Linux remains C3 work.

```sh
python src/pmolfese/tests/pls_audit/test_cca_ridge.py --report REFERENCE.json
python src/pmolfese/tests/pls_audit/test_cca_ridge.py \
  --bin /absolute/path/to/3dCCA --report COMPATIBILITY.json
ctest --test-dir build/macos-arm64 -R '^3dCCA:ridge-contract$' --output-on-failure
```

- [x] Freeze objective, numerical support, penalty units and output distinctions.
- [x] Build primal/dual/eigen references, analytic/limit cases and nested leakage/
      failure tests, with explicit existing-binary compatibility in both builds.
- [x] Implement owned C ridge fit/project state and stable factorization in
      `thd_cca`; validate every reference case, frozen transforms, extreme scales,
      allocations/cleanup and both builds **before tuning/CLI options**.
- [x] Implement production nested orchestration and immutable row/schema/parent/
      candidate-grid provenance; retain all selection evidence and validate
      leakage, failed candidates/refits and negative identity cases in both builds.
      File serialization/replay is completed in the CLI-stage record below.
- [x] Add scoped ridge/tuning CLI, output/help/examples and strict serialization/
      replay; preserve all C2/classical/M8d legacy cases.
- [ ] Define and independently calibrate any fixed/tuned ridge inference before
      exposing it; no inferential claim is required for descriptive fitting/CV.

## M9a frozen C ridge fit/project — Completed stage, 2026-12-07

**Completed: owned fixed-penalty fitting and immutable projection in `thd_cca`,
validated in macOS Make and CMake. M9a was still in progress at this stage.** No tuning,
CLI, ridge serialization or inference was added. Feature Order #3 records this
completed stage; #1 (M8d) and #2 (C2) remain completed for their declared scopes.
The frozen protocol and Python references above were not changed.

`THD_cca_ridge_fit`, `THD_cca_ridge_project` and `THD_cca_ridge_free` expose a
distinct owned `THD_cca_ridge` type. The fit retains training-only centering,
common-nuisance coefficients/estimable-design projector, exclusions, PCA basis,
ranks, penalty scales, penalized-unit weights and residual-feature loadings.
Caller training buffers can be destroyed immediately. Objective roots, actual
training Pearson correlations and raw score SDs are separate fields; the ridge
object is not a classical inferential model. Projection uses the frozen C2
row-local transform with dimension/finite-value/estimability checks, no refit or
held-out recentering, and no access to the opposite held-out block.

The solve uses compact retained singular factors without voxel-square covariance
storage. It forms the cross-product of training left singular vectors weighted
by ridge shrinkage factors, divides out their maximum product before SVD, and
restores that product only for objective roots. This preserves zero/tied-root
identification under strong penalties. `hypot` denominators and score norms,
plus separately standardized training score correlations, avoid unnecessary
squaring/underflow. Zero/zero and one-sided-zero penalties retain the frozen
support/minimum-norm policy. Unrepresentable covariance/crossproduct penalties
fail explicitly. Classical callers continue through their original arithmetic.

`cca_ridge_driver.c` and `test_cca_ridge_production.py` substitute C fit/project
calls into the unchanged reference harness; SciPy primal, dual and generalized
eigen/KKT checks remain independent oracles. Nested fold/grid/metric orchestration
in this harness is **reference Python, not production C tuning**. Each adapter
call overwrites caller training buffers and verifies all owned state before and
after batch and reversed single-row projection.

Completed checks:

- **60** ordinary/nuisance/PCA/wide/deficient/tied/zero/scalar reference cases,
  including penalized constraints, coefficient/subspace agreement, raw training
  score correlations/loadings, scale/df conversions and large-ridge limits.
- **40 outer-test and 150 inner-validation poisons**, all four nested reference
  configurations, opposite-block isolation, pooled-transform/penalty canaries,
  candidate failure/coverage rules and fresh outer-training refit comparisons.
  Each build ran **9,600 adapter calls and 3,201 fitted-state comparisons**.
- Frozen tolerances remain `rtol=1e-9`, `atol=1e-10` (the previously frozen
  large-ridge directional-limit comparison retains its separate tolerance).
  Maximum projection-versus-formula error: **1.14e-13 Make**, **5.69e-14 CMake**.
  Overall absolute maxima across all quantities also include large physical
  penalty values: **2.39e-7 Make**, **3.58e-7 CMake**; these pass the relative
  tolerance and are not score errors.
- C unit guards cover invalid controls/shapes/nonfinite data, nonestimable new Z,
  excluded features, projection scratch failure, all **37** local fit-allocation
  failures with zero outstanding allocations, block scales `2^-80`/`2^80`, and
  finite `alpha=1e300` scores/roots/correlations without artificial degeneracy.
- All **14 CCA test entries** pass in both builds: the new production ridge test
  was invoked directly with a report; CTest ran the other 13, and those same 13
  commands were rerun against explicit Make binaries.
- Per build, **37 exact pre-change classical/partial/M8d comparisons**, plus
  **five C2 evaluation records** (ordinary/nuisance × full/PCA and fixed holdout)
  with byte-identical fresh output and strict replay. Existing positive,
  negative and replay suites remain green.
- The full 9,600-call harness and unit/allocation suite also pass Clang
  AddressSanitizer/UndefinedBehaviorSanitizer. Authored CCA/linear-algebra code
  and adapters were instrumented; linked EISPACK/f2c was not. LeakSanitizer was
  disabled on macOS; explicit local allocation counters check cleanup.

The non-installed audit target is registered in both build systems. Evidence,
source/binary hashes, sanitizer scope and commands are in
`tests/pls_audit/cca_ridge_implementation_manifest.json`.

```sh
make -C src 3dCCA thd_cca_unit thd_cca_ridge_audit
cmake --build build/macos-arm64 --target 3dCCA thd_cca_unit thd_cca_ridge_audit --parallel 4
python src/pmolfese/tests/pls_audit/test_cca_ridge_production.py \
  --driver /absolute/path/to/thd_cca_ridge_audit --report RIDGE.json
ctest --test-dir build/macos-arm64 -L 3dCCA --output-on-failure
```

**Next gate at this historical stage (completed below):** implement production
grouped inner evaluation, ordered candidate
selection and fresh outer refits, binding row/schema/parent-fold/grid identities
and retaining every candidate/failed-refit decision. Validate the frozen leakage,
coverage/tie/sign and negative provenance cases in both builds before CLI/replay.
Long null/FWER calibration was not rerun; fixed/tuned ridge inference needs its
own contract and calibration. Linux validation remains C3 work.

## M9a production nested tuning and provenance — Completed stage, 2026-12-07

**Completed: production grouped nested tuning, fresh outer refits, metrics and
immutable row/schema/source/parent/grid binding. M9a was still in progress here;
CLI/help/serialized output/replay were completed in the subsequent stage below.
Inference is not part of either stage.**
Feature Order #3 and the milestone overview reflect this completion. The frozen
M9a/C2 protocols and reference solvers/tests remain unchanged.

`THD_cca_ridge_nested_evaluate`, `_check`, `_project` and `_free` in
`thd_cca_io` compose the validated ridge fit/project API. `thd_cca` adds
`THD_cca_ridge_metrics` and `THD_cca_ridge_select`; existing classical arithmetic
and metric/aggregation rules are unchanged. Production behavior is:

- Copy/validate the outer C2 input snapshot before fitting: finite matrices,
  ordered row/table/subject/unit/fold identities, resolved source selections,
  common grid/affine, schemas, nuisance values and all evaluation controls.
- Require exactly one explicitly named inner plan per outer-training parent,
  in declared outer-fold order. Inner row IDs must exactly equal that parent's
  training rows in original order. Build complementary local fold indices with
  `THD_foldplan_from_assignments`, map them through the parent to global rows,
  preserve whole units and require two train/test units at both levels. Outer
  subject/source constraints inherit through those units. Fixed outer holdout,
  grouped K-fold and unequal unit/fold sizes are supported; inner fixed splits,
  exclusions and independently relabeled inner units are not.
- Copy the ordered distinct finite nonnegative alpha grid and every parent row,
  assignment and level label. Fit each candidate independently on each inner
  training set, including nuisance/PCA/tau/lambda. Retain all models, raw scores,
  signed leading-mode metrics, flags, coverage counts and error/status records.
- Find the greatest complete equal-inner-fold signed mean, then select the first
  declared candidate within `1e-12`. Missing/undefined/failed folds make that
  candidate ineligible. All-ineligible selection is `selected=-1`, never an
  arbitrary fallback. The generic shared candidate search's fallback policy is
  not used. Requested outer mode count does not influence selection.
- Freshly refit only the selected pair on all outer training rows. Failed refits
  and outer projections remain failed with NaN metrics and explicit flags;
  failed projection retains its fitted model. Never try another pair based on
  outer-test success/performance. Aggregate outer metrics only with complete
  equal-fold coverage, retaining every failed/undefined outer result.
- Check the full current binding without fitting or mutating a result. Changed
  rows, values, schema order, source/geometry, controls, parent membership/order,
  inner labels/order and grid values/order reject reuse. Bound projection names
  either an inner candidate/fold or the selected outer fit explicitly; it checks
  exact held-out row/schema/Z labels. New values may be projected without
  changing stored scores/selection; no implicit candidate/parent fallback.

Results own their entire state and survive destruction of all caller buffers,
labels and sample sets. Each dense allocation is bounded to 256 MiB, as are the
separate total inner-index and trial-record budgets. Stored model/score memory
still scales with the number of candidates and folds; 256 MiB is **not** a total
resident-memory cap for a complete nested result. Orchestration allocation
failure aborts cleanly; numerical fitting/projection failure is retained as
scientific trial evidence. No final deployment model or tuned inference is
created. The adapter JSON/text is test-only, not a public replay format.

Completed validation in explicit macOS GCC Make and Clang CMake builds:

- **274 adapter calls, 208 reference comparisons and 12,996 fitted-model
  comparisons per build.** Four ordinary/nuisance/full/PCA configurations match
  independent primal and dual reference selection, all candidate metrics and
  fresh outer refits. All transforms, ranks, scales, objective roots, actual
  training correlations, identified weights and held-out scores are checked.
- **40 outer-test X/Y/Z poisons** preserve target-parent inner evidence,
  selection and refit; **150 inner-validation poisons** preserve target-trial
  training state and opposite-block scores. Pooled parent fitting/penalty scales
  are detectable. Caller storage is freed before bound projection, and complete
  model snapshots remain unchanged after projection.
- Fixed/unequal/reordered parents, missing outer modes, mode-independent tuning,
  signed selection, near ties relative to the true maximum, complete coverage,
  ineligible wide zero-ridge candidates, unrepresentable physical penalties,
  all-candidate failure and nonestimable outer Z without fallback pass.
- **68 negative input/provenance/projection cases** cover misalignment, duplicate
  schemas/rows/grid pairs, bad parents/inner membership, split units, missing or
  duplicate levels, invalid penalties/controls, subject/source leakage, changed
  numeric inputs/schemas/geometry/folds/grid and wrong bound projection requests.
  Resolved aliases and new correctly labeled projection values remain valid.
- Every **938 local evaluation-allocation** and **636 provenance-check allocation**
  failure returns cleanly without outstanding local allocations. Injected inner,
  selected-refit and all-candidate fit failures retain correct coverage/status.
  Exact fit-call counts prove no fallback or fitting during provenance checks.
- The entire nested harness, allocation/failure tests and numerical unit suite
  pass AddressSanitizer/UndefinedBehaviorSanitizer. Authored target sources are
  instrumented; linked AFNI MRI/EISPACK/f2c libraries are not. LeakSanitizer is
  disabled on macOS; local allocation accounting separately checks cleanup.
- Frozen `rtol=1e-9`, `atol=1e-10` remain unchanged. Maximum absolute nested
  comparison error is **3.64e-11 Make**, **3.28e-11 CMake/ASan**.
- All **15 CCA test entries** pass per build: the new nested entry runs directly
  with its report/allocation driver; CTest runs the other 14, and the same 14
  commands run against explicit Make executables. This includes the prior
  60-case ridge fit/project and full classical/C2/M8d regression suites.
- **37 legacy comparisons per build** preserve exact numerical/map/table/replay
  output. Only the independently verified AFNI release stamp changes from
  `AFNI_26.3.13` to `AFNI_26.3.16` after rebuilding the previously merged upstream
  sources; no numerical fields are normalized. **Five C2 evaluation records per
  build** retain byte-identical fresh output and strict replay.

Both build systems register non-installed `thd_cca_ridge_nested_audit` and
`thd_cca_ridge_nested_alloc` targets; CMake adds `3dCCA:ridge-nested`. Evidence,
source/binary hashes and validation scope are recorded in
`tests/pls_audit/cca_ridge_nested_manifest.json`.

```sh
make -C src 3dCCA thd_cca_ridge_nested_audit thd_cca_ridge_nested_alloc thd_cca_unit
cmake --build build/macos-arm64 --target 3dCCA thd_cca_ridge_nested_audit thd_cca_ridge_nested_alloc thd_cca_unit --parallel 4
python src/pmolfese/tests/pls_audit/test_cca_ridge_nested.py \
  --driver /absolute/path/to/thd_cca_ridge_nested_audit \
  --alloc-driver /absolute/path/to/thd_cca_ridge_nested_alloc --report NESTED.json
ctest --test-dir build/macos-arm64 -L 3dCCA --output-on-failure
```

**Next gate at this historical stage (completed below):** expose this bounded
ridge/nested scope through `3dCCA` CLI options,
help/examples and strict serialized output/replay, including all candidate
selection evidence and failures. Validate positive, negative, cross-scope and
legacy replay cases in both builds. Fixed/tuned ridge inference still requires
its own contract and full-retuning calibration; no long null/FWER calibration
was rerun here. Linux and public-data/release validation remain C3 work.

## M9a CLI, serialized nested evaluation and replay — Completed, 2026-12-07

**M9a and Feature Order #3 are completed for the frozen fitting/nested held-out
scope.** Feature Orders #1 (M8d) and #2 (C2) remain completed. The public entry
point uses `-ridge_plan FILE` with C2's explicit outer grouping/fold/row controls;
`-ridge_load FILE` verifies a prior record. This exposes the validated evaluator,
without changing ridge arithmetic, preprocessing, selection or frozen protocols.
A single candidate uses the same complete inner-coverage contract. No final
all-row deployment model or ridge inference is implied by this completion.

The versioned whitespace plan contains `3dCCA_RIDGE_PLAN 1`, parent/candidate
counts, ordered `(alpha_x, alpha_y)` pairs and one explicitly named inner plan
per outer-training parent. Each parent declares its row count, ordered inner
levels and exact `(row_id, inner_assignment)` pairs in original table order.
Parent names equal outer test-fold labels (`test` for fixed holdout). The reader
rejects unknown versions, malformed/nonfinite/negative counts or penalties,
NUL/overlong tokens, incomplete input and trailing content before fitting/output.
Shared validation then rejects invalid grids, parent order/membership, schema,
folds and split units. CLI bounds are 128 parents/candidates/inner levels,
255-byte tokens and 262144 total parent rows, in addition to the numerical
API's separate allocation limits. Model/score storage is not a total 256 MiB cap.

`PREFIX.cca_ridge.json`, format `3dCCA_RIDGE_NESTED` version 1, contains the
analysis float32 inputs, source selections/grid/affine, row/unit/fold/schema
identities, numerical controls, ordered grid, all inner models/raw scores,
metrics/flags/errors, candidate means/coverage, selected indices and fresh outer
refits/scores/aggregate coverage. Serialized models retain nuisance/PCA state,
penalty scales/units, objective roots, training Pearson correlations, score
standard deviations, weights/loadings and exclusions. Undefined values are null
with reasons; failed candidates, absent selections and failed outer projections
remain explicit. Outer and inner row indices are global zero-based input rows.

Replay freshly evaluates the supplied inputs, serializes the result to a
bounded-chunk comparison stream, and checks exact bytes through EOF before
creating output. It does not deserialize untrusted executable model state or
accept cross-build tolerances. `-eval_load`, cluster/permutation controls and
ridge replay cannot cross scopes. Normalized source aliases remain compatible.
The executable/help release is M9a; the classical JSON `program_version` stays
C2 as its compatibility marker, and C2 evaluation stays format version 1.

Completed validation with explicit GCC Make and Clang CMake executables:

- **634 public CLI commands per build:** **207 reference comparisons** and
  **12,932 fitted-model comparisons**, **204 exact replays**, and **226 negative
  cases**, including **172 individual serialized-token mutations** preserving
  all other bytes. Positive/negative counts exclude the separately executed
  three help examples and the explicit reverse cross-scope C2 rejection.
- **40 outer-test and 150 inner-test X/Y/Z leakage perturbations** preserve the
  appropriate training transforms and selection state. Primal/dual comparisons,
  fixed/unequal/reordered folds, missing modes, scalar ties, wide zero-ridge
  ineligibility, failed candidates and outer projection no-fallback all pass.
- Complete public CLI suite passes ASan/UBSan as well. Authored CLI/CCA target
  sources are instrumented; linked MRI/EISPACK/f2c libraries are not.
  LeakSanitizer is disabled on macOS; existing allocation-accounting tests pass.
- **All 16 CCA entries pass in both builds.** Existing nested tests retain
  injected selected-refit/all-candidate failures, no-fallback fit counts, all
  938 evaluation and 636 binding allocation failures, and negative provenance.
  The C2 help harness initially included newly appended Example 6 commands;
  restricting it to Example 5 fixed that test-only assumption. CMake's other
  15 entries passed on the first run, followed by the corrected C2 entry;
  Make resumed at that entry after its preceding successful entries.
- **23 classical/partial and 14 M8d legacy cases per build** preserve all
  output and replay bytes against pre-change executables, with no normalized
  fields. **Five C2 records per build** retain exact fresh output and replay.
- Frozen tolerances remain `rtol=1e-9`, `atol=1e-10`. Maximum absolute comparison
  error is **3.64e-11 Make**, **3.28e-11 CMake/ASan**. Both protocol hashes are
  unchanged. Three new help examples with full data/inner-plan tables execute
  successfully, including exact tuned replay; all prior examples remain tested.

Evidence and source/binary/log hashes are in
`tests/pls_audit/cca_ridge_cli_manifest.json`. CMake registers `3dCCA:ridge-cli`;
the same Python harness accepts the explicit Make executable:

```sh
make -C src 3dCCA pmolfese/tests/bin/thd_linproj_unit
cmake --build build/macos-arm64 --target 3dCCA thd_linproj_unit --parallel 4
python src/pmolfese/tests/pls_audit/test_cca_ridge_cli.py \
  --bin /absolute/path/to/3dCCA --report RIDGE_CLI.json
ctest --test-dir build/macos-arm64 -L 3dCCA --output-on-failure
```

**Remaining:** C3 Linux Make/CMake, pinned public-data comparison and release
review. C1's nuisance/unequal-space reference contract and C fit/score API are
now recorded above; CLI/inference/calibration remain pending. Fixed/tuned ridge
inference needs an explicit null/full-retuning
contract and independent calibration. No long classical or ridge null/FWER
calibration was run for this CLI/serialization stage.

### Standalone nuisance projection imported from MakeItSo — Completed

`thd_linproj.c/.h` extract `THD_linproj_*` from local MakeItSo commit
`f6f701f97f6613c4b85644a0f504d67ccc28d132` without importing Picard's frontend or
replacing current shared regression code. The implementation calls the current
`THD_svd_prepare(..., THD_SVD_NATIVE, ...)` directly, equivalent to the existing
regression compatibility wrapper used on MakeItSo. It preserves the supplied-Z
span, relative rank, minimum-norm recovery, two-pass projection, numerical-zero
policy, active row-major strides and borrowed-workspace ownership contract.
An additional capacity check rejects overflowing response/coefficient extents
before allocation, including identity plans.

Both build definitions include the non-installed `thd_linproj_unit` target;
Make also builds `thd_linproj.o` independently. Imported/expanded tests pass in
GCC, Clang and ASan/UBSan: redundant and wide Z, exact minimum-norm coefficients,
no implicit intercept, identity projection, in-place/idempotent projection,
small directions at both rank cutoffs, independent workspaces/active strides,
nonfinite/invalid inputs, four local allocation-failure paths and size overflow.
Existing CCA transforms remain on their previously validated implementation.
When Picard is brought over, it should include this header and remove its local
duplicate projection definitions. No other MakeItSo code was merged.

### Three ridge CLI examples

The following examples are also printed and executed from `3dCCA -help`.

```text
6a. Single prespecified penalty pair, fixed held-out evaluation ~2~
Create ridge_table.txt (each image is a subject map on the same grid):
  ID Subj Unit Holdout Memory RT InputFile
  r01 s01 s01 train 11 505 s01.nii.gz
  r02 s02 s02 train 15 480 s02.nii.gz
  r03 s03 s03 train 12 521 s03.nii.gz
  r04 s04 s04 train 18 467 s04.nii.gz
  r05 s05 s05 train 14 492 s05.nii.gz
  r06 s06 s06 train 20 451 s06.nii.gz
  r07 s07 s07 train 16 509 s07.nii.gz
  r08 s08 s08 train 22 438 s08.nii.gz
  r09 s09 s09 test  13 499 s09.nii.gz
  r10 s10 s10 test  21 460 s10.nii.gz
  r11 s11 s11 test  17 486 s11.nii.gz
  r12 s12 s12 test  19 472 s12.nii.gz
Create ridge_one.txt:
  3dCCA_RIDGE_PLAN 1
  1 1
  1 1
  test 8 2
  innerA innerB
  r01 innerA
  r02 innerA
  r03 innerA
  r04 innerA
  r05 innerB
  r06 innerB
  r07 innerB
  r08 innerB
Run:
  3dCCA -dataTableFile ridge_table.txt -behav Memory,RT -mask group_mask.nii.gz \
    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed -eval_modes 1 \
    -cca_pca_x 2 -cca_pca_y 2 -ridge_plan ridge_one.txt -prefix ridge_one
A single candidate still needs valid inner coverage in this nested protocol.
With repeated rows, use a grouping unit containing all dependent observations.
These small tables illustrate syntax, not recommended sample sizes.

6b. Tune a predeclared grid using only the eight training subjects ~2~
Use ridge_table.txt above. Create ridge_grid.txt with the same parent rows:
  3dCCA_RIDGE_PLAN 1
  1 3
  0.01 0.1
  0.1 0.01
  1 1
  test 8 2
  innerA innerB
  r01 innerA
  r02 innerA
  r03 innerA
  r04 innerA
  r05 innerB
  r06 innerB
  r07 innerB
  r08 innerB
Run:
  3dCCA -dataTableFile ridge_table.txt -behav Memory,RT -mask group_mask.nii.gz \
    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed -eval_modes 1 \
    -cca_pca_x 2 -cca_pca_y 2 -ridge_plan ridge_grid.txt -prefix ridge_tuned
Read parents[0].selection_mean/count and selected (zero-based grid index),
then parents[0].outer.values/flags. Outer results did not choose the penalty.
For grouped outer K-fold, use -eval_order and supply a separate explicit inner
plan block for each outer test-fold name, excluding its held-out rows.

6c. Verify the complete tuned result ~2~
  3dCCA -dataTableFile ridge_table.txt -behav Memory,RT -mask group_mask.nii.gz \
    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed -eval_modes 1 \
    -cca_pca_x 2 -cca_pca_y 2 -ridge_plan ridge_grid.txt \
    -ridge_load ridge_tuned.cca_ridge.json -prefix ridge_verified
Success writes identical ridge_verified.cca_ridge.json. Keep the original JSON
unchanged, including formatting. Changed inputs, parent rows, grid order,
computed state, truncated files or appended bytes reject replay before output.
```

## C2 held-out contract and leakage reference — 2026-12-06

**Status: completed for the ordinary/common-nuisance fixed/grouped evaluation
scope, including CLI/help and serialized output/replay (2026-12-07).** The
records below preserve the reference-first sequence; statements about pending
CLI work in historical stage records describe that stage, not current status.
Do not reuse a permutation residual-row basis as a transform for new observations.

The frozen protocol is `tests/pls_audit/cca_heldout_protocol.json`, identifier
`c2_heldout_reference_v1`, SHA256
`572fae93707018a7befffe5e334bfee3cff151c69d34d4773d74eccb63fa4c1c`.
It fixes seed `2026120614`, rank tolerance `1e-10`, gap tolerance `1e-6` and
comparison tolerances `rtol=1e-9`, `atol=1e-10` before the numerical checks.
The executable reference is `tests/pls_audit/cca_heldout_reference.py`; the
independent comparisons and leakage/negative cases are in
`tests/pls_audit/test_cca_heldout.py`. These files define the initial ordinary
and common-nuisance scope, not new inferential calibration.

### Split and input contract

- Support prespecified fixed holdout and explicit complementary grouped K-fold.
  Require unique nonempty row IDs, grouping-unit labels and ordered fold labels;
  all rows of a unit belong to one fold. Training rows are the complement of the
  held-out fold; each K-fold row is tested exactly once. Fixed holdout uses the
  labels `train` and `test`. Preserve original row order within each partition.
- Require at least two training and two held-out units per split. Known subject
  and resolved dataset-selection identities cannot cross units, including units
  assigned to the same fold. Repeated identities within a unit are allowed.
  Resolve path aliases and sub-brick identities in the shared I/O layer;
  opaque IDs in the reference do not detect copied images or unknown relatedness.
  The caller must supply a grouping unit covering all known dependence.
- Unequal unit sizes are allowed for evaluation. Fitting and within-fold Pearson
  correlations weight rows equally; aggregation weights folds equally. This
  estimates row-weighted association on the declared splits, not an equal-unit
  estimand. It neither extends M8d exchangeability nor yields inferential p-values.
- Fix feature schema/mask, nuisance schema, PCA caps and requested mode count
  before evaluation. A prespecified anatomical mask is acceptable; data-derived
  variance/feature selection, rank decisions and PCA belong inside training.
  No full-data filtering, imputation, scaling, mode matching or parameter search.
  Masks/caps selected using outcomes require a future nested selection contract.
- X/Y and common numeric row nuisance Z enter as float32, then use double
  arithmetic, matching existing ordinary/M8c input precision. Independent
  M8d cluster-C double-precision and role-saturated projection adapters need
  separate validation. Require finite inputs and matching rows/schema; do not
  silently drop rows. Training residual dimension must be at least two.

The C implementation now reuses `THD_foldplan_from_assignments` (or the shared
fixed-holdout constructor) and the sampleset identity snapshot for resolved
source selections. Generic fold validation alone is insufficient:
C2 adds whole-unit, identity and minimum-unit guards. Inner plans must use only
outer-training rows and local indices mapped back to that partition. The test
suite exercises that boundary, without implementing tuning or candidate search.

### Frozen nuisance, PCA and score transforms

For training indices T with n rows, save feature means mu_X and mu_Y. For each
nuisance column save its training mean mu_Z and centered Euclidean norm s_Z
(use scale 1 for an exactly constant column; retain the schema coordinate).
Construct `D_T = [1/sqrt(n), (Z_T - mu_Z)/s_Z]`. Its SVD pseudoinverse uses the
frozen relative rank threshold. Fit

```
B_X = pinv(D_T) (X_T - mu_X)
B_Y = pinv(D_T) (Y_T - mu_Y)
R_X = (X_T - mu_X) - D_T B_X
R_Y = (Y_T - mu_Y) - D_T B_Y
```

Save the design row-space projector as well as the coefficients. A new design
row must lie in the training design row space within
`rank_tol * max(1, norm(row))`; otherwise reject it as non-estimable. Thus
rank-deficient duplicate/constant nuisance columns are allowed when held-out
rows preserve the fitted relations; unseen categories or newly varying constant
columns are rejected. Extrapolation along an estimable direction is permitted
without clipping. Separate X/Y nuisance designs remain C1 work.

Fit CCA to the training residuals only. Freeze explained/constant feature masks,
PCA bases and singular values, numerical/retained ranks, original-feature CCA
weights, training correlations, degeneracy flags and joint signs. An excluded
training feature stays excluded even if it varies in held-out data. Covariance
normalization is `n-1` for ordinary CCA or `n-rank(D_T)` with nuisance; use that
training normalization for saved weights and every subsequent projection.
A tied PCA truncation boundary fails the fold. Order modes by training rho and
choose each joint sign using the first largest-magnitude training X coefficient.
No training-row Q matrix is applied to new rows.

For held-out indices H, construct D_H using the saved n, mu_Z and s_Z, then

```
U_H = ((X_H - mu_X) - D_H B_X) A
V_H = ((Y_H - mu_Y) - D_H B_Y) B
```

Apply the frozen feature exclusions before multiplying. Ordinary CCA uses
training means with no nuisance subtraction. X projection takes only X and
optional Z; it cannot inspect held-out Y, and vice versa. No refitting,
held-out centering, rescaling, sign selection or score alignment is allowed.
Projection must be invariant to batching, row order and unrelated extra rows.

### Evaluation, failures and future output provenance

Report **signed Pearson correlation of paired frozen scores**, per fold and
prespecified training-ranked mode (initial default one mode). Center scores only
inside the scalar correlation calculation, leaving projected score arrays
unchanged. This is association between two projected blocks; it is not X-to-Y
prediction, RMSE or a permutation hypothesis test.

Require at least three held-out rows and two held-out units for a defined
correlation. Mark unavailable, training-zero, training-tied, too-small and
constant-score modes explicitly undefined. Reference flag bits are respectively
1, 2, 4, 8 and 16; the C metric API preserves these meanings. Bit 32 marks a
failed fit/projection with a separate fold status and diagnostic. Retain training structural-unit-root warnings; a unit training root
alone does not invalidate an independently held-out score association. Do not
claim individually identifiable directions for tied modes.

Aggregate by the unweighted arithmetic mean of signed correlations for the same
training-rank ordinal, only if **every planned fold is valid** for that ordinal.
Report coverage and every fold, including failures; missing/undefined folds make
the aggregate undefined rather than being silently discarded. This summary does
not establish cross-fold mode identity or stability. Do not pool out-of-fold
scores into one correlation, take absolute correlations, choose held-out signs,
or attach Fisher/parametric intervals or p-values.

The owned production result now binds row/source IDs, unit/fold membership and
train/test indices to each model; it records the protocol/version, feature and
nuisance schema, fixed controls/tolerances, training counts/df/ranks, transform
state, scores, mode flags, failure reasons and aggregate coverage. The current
reuse check rejects changed bindings, including numeric values;
serialization and file replay remain pending. The original Python reference
fingerprints numerical state for leakage checks; the C result owns the full
input snapshot, fold models, scores and coverage. A public serialized model
is not yet built.

### Completed checks and remaining implementation gates

The frozen synthetic fixture has 48 rows, X with four features, Y with three,
Z with two, and 16 three-row units in four folds. Additional analytic fixtures
cover exact ties/zero roots, constant/explained features, rank loss, negative
held-out associations, non-estimable nuisance and aggregation traps.

- [x] Independent pivoted-QR nuisance regression plus covariance-eigen CCA:
      16 ordinary/nuisance, full/PCA, four-fold training and new-row comparisons.
- [x] Forty separate held-out X/Y/Z perturbations leave the target fold's
      complete fitted state unchanged; opposite-block scores remain unchanged.
      Training-row perturbations change state. Other folds may legitimately
      change because the perturbed rows are training data there.
- [x] Batch/reorder/subset/extra-row projection invariance, frozen exclusions,
      nuisance estimability and invalid matrix/plan guards; ten invalid identity
      or fold cases; fixed and unequal-size grouped splits; outer-test isolation
      from inner fits.
- [x] Deliberately pooled mean/nuisance/PCA, held-out recentering/sign selection
      and pooled-score correlation calculations disagree with the contract.
      Undefined modes, failed folds and coverage are retained explicitly.
- [x] Compare the reference's training fits/weights/scores to 16 existing
      `3dCCA` fits in each macOS Make and CMake build; run the registered CMake
      CCA suite. This checks training compatibility, not a production C2 path.
- [x] Implement owned frozen training/project state in `thd_cca`, including
      nuisance coefficients, column-count guards, exclusions, estimability and
      existing training mode flags; compare C training/held-out scores to the
      frozen reference in both builds. Semantic schema binding remains below.
- [x] Run C fitting/projection through the leakage suite, caller-buffer ownership
      and allocation-failure tests, ASan/UBSan and exact legacy replay checks.
- [x] Integrate checked grouped fold plans and source/row/schema/geometry
      binding; implement C signed metrics, complete-fold aggregation and owned
      model/result provenance; repeat integrated leakage/negative cases in both
      builds with allocation/cleanup and sanitizer checks.
- [x] After those gates, add CLI/help/examples and serialized output/replay
      tests in both builds, including positive, negative and legacy replay cases. Nested tuning, M8d role-design adapters, stability/intervals and
      inferential evaluation are separate extensions.

Reproduce the reference and current training-compatibility checks with
`python test_cca_heldout.py --bin /absolute/path/to/3dCCA --report REPORT.json`
from `tests/pls_audit`; omit `--bin` for reference-only checks. CMake registers
`3dCCA:heldout-contract` when NumPy/SciPy are available. Validation evidence is
recorded in `tests/pls_audit/cca_heldout_manifest.json`. The existing M8d exact
references and frozen null/FWER protocol are unchanged. The registered exact
reference regression ran; the long null/FWER calibration was not rerun for
this documentation/reference-only stage.

### C2 frozen C training/project state — Completed, 2026-12-06

`thd_cca.h/.c` now expose `THD_cca_train_fit`, `THD_cca_train_project` and
`THD_cca_train_free`, with owned `THD_cca_train` and per-block
`THD_cca_transform` state. Inputs are training X/Y and optional common numeric
Z, plus fixed PCA caps and rank tolerance. The fitter stores training means,
nuisance scales/coefficients and design row-space projector, exclusions,
residual PCA factors/singular values, ranks, canonical weights and training
mode flags. Caller buffers may be destroyed after fitting. No training row
basis or input pointer is retained.

The existing CCA fitter supplies the numerical decomposition. Its internal
extension accepts the training residual df independently of the number of
physical residual rows, and transfers PCA factors only to the new C2 path.
Legacy ordinary and permutation residual-coordinate entry points retain their
previous arithmetic. New frozen models have zero residual offsets in their
embedded `THD_cca_model`; raw training means belong to the transform. The
ordinary `THD_cca_project` rejects these embedded residual models, preventing
accidental projection without nuisance subtraction.

Projection accepts one block, actual feature/nuisance column counts and new
rows. It applies saved coefficients and exclusions, rejects nonfinite values
(including excluded features) and non-estimable nuisance rows, and never
refits or recenters on held-out data. Numeric dimension checks do not establish
semantic feature identity: preserving column order is still the caller's
responsibility until the next I/O/provenance stage. All allocations have local
cleanup paths; dimensions and multiplication sizes are checked before access.
Each dense array/workspace is bounded at 256 MiB, using thin SVD rather than a
voxel-square covariance. Projection scratch is local to each call.

**Validation completed in macOS Make and CMake:**

- The non-installed `thd_cca_heldout_audit` adapter is registered in both build
  systems. It emits every numerical state array before/after projection,
  destroys training buffers, then compares full-batch and reversed single-row
  projections through the same owned C fit.
- `test_cca_heldout_production.py` compares 16 ordinary/nuisance full/PCA fits,
  complete identifiable state, PCA subspaces and held-out scores to the frozen
  Python reference. Four additional cases cover wide matrices, a unit root,
  minimum residual df and duplicate features. It also repeats the independent
  QR/covariance checks without changing their `1e-9/1e-10` tolerances.
- The unchanged reference leakage suite runs with C fitting/projection:
  40 separate held-out X/Y/Z poisons, exact complete-state invariance,
  opposite-block independence, batching/reordering/extra rows, training-change
  positive controls, and deliberately pooled preprocessing/sign/aggregation
  failures. Each build passed **1173 adapter invocations**. Maximum absolute
  held-out score differences were **2.28e-13 (Make)** and **1.81e-13 (CMake)**.
  Fold planning, identity guards, scalar metrics and aggregation in this suite
  remain Python reference code; this does not claim C implementation of them.
- C unit tests cover hand-derived nuisance projections, lifetime/ownership,
  duplicate/constant-Z estimability, feature/count/input guards, insufficient
  residual df, overflow/workspace limits and every local ordinary/nuisance fit
  allocation failure plus projection scratch failure. Allocation counters
  return to zero after success/failure; SVD allocator internals are not fault
  injected by this test.
- All **10 registered CCA CTests** pass, including the new
  `3dCCA:heldout-production` test. Make also passes the C unit, cluster CLI,
  restricted exact-reference and row/replay checks. **23 exact pre-change
  command/replay comparisons per build** preserve legacy results.
- ASan/UBSan instrumented `thd_cca`, `thd_linalg`, the C unit tests and adapter;
  the unit suite and all 1173 adapter invocations pass. The linked EISPACK/f2c
  backend is not instrumented. LeakSanitizer is disabled; local allocation
  counters separately check cleanup. No long null/FWER calibration was rerun:
  this adds held-out score transforms, with no change to the frozen inference
  protocol or claim of new inferential validity.

Evidence is in `tests/pls_audit/cca_heldout_implementation_manifest.json`.
The reference protocol and original reference sources are unchanged.
Reproduce from the repository root with:

```sh
make -C src thd_cca_heldout_audit thd_cca_unit
src/pmolfese/tests/bin/thd_cca_unit
python src/pmolfese/tests/pls_audit/test_cca_heldout_production.py \
  --driver "$PWD/src/pmolfese/tests/bin/thd_cca_heldout_audit" --report REPORT.json
cmake --build build/macos-arm64 --target thd_cca_heldout_audit thd_cca_unit
ctest --test-dir build/macos-arm64 -R '^(thd_cca:unit|3dCCA:heldout-production)$' \
  --output-on-failure
```

Use a NumPy/SciPy environment and your configured CMake directory; the evidence
records the actual interpreter, compilers and binary hashes used here.

**Subsequently completed:** grouped evaluation and row/source/feature/nuisance
schema binding, C signed metrics/flags/aggregation and owned result provenance;
see the following 2026-12-07 record. The subsequent CLI/serialized evaluation
replay stage is also completed below.
Nested tuning, M8d role-specific transforms and stability intervals remain
separate extensions. Linux release validation remains C3 work.

### C2 grouped evaluation and provenance binding — Completed, 2026-12-07

`THD_cca_evaluate` in `thd_cca_io` now accepts a sampleset, explicit unit/fold
columns and fold order, labeled X/Y matrices, numeric nuisance column names and
fixed controls. It reuses `THD_foldplan_from_assignments` or
`THD_foldplan_fixed`, adding whole-unit, subject/source identity and minimum-unit
guards. Matrix row IDs must match the sampleset's actual order; table metadata
is always accessed through `table_row`. All schema names are nonempty and unique
within a block. No automatic reordering, data-adaptive partitioning, imputation
or row exclusion is introduced.

The owned `THD_cca_evaluation` snapshot binds protocol, row/table order,
subjects, resolved source paths/bricks, source grid/affine, grouping units,
assignments and declared fold order, ordered feature/nuisance identities,
controls/tolerances and copied finite X/Y/Z values. It retains every fold's
train/test indices, unit counts, frozen model, held-out scores, status/error,
per-mode values/flags and complete-fold aggregate/coverage. The entire result
survives destruction of the sampleset and caller buffers. Grid/affine agreement
uses the existing volume-I/O convention; subsequent provenance reuse requires
exact snapshot agreement, not a new tolerance for changed inputs.

`THD_cca_evaluation_check` rebuilds only the input binding and rejects changes
in identities, schema/order, controls, geometry or numeric values without
refitting or modifying an existing result. It resolves path aliases through
the shared sampleset identity helper. `THD_cca_evaluation_project` accepts one
bound fold/block with exactly its held-out row IDs and ordered feature/nuisance
schema. New values may be projected through the frozen model; stored scores
and metrics are unchanged. Reusing the original result requires the stricter
input check. Labels are assertions about supplied numeric data: this cannot
detect a caller permuting values while falsely retaining old labels, copied
images under distinct paths, or undisclosed scientific relatedness. It is not
an image-content checksum or serialized cache/replay format.

`THD_cca_score_metrics` and `THD_cca_score_aggregate` implement the frozen signed
Pearson/equal-fold contract in C. Internal scale normalization avoids overflow
for very large finite scores; metric centering never changes projected arrays.
Missing/zero/tied/small/constant modes preserve bits 1/2/4/8/16. A failed fold
has status `FIT_FAILED` or `PROJECT_FAILED`, a diagnostic, NaN values and flag
32; its model is retained when fitting succeeded. Outer metadata/input/result
workspace failures abort with NULL and cleanup. Failed/undefined planned folds
always prevent a finite aggregate for their affected modes; coverage remains
visible. A single unit training root alone does not invalidate a held-out
association. No pooled-score correlation, absolute-value/sign selection,
mode matching, inference or intervals are added.

**Validation completed in both macOS Make and CMake:**

- `thd_cca_evaluation_audit` exercises real tables and synthetic NIfTI volumes,
  the shared identity/fold helpers, owned C fits, bound projections and C metrics
  against the unchanged reference protocol. Each build passes **106 integration
  cases**, including **45 negative cases** and **40 independent held-out X/Y/Z
  perturbations**. Target-fold complete numerical state and opposite-block
  scores stay unchanged; other folds change when those rows enter training.
- Positive cases cover ordinary/common-nuisance full/PCA fitting, reversed
  sample-to-table mappings, fixed holdout, unequal units and unequal fold sizes,
  new bound projection values, failed/all-failed fits, missing/tied/zero/unit
  roots, constant/too-small test sets and non-estimable nuisance. Deliberately
  row-weighted fold means and pooled-score correlations disagree with the
  required equal-fold aggregate. Maximum score differences are **5.86e-12
  (Make)** and **2.72e-12 (CMake)**, within the unchanged `1e-9/1e-10` tolerances.
- Negative cases reject misaligned X/Y IDs, duplicate table/schema IDs, invalid
  folds/controls, subject/source aliases crossing units, mismatched source
  geometry, changed provenance and wrong bound projection row/schema/fold.
  Source aliases within one unit remain legal. Failures before evaluation
  publication produce no result file in the adapter.
- `thd_cca_evaluation_alloc` fails each of **319 local evaluation allocations**
  and **283 input-check allocations**, checking complete cleanup and preserved
  existing state. Shared fold/sampleset/numerical allocator internals are not
  fault injected by this local test. Numerical unit tests add signed metric,
  flag, NaN coverage, nonfinite/invalid-input and large-finite-score checks.
- All **11 registered CCA CTests** pass. Both builds retain **23 exact
  pre-change command/replay comparisons**; existing restricted-reference,
  row/replay, fitting, inference and frozen-projection regression tests pass.
- ASan/UBSan instrument the new orchestration, metrics, sampleset/fold helpers,
  numerical transforms and test adapters. The numeric unit suite, all 106
  integration cases and the full allocation-failure sweep pass. Linked MRI,
  EISPACK/f2c and NIfTI libraries are not instrumented; LeakSanitizer is disabled.
  Local counters independently return to zero. No long null/FWER calibration
  was rerun and no inference-validity claim is extended by this evaluation work.

Evidence is in `tests/pls_audit/cca_evaluation_manifest.json`. Both build systems
register the non-installed audit/allocation targets, and CMake registers
`3dCCA:grouped-evaluation`. Reproduce with a NumPy/SciPy Python environment:

```sh
make -C src thd_cca_evaluation_audit thd_cca_evaluation_alloc thd_cca_unit
python src/pmolfese/tests/pls_audit/test_cca_evaluation.py \
  --driver "$PWD/src/pmolfese/tests/bin/thd_cca_evaluation_audit" \
  --alloc-driver "$PWD/src/pmolfese/tests/bin/thd_cca_evaluation_alloc" \
  --report REPORT.json
cmake --build build/macos-arm64 --target thd_cca_evaluation_audit thd_cca_evaluation_alloc
ctest --test-dir build/macos-arm64 -R '^(thd_cca:unit|3dCCA:grouped-evaluation)$' \
  --output-on-failure
```

### C2 CLI, serialized evaluation and replay — Completed, 2026-12-07

C2 and **Feature Order #2 are completed for the frozen scope**. `3dCCA` now
reports implementation version `C2`. The existing inference paths retain their
options, numerics, maps and replay formats. Feature Order #1 (M8d) stays completed.

The evaluation path requires `-row_id COL`, `-eval_unit COL`, `-eval_fold COL`,
`-eval_modes K` and exactly one of `-eval_order F1,F2,...` or `-eval_fixed`.
Fixed holdout uses literal `train`/`test` assignments. Prespecified `-cca_pca_x`,
`-cca_pca_y`, `-rank_tol` and common numeric `-nuisance` apply to each training
partition only. Group/Condition are metadata; this path uses the C2 grouped
plan rather than the pooled complete-profile validator. All M8d cluster and
permutation controls are rejected when evaluation is requested, before output.

Output is **`PREFIX.cca_eval.json`**, format `3dCCA_EVALUATION`, version `1`.
The normal prefix stem rule strips `.nii`/`.nii.gz`; this path writes a single
JSON evaluation record, without pooled-fit maps. It includes the protocol and
controls, row/subject/unit/fold identities, resolved source paths/bricks,
table-row indices, grid/affines, ordered feature/nuisance names and all actual
float32 X/Y/Z values. Every fold stores ordered train/test indices, unit counts,
status/error, frozen training transforms (means, nuisance scales/coefficients/
row-space projector, exclusions, singular values, PCA factors, weights,
loadings/ranks/flags), held-out scores and signed metrics. Arrays are row-major;
indices are zero-based. Undefined numbers are JSON `null`; metric flags,
coverage and fold failure diagnostics remain explicit. Folds are never silently
dropped; aggregation requires complete finite coverage and weights folds equally.
The record can be large and contains input values, not just result summaries.

**Replay:** rerun the same input/model/fold controls with `-eval_load FILE` and
a fresh prefix. `THD_cca_evaluation_replay` generates a fresh deterministic JSON
stream in a temporary file and verifies bounded chunks through EOF before any
output is created. There is no untrusted dimension/model parser or cached-model
import. Edited JSON, unsupported versions, truncation/trailing bytes, changed
row/schema/partition/geometry/voxel identities, actual inputs or fitted state
fail. Even harmless compiler-dependent rounding fails strict equality; records
are not promised portable across numerical builds. Canonical source aliases are
accepted, while relocating a source changes provenance. This binds **delivered
analysis values**, not raw image-file checksums: the standard AFNI image reader
retains its scaling/invalid-float conventions, including zero replacement.
The CLI regression explicitly checks that boundary; table Y/Z nonfinites fail.
Old independent-row, Huh–Jhun and M8d Theil streams retain their own replay paths.

Validation uses the unchanged frozen protocol/reference and tolerances. Evidence
is in `tests/pls_audit/cca_evaluation_cli_manifest.json`:

- Both macOS builds pass the C2 CLI suite: **134 managed invocations, 64 negative
  cases, 40 independent held-out X/Y/Z poisons, 11 explicit byte-identical
  replays**, plus execution of all **three new help examples** (grouped,
  common-nuisance fixed holdout and replay) using the written-out table.
  The invocation count excludes two direct collision checks and the three
  example commands; negative counts include those two collision checks.
- Ordinary/common-nuisance full/PCA models, fixed and unequal-size grouped folds,
  signed/equal-fold metrics, failed fits/projections and undefined modes agree
  with the reference. Maximum identifiable held-out score error is
  **5.85e-12 (Make)** and **2.71e-12 (CMake/ASan)**, within the frozen tolerances.
- Negative cases cover incomplete/duplicate/incompatible options, nonfinite
  table values, grouping/subject/source boundaries, row/schema/fold order,
  changed X/Y/Z, mask/affine and model controls, tampered state, old/wrong
  formats, truncation/trailing bytes, missing files and output/replay collisions.
  Inline tables and canonical path aliases replay successfully. Failed fits,
  non-estimable projections and undefined metrics replay with their diagnostics.
- Both builds pass **37 exact comparisons to saved pre-C2 binaries**: 23
  independent-row/common-nuisance cases plus 14 M8d restricted fixtures. Only
  the explicit `program_version` transition is allowed; numerical tables,
  maps/geometry, stream bytes and other result metadata remain exact (recorded
  command arguments are normalized for generation versus replay).
- All **12 registered CCA tests** pass in CMake and against explicitly selected
  Make executables. These retain the 106-case grouped API suite and its 319
  evaluation / 283 binding allocation-failure checks with zero live allocations.
  CTest registers `3dCCA:evaluation-cli`; the main pytest module also exposes it.
- The full C2 CLI suite passes **ASan/UBSan**, with authored command/core/I/O/
  table/fold sources instrumented. Linked MRI/EISPACK/f2c/NIfTI libraries are
  not instrumented; LeakSanitizer is disabled on this macOS run. Local allocator
  checks above do not claim whole-process leak coverage.

Reproduce using a NumPy/SciPy environment, explicit binary paths, and configured
build directories (preserve a pre-change binary before rebuilding):

```sh
make -C src 3dCCA
python src/pmolfese/tests/pls_audit/test_cca_evaluation_cli.py \
  --bin "$PWD/src/3dCCA" --report REPORT.json
python src/pmolfese/tests/pls_audit/test_cca_command.py \
  --bin "$PWD/src/3dCCA" --baseline SAVED_PRE_C2 \
  --cluster-baseline SAVED_PRE_C2 --allow-version-change
cmake --build build/macos-arm64 --target 3dCCA
ctest --test-dir build/macos-arm64 -L 3dCCA --output-on-failure
```

No inference arithmetic or calibration protocol changed. The long null/FWER
calibrations were not rerun for this descriptive-evaluation frontend; their
existing limitations remain. Linux Make/CMake and public-data/release review
remain C3 work. Nested tuning, M8d role-design transforms, separate X/Y nuisance,
stability/intervals and inferential evaluation remain separate extensions.
**M9a contract/reference stage subsequently completed (2026-12-07):** see the
M9a section above, including the subsequent completed frozen C fit/project
stage, production nested tuning/provenance and completed CLI/help/strict
serialized output/replay stage. Feature Order #3 is completed for evaluation.

### Historical starting point: M8d contract and exact reference cases — Completed

The following sequence is completed for the bounded M8d scope; retain it as
historical rationale for the reference-first implementation. The current
release starting point is C3 Linux validation and a pinned public-data comparison;
M9a CLI/replay and C2 are now completed above. C1's separate X/Y nuisance
contract, exact references and C fit/score API are recorded above;
CLI/inference/calibration remain pending.

1. **Define the first supported design.** A candidate is independent,
   equal-size clusters with matched member roles and whole-cluster shuffling,
   initially without nuisance and then with common nuisance. State precisely
   what covariance/exchangeability assumptions permit each rearrangement.
   Decide the Theil selection rule and induced residual-coordinate blocks;
   reject designs where those cannot be constructed. Arbitrary nesting,
   unequal clusters and within-cluster shuffling are not implied by this slice.
2. **Freeze the residual-space and replay contract.** Specify selection-matrix
   rank requirements, effective dimensions, normalization, allowed maps,
   identity/count conventions, degeneracy and failure behavior. Bind replay to
   row identities, block structure, nuisance design, selection and basis.
   Never attach original subject blocks directly to rotated Huh–Jhun coordinates.
3. **Create independent exact oracles.** Enumerate all valid arrangements for
   small supported designs. Compare each sequential statistic, count, raw/closed
   p-value and flag with an independent calculation and pinned PermCCA using
   matched selection/mappings. Include no-nuisance and common-nuisance cases,
   unequal X/Y dimensions, invalid selections/maps and degenerate modes.
   The earlier M8c `Sel=Q` adapter did not validate restricted Theil inference.
4. **Implement and validate the bounded scope.** Reuse `thd_permute` where its
   mapping contracts fit; it already has within/whole/both block machinery, but
   that does not establish CCA validity. Put numerical work in `thd_cca` and
   checked mapping/provenance integration in the existing shared I/O layer.
   Freeze calibration scenarios, seeds, budgets and decision rules before
   inspecting results. Require exact-reference agreement, no discarded failed
   arrangements, frozen null/FWER gates, legacy regressions, allocation/sanitizer
   checks and both build systems before enabling the CLI for that scope.

In the separate C3 track, select and pin a public-data comparison within the
supported independent-row or bounded equal-cluster design, using PermCCA as the
primary inferential reference. General nested-family designs remain outside
the supported scope. The reference and subsequent library/calibration stages
are recorded separately below.

## M8d reference contract: equal-size whole clusters — 2026-12-06

**Protocol identifier: `m8d_equal_clusters_reference_v1`.** This historical stage
defined reference calculations only. The subsequent implementation/calibration
record below supersedes its pending-work status without changing these fixtures.
The first nuisance scope is deliberately narrower than arbitrary numeric Z:
equal cluster sizes alone do not prove exchangeability after residualization.

### Observations, allowed maps and hypotheses

- Input rows have a declared cluster order and the same ordered member roles
  in every cluster. With G clusters of size m, N=G*m; the reference harness uses
  canonical `(cluster, role)` row order. A future frontend must bind these
  identities to its input/output row mapping. There are no missing roles,
  unequal clusters, nested blocks, group strata or separate X/Y nuisance designs.
- Whole clusters move as rigid units. For a cluster permutation pi, the
  destination-to-source map is `row[g*m+t] = pi[g]*m+t`. Roles never swap and
  observations never move independently within a cluster. Permute behavioral Y
  only; X is fixed. The exact set contains all G! arrangements once, identity
  first. Reject malformed, incomplete, duplicate or role-changing exact sets.
- In the ordinary, no-extra-nuisance branch, center features globally as in
  M8b; global centering commutes with whole-cluster permutations. Independent
  clusters must have the same joint distribution for the ordered member roles.
  Arbitrary dependence and unequal variances among roles within a cluster are
  allowed; cluster-specific distributions/covariances are not. Within-cluster
  exchangeability is neither assumed nor used.
- Retain the ordered tail hypotheses H_k and null-space completion from M8b.
  The permutation null requires independence of the remaining X/Y **cluster
  vectors**, including cross-role relationships, not merely zero same-row
  correlations. Exact enumeration describes the rearrangement set; agreement
  with PermCCA is not by itself a proof of finite-sample sequential FWER control.
  Partial-null validity still needs the separate frozen calibration below.

### Restricted common-nuisance construction

The initial supported reference design is **role-saturated cluster nuisance**:
`D = C (Kronecker) I_m`. C has G rows and r full-rank columns, including its
initial intercept. Each cluster covariate has a separate coefficient for each
member role and each X/Y feature. Thus D includes role-specific intercepts as
well as the global intercept. These adjustments change the estimand relative
to merely removing a global intercept or a common Age slope; they must be
explicitly requested in any future interface, never silently substituted.

Center and unit-normalize C's non-intercept columns before rank/selection
checks. The reference slice rejects redundant columns rather than guessing a
different nuisance specification. Require at least two residual clusters,
`G-r >= 2`. Choose r complete clusters whose C rows are full rank, using a
deterministic greedy scan of the declared cluster order and design alone, or
an explicitly fixed valid selection. Never select using X/Y associations or
p-values. Retain all m roles of each remaining cluster in the selector E_c.
The dropped clusters identify the coordinate construction: their observations
still contribute to the fit through the residual transformation.

With `R_c = I - C C+`, define

```text
A = R_c E_c (E_c' R_c E_c)^(-1/2)
Q = A (Kronecker) I_m
d = (G-r)*m
Q'Q = I_d
QQ' = I - D D+
X_res = Q'X; Y_res = Q'Y
```

The inverse square root is the principal symmetric positive-definite solution.
Reject deficient/ill-conditioned selection Gram matrices; do not clip their
eigenvalues, drop individual roles or retry with outcome-dependent selections.
Use the existing 1e-10 rank tolerance and retain the 1e-6 PCA/mode-gap policies.
Fit residual coordinates without recentering them, with covariance denominator
d and capacity d, as in M8c. Residual PCA/rank reduction is fixed before any
arrangements. Original-row residual scores are Q times coordinate scores.

**Distributional scope:** let the vector containing all roles and features of
each cluster's errors be independent, identically distributed multivariate
Gaussian, with a common covariance across clusters. It need not factor into
role and feature covariances. Multiplication by A' mixes clusters identically
for every role/feature and A'A=I, so the G-r transformed cluster vectors remain
independent Gaussian with that same covariance. For a role covariance Sigma,
the checkable special case is
`Q' (I_G (Kronecker) Sigma) Q = I_(G-r) (Kronecker) Sigma`.
This supplies a specific basis-compatible block construction; arbitrary
non-Gaussian cluster errors or arbitrary row-level nuisance designs are not
covered. Generic Theil residuals with copied row labels are not accepted as a
substitute for this argument.

Enumerate all `(G-r)!` permutations of residual clusters, preserving m roles.
These are transformed clusters indexed by the retained selector labels, not
raw subject rows or a subset of the original G! permutations. Bind future
replay to original row/cluster/role identities, C/D values and ranks, selector,
basis algorithm and elements, rank tolerance and the full arrangement set.
A different valid selector can change permutation results; report and freeze
it. Selection invariance is required for fitted correlations, not p-values.

### Counting, failures and reference boundary

For each tail, refit completed canonical spaces under every arrangement and
use `-sum(log(1-rho^2))`, inclusive upper tails and the existing relative
`64*DBL_EPSILON` tie convention. Exact p-values are count / group size with no
extra add-one. Future Monte Carlo draws must include identity and use B+1.
Closed p-values are cumulative maxima, with the existing tied-cut, blocked
closure, zero-tail and structural/near-unit undefined policies. No failed fit,
rank computation or arrangement may be discarded or redrawn. A zero residual
block is an error; constant/explained features are excluded from reference
retained coordinates, while future production outputs must retain their
existing zero-weight/undefined-loading convention.

Reference files are `tests/pls_audit/test_cca_restricted.py` and
`tests/pls_audit/cca_restricted_permcca_reference.m`, relative to this plan.
They use the existing independent sequential oracles and compare the
Kronecker basis to a separately computed full-design SVD projector/Theil basis.
They do not call the production restricted CCA implementation. No compiled
target or build registration changed in this reference-only stage.

Pinned upstream reference: PermCCA commit
`f08f686c3cf47742320a0707e03effca8b896ebf`, `permcca.m` SHA-256
`61902bc80dcc0e30a28301db251a721f2a4475ff0c8c8ae917aa55501a77ad60`.
The Python runner verifies the source hash before launching MATLAB.
The methods reference is [Winkler et al., Sections 2.7–2.8](https://arxiv.org/html/2002.10046v4).

PermCCA centers its inputs and drops constant nuisance columns. To preserve
the explicit intercept without modifying it, the MATLAB adapter constructs
`H = I - 11'/N`, a genuine coordinate selector E from the retained row indices,
and passes **Sel=H*E** with independent centered nuisance columns Z spanning
D apart from the global intercept. Then
`R_Z H = I-DD+` and its internal Theil formula computes exactly
`(I-DD+) E [E'(I-DD+)E]^(-1/2)`.
The adapter checks this against both the full-design expression and Python Q.
This is a centered selector, not the earlier M8c `Sel=Q` adapter: the upstream
nontrivial inverse-square-root construction is exercised. No externally
pre-residualized X/Y replaces the raw confounded input; only declared residual
PCA/rank reduction acts in feature space. PermCCA moves its first argument,
so the adapter supplies `(Y,X)` and one-based map columns.

### Exact fixture protocol and remaining gates

Fixed fixture seed: **2026120608**. Fourteen continuous fixtures use two or three
member roles, unequal role variances and within-cluster correlation. They cover
ordinary equal/unequal X/Y dimensions, common role intercepts, common cluster
covariates with role-specific slopes, residual PCA, rank-deficient features and
an alternate valid selector on the same data, three-mode families and an
independent-block input. The last three fixtures extend the initial eleven to
cover longer closure families and a global-null input; their dimensions/seed
were fixed before their reference execution, without changing earlier fixtures.
Each has four original or residual clusters and exactly **24 arrangements**,
for **336 total**.
Compare fitted correlations and all sequential statistics at rtol=1e-9,
atol=1e-10; require exact inclusive counts, raw p-values and closed p-values.
Unmodified PermCCA supplies correlations/closed p-values; a separate MATLAB
QR/SVD tail calculation checks all statistics/counts, and MATLAB `canoncorr`
cross-checks fitting. Analytic zero/tied/unit/forced cases test our declared
policy separately because upstream does not implement those same guards.

Reject incomplete clusters, role swaps, split clusters, non-bijections,
duplicate/missing exact arrangements, invalid selectors, redundant/nonfinite
nuisance, unsupported nuisance spaces, nonfinite inputs, zero residual blocks
and tied PCA cuts. Exact enumeration retains the existing 200000-arrangement
limit. A covariance counterexample also demonstrates failure of generic Theil
residuals paired with copied cluster labels. Test artifacts go to a fresh
directory outside the source tree.

Reproduction (use a Python environment with NumPy/SciPy and actual MATLAB):

```sh
python src/pmolfese/tests/pls_audit/test_cca_restricted.py \
    --out /tmp/cca-m8d-reference-NEW \
    --matlab /path/to/MATLAB/bin/matlab \
    --reference-dir /path/to/pinned-PermCCA
```

Omitting both MATLAB arguments runs only the Python checks and explicitly
records that the external reference was not run. Full M8d still requires the
production implementation, calibrated null/partial-null FWER over declared
cluster covariance/design scenarios, replay and input integration, both builds,
legacy regressions and sanitizer/allocation tests. Freeze calibration seeds,
budgets and acceptance rules before running it; these 336 exact arrangements
are reference evidence, not simulation calibration or CLI readiness.

### M8d reference validation result — 2026-12-06

**Passed for the contract above:** 14 deterministic continuous fixtures,
336 exact arrangements and 744 sequential statistics. Actual MATLAB R2026a
Update 3 (`26.1.0.3276743`) executed the hash-verified, unmodified PermCCA.
All fitted correlations agree at the existing 1e-9/1e-10 tolerances; closed
p-values agree exactly. The separate MATLAB QR/SVD tail calculations match
every statistic, inclusive count and raw p-value. Maximum absolute statistic
difference is `1.0125233984581428e-13`. MATLAB `canoncorr` also agrees on fitting.

The Python checks pass 26 rejection/policy cases, including the explicit
generic-Theil covariance counterexample. Both the Kronecker and full-design
Theil constructions agree, and residual cluster covariance is preserved for
the declared nuisance family. The alternate selector preserves fitted
correlations but changes exact p-values, confirming that selection must be
frozen and included in provenance. Duplicate, constant and nuisance-explained
role features are covered by residual rank reduction.

The source hashes, upstream pin, versions and exact counts/p-values are recorded
in `tests/pls_audit/cca_restricted_manifest.json`. Detailed local artifacts are
`/tmp/cca-m8d-reference-verified/`; NumPy 2.5.5 and SciPy 1.18.1 were used in an
isolated temporary Python environment. Existing M8b/M8c reference oracles,
production sources and CLI behavior were not modified. Make/CMake builds and
production sanitizer/regression suites were not rerun for these reference-only
files. That stage closed the contract/exact-reference portion only; the next
record covers production implementation and the separate calibration gates.

## M8d library implementation and frozen calibration — 2026-12-06

**Completed for the declared equal-size cluster scope; no new `3dCCA` CLI
options.** `thd_cca.h` now exposes `THD_cca_cluster_fit`,
`THD_cca_cluster_scores`, `THD_cca_cluster_test` and `THD_cca_cluster_free`.
Fits own their inputs or residual coordinates. Original rows must already be
in canonical `(cluster, member-role)` order. Ordinary fits use the existing
centered estimator. Common-nuisance fits accept the cluster-level double C,
construct `D=C kron I_m` implicitly, and use the principal symmetric Theil
inverse square root with explicit eigensolver/rank/conditioning checks. They
retain the existing residual normalization, explained-feature outputs and
original-row score reconstruction. Arbitrary row-level nuisance is not accepted.

Selection is either explicit or the frozen deterministic, design-only greedy
scan. The fit retains normalized C, dropped/retained cluster indices and Q for
future provenance. Restricted tests require identity first, rigid whole-cluster
bijections and unchanged roles. Exact input must contain all h! distinct maps,
subject to the existing 200000 limit; Monte Carlo may repeat draws. Invalid
designs/maps and failed numerical operations fail the analysis. No arrangement
is discarded or redrawn. The existing sequential engine and degeneracy policy
are reused. The developer calibration adapter uses `thd_permute` whole-block
generation; no new RNG or user-facing parser was introduced.

### Exact references and regressions

`tests/pls_audit/test_cca_restricted_production.py` compares the C API against all
14 frozen fixtures, 336 arrangements and 744 sequential statistics, including
Theil bases, selections, residual coordinates, scores, loadings and explained
features. Both compilers pass at the unchanged 1e-9/1e-10 tolerances, with exact
counts, raw/closed p-values and flags. Production correlations/counts/p-values
were also compared directly with the saved actual MATLAB/PermCCA output from
the reference stage; MATLAB was not rerun for this implementation stage.
Ordinary cluster results match the saved pre-M8d adapter bit for bit. Whole-block
generation, replay, bad-map/design rejection and repeated identity are checked.
The four analytic zero/tied/unit/forced policies also match in both builds.

Focused Make targets and CMake Release targets (`thd_cca_unit`,
`thd_pls_calibration`, `3dCCA`) build on macOS ARM64 with GCC 14 and Clang 23,
respectively. All six CMake CCA tests pass; all four command audits pass against
the explicit Make binary. Both builds pass the existing unrestricted and partial
numerical audits, including all 22 fixed tail-whitening regressions. Allocation
failure injection covers every new local fit/test allocation and score workspace.
ASan/UBSan pass for the instrumented CCA/linalg unit suite linked to the existing
numeric backend. LeakSanitizer is unavailable in this macOS runtime; local CCA
allocation accounting passes. Linux validation remains part of C3.

### Frozen null/FWER experiment and results

Before simulation, `tests/pls_audit/cca_restricted_calibration_protocol.json`
froze protocol `m8d_equal_clusters_calibration_v1`, seed **2026120611**, twelve
scenarios, **2000 datasets per scenario**, **1999 random draws plus identity**,
alpha=.05 and the decision rule. Its SHA-256 is
`f3092e18ca2fbc7c4898c0344c84bc0f4a2d7d123b319bd04b0d6af39541f8e1`.
The runner checks this hash. Data, permutation seeds, nuisance coefficients,
selection, covariance, PCA caps and budgets were not changed after inspection.

Each scenario has two endpoints: any rejected true-null mode after closure,
and the first true-null raw test. Inflation is flagged when the exact binomial
one-sided lower bound using family error .01/24 exceeds .05. Failed or undefined
families independently fail the gate; all outcomes are retained. This is a
prespecified inflation screen, not proof of universal FWER control.

| Scenario | True-null FWER rejections / 2000 | Rate |
| --- | ---: | ---: |
| Ordinary, equal feature counts | 96 | 4.80% |
| Ordinary, X wider | 101 | 5.05% |
| Ordinary, Y wider, three roles | 97 | 4.85% |
| Ordinary, one non-null mode | 128 | 6.40% |
| Ordinary, two non-null modes, three roles | 92 | 4.60% |
| Ordinary, t5 global null | 98 | 4.90% |
| Nuisance, role intercepts | 105 | 5.25% |
| Nuisance, X wider | 102 | 5.10% |
| Nuisance, Y wider, three roles | 128 | 6.40% |
| Nuisance, one non-null mode | 101 | 5.05% |
| Nuisance, two non-null modes, three roles | 88 | 4.40% |
| Nuisance, residual PCA global null | 114 | 5.70% |

Both builds pass the frozen gate, with **zero failed or undefined datasets**.
First-true-null raw counts equal the FWER counts here. The two 6.40% estimates
have ordinary 95% intervals [5.37%, 7.56%]; their multiplicity-adjusted lower
bounds are 4.72%, so they do not cross the frozen threshold. Retain these elevated
point estimates as limitations; do not describe every scenario as exactly 5%.
Gaussian nuisance scenarios use a common separable role covariance with unequal
role variances and correlation .6. They do not calibrate every covariance allowed
by the basis construction, non-Gaussian nuisance errors or arbitrary nesting.

The Make and CMake runs use the **same 24000 datasets**, not 48000 independent
replications. Every dataset's count, raw/closed p-value and mode/test flag agrees
exactly; maximum fitted-correlation difference is 2.62e-14. All datasets used
2000 identity-inclusive Monte Carlo arrangements. The implementation manifest
`tests/pls_audit/cca_restricted_implementation_manifest.json` records source and
binary hashes, exact comparisons, calibration summaries and artifact hashes.
It supplements, rather than rewrites, the earlier reference-only manifest.
Detailed local records are `/tmp/cca-m8d-calibration-make/` and
`/tmp/cca-m8d-calibration-cmake/`; generated simulation outputs are not source files.

Reproduction (NumPy/SciPy required; use explicit rebuilt binary paths):

```sh
python src/pmolfese/tests/pls_audit/test_cca_restricted_production.py \
    --driver /path/to/thd_pls_calibration --report /tmp/m8d-exact-NEW.json
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
python src/pmolfese/tests/pls_audit/calibrate_cca_restricted.py \
    --driver /path/to/thd_pls_calibration --out /tmp/m8d-calibration-NEW --workers 4
```

The next stage below implements frontend row/role alignment and strict replay
binding. CLI enablement must still preserve the narrow ordinary/common-nuisance
contract and explain the covariance/calibration limits above; arbitrary family
trees, unequal clusters, within-cluster shuffles and separate X/Y nuisance remain
out of scope. Existing `3dCCA` behavior and help are unchanged by these stages.

## M8d row/role alignment and replay binding — 2026-12-06

**Completed as a frontend API and integration-tested before CLI options.**
`thd_cca_io.h/.c` prepares an owned `THD_cca_rows` snapshot using the existing
sample-set, Cartesian table-index and multivariate I/O helpers. The separate
CCA-specific module keeps numerical fitting dependencies out of the shared PLS
I/O module. Both Make and CMake compile it for `3dCCA`; the non-installed
`thd_cca_rows_audit` target exercises it directly. Neither `3dCCA.c`, the CCA
numerical core nor the existing unrestricted/partial replay formats changed.

### Alignment contract

- The caller explicitly declares cluster and member-role orders; discovery
  from first appearance is not allowed. Every declared pair must have exactly
  one sample. Missing, duplicate, empty and unexpected keys fail.
- Metadata follows `ss->table_row`, including nonidentity sample/table views.
  Both finite float input blocks are gathered into the same canonical
  `(cluster, role)` order before fitting or choosing a Theil selector. The
  source sample set, table and matrices are never reordered or retained by
  reference. Scores scatter back into original sample order.
- Sample IDs and feature IDs must be nonempty and unique within their axes.
  The snapshot retains original table-row indices, sample/subject IDs, resolved
  dataset paths and selected bricks. Feature names preserve input feature order.
- Ordinary CCA uses `nc=0`. Nuisance uses an explicit `(Intercept)` plus named
  cluster-level covariates, implementing the existing `D=C kron I_m` contract.
  Read nuisance values as doubles from original table cells, not the float
  cache, and require exact within-cluster equality. Even differences erased by
  float rounding fail. The numerical fitter still checks nuisance/selection
  rank, conditioning and the minimum residual cluster count.
- Explicit dropped-cluster indices use the declared cluster order. Automatic
  selection runs only after canonical alignment, so merely shuffling source
  rows cannot change the selected basis or fit.

### Versioned replay contract

The new `3dCCA_CLUSTERS 1` stream distinguishes ordinary and Theil coordinates.
It records the generator version, exact/auto request, draws/seed, actual sampling
kind/count/group size and destination-to-source map convention. It also binds:

- original sample/table order and row identities, cluster/role column names and
  declared level orders, source paths/bricks, and X/Y feature identities;
- original double C and normalized C, nuisance column names, dropped/retained
  cluster indices, basis algorithm and every Theil Q element;
- feature dimensions, requested PCA caps, observed/retained ranks, covariance
  degrees of freedom, rank tolerance and every generated arrangement.

Labels use the shared percent encoding, including spaces, percent signs and
UTF-8 bytes. Loading parses only bounded generation controls, regenerates the
whole-cluster set and byte-verifies the entire stream through EOF. It never
trusts arbitrary imported maps, silently reorders rows, substitutes another
basis or falls back to an old replay format. Maps return to the caller only
after successful verification; negative integration tests require that no
inferential output exists on failure. Source-order changes intentionally fail
replay even though a fresh canonical fit is invariant to those changes.

This is **design and mapping provenance**, not a checksum of image contents or
a cached inferential result. Replacing image values at the same paths is not
detected as a content change. The caller must supply aligned X/Y and meaningful
feature identities; the existing volume loader still owns geometry validation.
Replay is deliberately strict across numerical builds: a different basis
element, including harmless last-bit rounding, is a mismatch.

### Integration validation and remaining work

`tests/pls_audit/test_cca_rows.py` uses real tables, masked NIfTI inputs, the
production numerical adapter and the frozen `partial-x-wide` fixture. Positive
checks cover ordinary, role-intercept and role-intercept/slope fits; canonical,
shuffled and nonidentity sample/table orders; exact and Monte Carlo generation,
auto-exact conversion, deterministic seeds, explicit/default selection, replay,
paired score restoration and ownership after freeing caller inputs.
Correlation/statistic comparisons retain the frozen 1e-9/1e-10 tolerances;
p-values agree exactly. Reordered fits/scores agree exactly within each build.

**68 negative integration cases pass in both builds**, including incomplete or
duplicate cells/IDs, missing columns, unexpected/duplicate roles, redundant or
nonfinite nuisance, within-cluster double differences, changed row/subject/
source/feature identities, selector/role/cluster-order/PCA/tolerance changes,
generation bounds, legacy/unknown headers, altered C/Q/maps, missing/trailing
bytes and invalid label encoding. Replay failures are checked for replay-related
diagnostics, not merely a generic nonzero exit.

All **seven CMake CCA tests** and the **four Make command audits** pass on macOS
ARM64. The same integration suite passes ASan/UBSan with the new frontend,
shared multivariate I/O, CCA core and linalg instrumented; the linked dataset
and permutation backend is not instrumented. LeakSanitizer remains unavailable
in this macOS runtime. The numerical core and frozen calibration inputs/rules
are unchanged, so the prior calibration was not rerun. Evidence and source/
binary hashes are in `tests/pls_audit/cca_rows_manifest.json`; detailed local
reports are `/tmp/cca-m8d-rows-{make,cmake,asan}.json`.

Reproduction (NumPy/SciPy and explicit rebuilt adapters required):

```sh
make -C src thd_cca_rows_audit thd_pls_calibration
python src/pmolfese/tests/pls_audit/test_cca_rows.py \
    --driver /path/to/thd_cca_rows_audit \
    --numeric-driver /path/to/thd_pls_calibration --report /tmp/m8d-rows-NEW.json
```

The subsequent CLI stage below wires this validated API into command options,
output labels and provenance. This integration does not establish arbitrary
nesting or non-Gaussian nuisance validity. Linux validation remains open.

## M8d command enablement — 2026-12-06

**Completed for the validated equal-size whole-cluster scope.** `3dCCA -ver`
now reports M8d. Independent-row descriptive, unrestricted and common-nuisance
commands retain their numerical behavior and legacy replay formats.

The cluster command requires all five explicit controls:

| Option | Meaning |
| --- | --- |
| `-cluster COLUMN` | Cluster identity for every row. |
| `-cluster_order L1,L2,...` | Declared cluster order; never inferred from table appearance. |
| `-member_role COLUMN` | Matched role within each cluster. |
| `-role_order R1,R2,...` | Declared common member-role order. |
| `-row_id COLUMN` | Unique nonempty row identity, independent of repeated Subj labels. |

Comma-list labels may contain spaces when the argument is shell-quoted; list
labels cannot contain commas. Exactly one row per declared cluster/role pair
is required. Repeated `Subj` identities cannot cross clusters. One Group is
required; Condition must be absent/constant unless explicitly selected as the
member-role column. These checks do not establish scientific independence of
clusters; that remains an analysis assumption.

Without cluster nuisance, fit ordinary globally centered CCA and shuffle whole
original clusters. `-cluster_intercepts` instead removes role-specific
intercepts. `-cluster_nuisance COL,...` includes those intercepts plus
role-specific slopes for finite double cluster covariates constant within each
cluster, exactly the validated `D=C kron I_m` family. Do not combine these two
nuisance options, or use unrestricted `-nuisance` with cluster options.
`-cluster_drop LABEL,...` optionally declares the full-rank dropped-cluster
selector: exactly r labels including the intercept's degree of freedom. Default
selection is the existing greedy design-only scan after canonical alignment.
Theil residualization and inference require iid Gaussian cluster-error vectors
with common covariance. Unsupported nesting, unequal clusters, within-cluster
shuffling and arbitrary row-level/separate nuisance designs remain excluded.

The existing permutation switches serve both scopes. Generating or replaying
maps alone stays descriptive; `-permute_test` requests inference. Cluster
loading exclusively accepts `3dCCA_CLUSTERS 1`, while independent-row paths
retain their old formats. A loaded map set can be saved to a fresh file, but
existing paths and output collisions (including the new row table) are rejected.
Replay verification completes before any inferential output is created.

Cluster results add `PREFIX.cca_rows.1D`, a quoted identity table linking
original score-row numbers to canonical rows, Sample/Subj, Cluster/Role,
resolved source paths and zero-based brick indices. Scores remain in original
input order. JSON adds a `clusters` object with declared schema/orders,
raw/normalized C, selector and retained indices, method and basis algorithm,
full row-major Q and shape, nuisance rank/residual dimension, canonical-to-input
mapping, score/loading interpretation, permutation axis and assumptions. It
does not mislabel Theil as the independent-row Huh–Jhun method. Input records
include row IDs, metadata/canonical row numbers and cluster/role identities.
One-based row/cluster indices and zero-based voxel/brick indices are documented.
Image contents are not checksummed; strict basis equality may reject replay
across numerical builds. Maps preserve existing geometry and statistical metadata.

### Command validation

Both macOS Make/GCC 14.4.0 and CMake/Clang 23.1.5 pass:

- **14 exact CLI fixtures, 336 arrangements and 744 sequential statistics**
  against the frozen independent references previously matched to PermCCA.
  Counts, p-values and flags agree exactly; correlations, bases, scores and
  statistics retain the existing 1e-9/1e-10 tolerances. Every fixture replays
  identically. Map values agree with the serialized coefficients/loadings.
- Descriptive and mapping-only fits, Monte Carlo generation, load-and-save,
  shuffled-table score restoration, inline-table parsing, and explicit Condition
  roles. JSON and row-label tables are checked, not just process exit status.
- **50 negative CLI cases**, including incomplete controls/cells/IDs,
  invalid nuisance/selectors, subjects spanning clusters, unrelated strata,
  replay identity/basis/map/settings mismatches, truncation/trailing data,
  existing paths and collisions. Real unrestricted/partial streams are rejected
  in cluster mode and cluster streams are rejected in both legacy paths.
- **23 pre-M8d fixture comparisons per build** (11 unrestricted, 12 partial):
  legacy save/replay streams, numerical tables, map values and geometry agree
  exactly with the saved same-compiler M8c executable. Only the explicit JSON
  `program_version` transition M8c→M8d is allowed by the comparison.
- All **eight CMake CCA tests** and the four existing Make command audits pass.
  The cluster CLI suite also passes ASan/UBSan with the command, cluster I/O,
  shared multivariate I/O, CCA and linalg instrumented. Dataset/permutation
  backends remain linked without instrumentation; LeakSanitizer is unavailable
  in this macOS runtime.

The written example below is executed with synthetic stand-in images in ordinary,
cluster-nuisance and replay variants. The numerical core, alignment/replay API,
exact fixtures and frozen calibration protocol were not changed or retuned;
this frontend stage does not repeat the 24000-dataset calibration. Its existing
4.4%–6.4% estimates and limited covariance/distribution scope remain limitations,
not a universal FWER guarantee. Command help and JSON identify that boundary.
Evidence is recorded in `tests/pls_audit/cca_cluster_cli_manifest.json`.

`tests/pls_audit/test_cca_cluster_cli.py --bin /path/to/3dCCA --report REPORT.json`
reproduces the cluster checks. `tests/pls_audit/test_cca_command.py --bin NEW
--baseline SAVED_M8C --allow-version-change` reproduces the legacy comparison.
The latter permits only the named version transition, not other JSON differences.
Linux Make/CMake, pinned public-data comparison and final history/package/release
review remain C3 work. C2 library fitting, grouped evaluation and provenance
stages, CLI/help and serialized output/replay are now completed above.

## Worked examples — updated 2026-12-07

The first three examples use independent rows; Example 4 uses clusters. All behavioral
values are invented; image paths stand for your own preprocessed subject-level
maps. The small tables demonstrate syntax, not an adequate study sample size
or a validated scientific finding. Run from the directory containing the named
images and mask. Every image must match the nonempty mask's grid and affine;
use one independent subject per row for Examples 2 and 3. Omitted Group and
Condition columns default to `All`.

The PCA limits below are illustrative, prespecified dimension choices. With
whole-mask images, leaving X at its full rank can force unit correlations.
Choose dimensions before looking at associations or p-values; this command
does not tune them. Example 5 evaluates held-out performance. A tied PCA cutoff is an
error. Existing output files are not overwritten; use fresh prefixes and index
filenames when rerunning.

### 1. Descriptive brain–behavior CCA from a table file

Save this complete whitespace-delimited table as `behavior.txt`. Each InputFile
is one subject's contrast map; Memory is a score and RT is in milliseconds.
Paths in these examples are relative to the working directory.

```text
Subj Memory RT  InputFile
s01  12     620 s01_contrast.nii.gz
s02  15     580 s02_contrast.nii.gz
s03  11     650 s03_contrast.nii.gz
s04  18     540 s04_contrast.nii.gz
s05  14     610 s05_contrast.nii.gz
s06  16     590 s06_contrast.nii.gz
s07  10     630 s07_contrast.nii.gz
s08  17     560 s08_contrast.nii.gz
s09  13     600 s09_contrast.nii.gz
s10  19     570 s10_contrast.nii.gz
s11  15     640 s11_contrast.nii.gz
s12  12     550 s12_contrast.nii.gz
```

```sh
3dCCA -behav Memory,RT -cca_pca_x 2 \
      -dataTableFile behavior.txt -mask group_mask.nii.gz \
      -prefix descriptive.nii.gz
```

This retains at most two brain dimensions and both behavior dimensions, giving
at most two canonical pairs. Their rank sum is at most 4, below the centered
observation-space dimension of 11. This avoids forced intersections but does
not guarantee identifiable directions or useful generalization.

Inspect `descriptive.cca.1D` for fitted correlations and mode flags,
`descriptive.cca_y.1D` for behavior weights/loadings, and
`descriptive.cca_loading.nii.gz` with `descriptive.cca_loading_valid.nii.gz`
for brain loadings and their validity. `descriptive.cca_scores.1D` follows table
row order; `descriptive.cca.json` records ranks, PCA requests and provenance.
No p-values are computed. Loadings describe association with the fitted scores;
they are not voxelwise significance maps.

### 2. Unrestricted permutation inference with an inline table

Here `subjects.nii.gz` contains eight subject maps, ordered s01 through s08.
Sub-brick selectors are zero-based. Quote selectors in shell commands so that
shell globbing does not interpret the brackets. The complete table is included
inline; the backslashes continue one command across lines.

```sh
3dCCA -behav Memory,RT -cca_pca_x 2 \
      -mask group_mask.nii.gz -prefix association.nii.gz \
      -permute_test -permute 4999 -permute_seed 17 \
      -permute_save association.idx \
      -dataTable \
      Subj Memory RT  InputFile \
      s01  12     620 'subjects.nii.gz[0]' \
      s02  15     580 'subjects.nii.gz[1]' \
      s03  11     650 'subjects.nii.gz[2]' \
      s04  18     540 'subjects.nii.gz[3]' \
      s05  14     610 'subjects.nii.gz[4]' \
      s06  16     590 'subjects.nii.gz[5]' \
      s07  10     630 'subjects.nii.gz[6]' \
      s08  17     560 'subjects.nii.gz[7]'
```

This tests the ordered canonical-correlation family using 4,999 random
arrangements plus identity. The rank sum is at most 4, below `n-1 = 7`.
Read `association.cca_inference.1D`: use `p_fwer` for the ordered family and
check `raw_valid`, `closed_valid` and `test_flags` before interpreting a result.
The first hypothesis tests all retained canonical correlations jointly; the
second tests the remaining correlation after accounting for the first.
Individual voxel loadings are not tested.

To replay, rerun this command with a new prefix, replace the three generation
options (`-permute 4999`, `-permute_seed 17`, and
`-permute_save association.idx`) with `-permute_load association.idx`, and keep
`-permute_test`, the same table, images, mask and PCA choices. Saving or loading
indices alone does not compute p-values. Repeated visits, related subjects and
other designs needing restricted exchangeability are not supported for inference.

### 3. Common-nuisance partial CCA with a written-out table

Save this as `partial_behavior.txt`. Age (years) and Motion (here, mean framewise
displacement in millimeters) are numeric nuisance columns. The same columns
plus an automatically included intercept are removed from both blocks.

```text
Subj Memory RT  Age Motion InputFile
s01  12     620 31  0.10   s01_contrast.nii.gz
s02  15     580 28  0.12   s02_contrast.nii.gz
s03  11     650 35  0.08   s03_contrast.nii.gz
s04  18     540 26  0.15   s04_contrast.nii.gz
s05  14     610 42  0.09   s05_contrast.nii.gz
s06  16     590 38  0.11   s06_contrast.nii.gz
s07  10     630 29  0.18   s07_contrast.nii.gz
s08  17     560 45  0.07   s08_contrast.nii.gz
s09  13     600 33  0.14   s09_contrast.nii.gz
s10  19     570 40  0.13   s10_contrast.nii.gz
s11  15     640 24  0.06   s11_contrast.nii.gz
s12  12     550 36  0.16   s12_contrast.nii.gz
```

```sh
3dCCA -behav Memory,RT -nuisance Age,Motion -cca_pca_x 2 \
      -dataTableFile partial_behavior.txt -mask group_mask.nii.gz \
      -permute_test -permute 4999 -permute_seed 17 \
      -permute_save partial.idx -prefix partial.nii.gz
```

For this table, `[intercept, Age, Motion]` has rank 3, leaving `d = 12-3 = 9`
residual dimensions. The retained rank sum is at most 4. PCA is fitted after
nuisance removal, and the output scores/loadings describe residual association.
Read `partial.cca_inference.1D` with the same validity and `p_fwer` checks as
Example 2. To fit descriptively, omit all four permutation options.

The saved `partial.idx` permutes nine residual coordinates, not twelve subject
rows. It is bound to the nuisance design and residual basis; do not reuse the
subject-row stream from Example 2. Independent Gaussian errors support this
rotated-basis inference; arbitrary non-Gaussian errors need not. Separate
nuisance designs for X and Y and general repeated-subject inference remain
future work. Held-out common-nuisance evaluation is in Example 5.


### 4. Matched two-visit clusters, with optional cluster nuisance

Save this complete illustrative table as visits.txt. Visit roles are matched
across six independent subjects; Age is baseline age, repeated within subject.
These 12 rows demonstrate syntax, not an adequate calibration or study size.

```text
Subj Observation Visit Age Memory RT InputFile
s01  s01_b       base  22  12 620 s01_base.nii.gz
s01  s01_f       follow 22 14 590 s01_follow.nii.gz
s02  s02_b       base  27  15 580 s02_base.nii.gz
s02  s02_f       follow 27 16 570 s02_follow.nii.gz
s03  s03_b       base  31  11 650 s03_base.nii.gz
s03  s03_f       follow 31 13 610 s03_follow.nii.gz
s04  s04_b       base  36  18 540 s04_base.nii.gz
s04  s04_f       follow 36 17 550 s04_follow.nii.gz
s05  s05_b       base  42  14 610 s05_base.nii.gz
s05  s05_f       follow 42 15 580 s05_follow.nii.gz
s06  s06_b       base  48  16 590 s06_base.nii.gz
s06  s06_f       follow 48 18 560 s06_follow.nii.gz
```

```sh
3dCCA -behav Memory,RT -cca_pca_x 2 \
      -cluster Subj -cluster_order s01,s02,s03,s04,s05,s06 \
      -member_role Visit -role_order base,follow -row_id Observation \
      -dataTableFile visits.txt -mask group_mask.nii.gz \
      -permute_test -permute_exact -permute_save visits.idx \
      -prefix visits.nii.gz
```

This enumerates 6! = 720 whole-subject arrangements. Add
  -cluster_nuisance Age -cluster_drop s01,s06
and change the prefix/index paths to fit role-specific intercepts and age
slopes with the Gaussian cluster-error assumption. Here r=2, the residual
dimension is (6-2)*2=8 and the exact group has 4!=24 arrangements, giving very
coarse p-values. For role intercepts alone, use -cluster_intercepts instead.
These models have different nuisance assumptions; choose before viewing results.

Replay with the same cluster/nuisance/selection/PCA/table options and a fresh
prefix, replacing -permute_exact -permute_save visits.idx with
-permute_load visits.idx. Keep -permute_test to request inference. Read
.cca_rows.1D alongside .cca_scores.1D and inspect the JSON coordinate/selection
provenance. Use the same validity flags as the independent-row examples.

### 5. Grouped evaluation with a written-out table


The following invented table has eight subjects, two rows each, and four
prespecified folds. Use preprocessed, geometrically matching maps and a mask
chosen independently of these held-out outcomes. Repeated rows of each subject
stay together. Real studies need adequately sized independent training/test units.

```sh
cat > evaluation.txt <<'EOF'
ID   Subj Unit Fold Holdout Memory RT  Age InputFile
s01a s01  s01  f1   test    12     510 24  s01a.nii.gz
s01b s01  s01  f1   test    13     495 24  s01b.nii.gz
s02a s02  s02  f1   test    15     470 31  s02a.nii.gz
s02b s02  s02  f1   test    14     480 31  s02b.nii.gz
s03a s03  s03  f2   train   10     540 27  s03a.nii.gz
s03b s03  s03  f2   train   11     520 27  s03b.nii.gz
s04a s04  s04  f2   train   17     445 40  s04a.nii.gz
s04b s04  s04  f2   train   16     460 40  s04b.nii.gz
s05a s05  s05  f3   train   14     490 35  s05a.nii.gz
s05b s05  s05  f3   train   15     475 35  s05b.nii.gz
s06a s06  s06  f3   train   19     420 29  s06a.nii.gz
s06b s06  s06  f3   train   18     435 29  s06b.nii.gz
s07a s07  s07  f4   train   11     530 44  s07a.nii.gz
s07b s07  s07  f4   train   12     515 44  s07b.nii.gz
s08a s08  s08  f4   train   16     455 38  s08a.nii.gz
s08b s08  s08  f4   train   17     440 38  s08b.nii.gz
EOF
```

#### 5a. Prespecified grouped four-fold evaluation, without nuisance:

```sh
3dCCA -dataTableFile evaluation.txt -behav Memory,RT -mask group_mask.nii.gz \
    -row_id ID -eval_unit Unit -eval_fold Fold -eval_order f1,f2,f3,f4 \
    -eval_modes 2 -cca_pca_x 2 -prefix grouped
```

Read grouped.cca_eval.json: folds[].test identifies held-out rows, folds[].values
contains signed correlations, and mean/count reports complete-fold aggregation.
Do not compare fold scores as if their axes were fitted jointly.

#### 5b. Fixed holdout with train-only common-nuisance adjustment:

```sh
3dCCA -dataTableFile evaluation.txt -behav Memory,RT -mask group_mask.nii.gz \
    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed \
    -eval_modes 2 -cca_pca_x 2 -nuisance Age -prefix holdout
```

All transforms are fitted on the six train subjects. The two test subjects are
projected with those frozen transforms. Inspect status and flags before values.
Do not pick between 5a/5b or PCA choices using their held-out results.

#### 5c. Verify the serialized fixed-holdout result with the same inputs:

```sh
3dCCA -dataTableFile evaluation.txt -behav Memory,RT -mask group_mask.nii.gz \
    -row_id ID -eval_unit Unit -eval_fold Holdout -eval_fixed \
    -eval_modes 2 -cca_pca_x 2 -nuisance Age \
    -eval_load holdout.cca_eval.json -prefix holdout_replay
```

Successful replay writes an identical holdout_replay.cca_eval.json. Keep the
original record unchanged, including formatting, for strict verification.

## Command and module boundaries

```text
3dCCA -behav Memory,RT -cca_pca_x 10 \
      -dataTableFile behavior.txt -mask group_mask.nii.gz -prefix cca.nii.gz
```

Add `-nuisance Age,Motion` for common-nuisance partial CCA, and the existing
`-permute_test` plus generation/save or load options for inference. The old
`-method cca -mode behavior` selectors remain accepted as optional migration
aliases in `3dCCA`. `3dPLS -method cca` reports that CCA has moved; it never invokes
an unrelated installed executable implicitly. Other CCA methods/modes are not
silently accepted. Both commands require an explicit mask.

Output `.cca.*` suffixes and serialized index formats remain unchanged. The
legacy `3dPLS_PERMUTATIONS` and `3dPLS_CCA_RESIDUAL` magic strings identify frozen
file formats, not the executable that must read them. Previously saved CCA
indices remain replayable, subject to the same design/basis verification.

- `src/3dCCA.c`: CCA-only options, help, provenance and output orchestration.
- `src/thd_cca.[ch]`: dataset-independent fitting, projection, sequential tests,
  common-nuisance residual basis and degeneracy policy.
- `src/thd_cca_io.[ch]`: restricted row alignment/replay and C2 grouped
  evaluation, provenance, deterministic JSON output and strict verification.
- `src/thd_multivar_io.[ch]`: shared checked mask/volume input, geometry, map/text
  output, path collision checks and permutation index construction/verification.
- Existing `thd_linalg`, `thd_sampleset`, `thd_datatable` and `thd_permute` provide
  the common infrastructure. The existing complete-profile design validator
  and subject-to-row mapping from `thd_pls` remain shared: extracting them into
  another design module is not needed to change the executable boundary safely.
- `src/pmolfese/tests/test_cca.c`: CCA unit/allocation-failure contracts.
- `tests/scripts/test_3dCCA.py`: independent main-suite entry points using
  `AFNI_CCA_BIN`; CTest registers each case with the `3dCCA` label.
- Frozen research/reference scripts stay at their original paths under
  `src/pmolfese/tests/pls_audit` so existing imports and recorded protocols keep
  working. The combined calibration adapter links both numerical modules.

## Scientific contracts and future CCA gates

The classical CCA contract below is implemented for the supported scope. Ridge
and sparse CCA remain future work, with separate validation requirements.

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

The M9a objective, penalty units, primal/dual references and nested-tuning
contract, frozen C fitting/projection and production nested orchestration/
provenance, CLI/help/examples and strict serialized replay are completed above.
Fixed/tuned ridge inference remains gated. Keep objective roots,
training score Pearson correlations and held-out correlations distinct;
regression of Y on X is not rCCA. The contract specifies the limited large-ridge
directional relationship to covariance SVD, without claiming score equivalence.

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

## C0 extraction validation — 2026-12-02

The extraction is complete for the existing supported scope. The CCA
implementation is text-identical to the saved pre-extraction source after
renaming its three private allocation/error/tail helpers. No fitting equations,
rank/gap thresholds, degeneracy policies or inferential rules changed.

- Make and CMake build both commands, both unit tests and the audit adapters.
  Both build registrations and the installation component list include 3dCCA.
- 23 CCA scenarios match the pre-split executable exactly in fitting outputs,
  null statistics, p-values, flags, maps/geometry and replay streams. Eight
  PLSC/PLSR baseline scenarios also match exactly. Only executable identity and
  redundant CCA selector arguments are normalized; numerical values are not.
- Legacy saved CCA indices replay unchanged; default syntax, old selectors,
  inline/file tables and rejected cross-program options pass both builds.
- 53/53 labeled CTests pass, including the four standalone CCA cases and new
  CCA unit target. Main-suite pytest passes 14/14 per build (10 PLS, 4 CCA), using
  explicit AFNI_PLS_BIN/AFNI_CCA_BIN and --noconftest for these synthetic modules.
- The unchanged PLSC release audit passes 39/39. Independent CCA fitting/tail/
  residual oracles and all 22 prior whitening regressions pass both builds.
  AddressSanitizer/UBSan and allocation-failure cleanup pass for both modules.
- Fresh frozen eight-scenario partial-CCA calibration passes 16,000 datasets
  per build with zero failed/undefined outcomes. Every p-vector and flag matches
  the pre-extraction calibration exactly. This is a build/extraction confirmation
  on the existing fixed seeds, not new independent simulation evidence.
- External sklearn/MVPA PLSR comparisons, the beta-pipeline and surface-equivalence
  regressions pass. Existing unrelated edits and the historical audit manifest
  were preserved; no history entry was added during extraction.

`3dPLS.c` decreased from 4,126 to 2,971 lines including help/comments. The new
`3dCCA.c` has 835 lines, `thd_cca.c` 918, and the shared `thd_multivar_io.c` 692.
Line counts describe separation of responsibilities, not a performance claim.
The common I/O module prevents duplicated mask/geometry/write/replay code.

Machine-readable extraction evidence and current source hashes are in
`src/pmolfese/tests/pls_audit/cca_extract_manifest.json`. Detailed local logs
are `/tmp/cca-extract-*`. Existing independent numerical audits remain under
`pls_audit` to preserve their recorded paths; the command-facing suites are split.

No new CCA or PLS method was added. M8d, separate nuisance designs, held-out
nuisance fitting and regularized CCA retain their independent gates. Linux and
public-data release validation remain outstanding. PLS priorities will be
discussed separately after this extraction.

## Preserved numerical contracts and evidence

The following records are historical, copied from Sections 35–37 of the PLS
plan. Their references to `3dPLS`, `thd_pls`, old test counts and the old shared
unit test describe where the code lived at validation time. Current paths and
commands are above. Their thresholds, seeds, budgets, failures and scope limits
are preserved; extraction does not retrospectively change validation evidence.

## 35. M8a — classical CCA fitting contract and validation (2026-12-02)

The user authorized starting M8 before the remaining M6 release gates close.
This slice implements fitting and a shared train-only projection API, not CCA
inference or CLI cross-validation. Existing PLSC/PLSR thresholds are unchanged.

- `-method cca -mode behavior -behav ...` pools all table rows with equal row
  weight. Group/Condition are metadata, not residualization or group tests.
  Repeated rows do not become independent subjects; no inferential claims.
- Center each original feature using training means only. Do not standardize
  before optional PCA. Use sample covariance normalization (`n-1`). Thin SVD
  whitening avoids a voxel-by-voxel covariance allocation. Retain each block's
  singular values above `-rank_tol * largest` (default existing 1e-10), capped
  at `n-1`. Reject a zero-rank block; retain constant features as zero weights
  and undefined structure correlations (explicit validity outputs).
- Optional prespecified `-cca_pca_x K` / `-cca_pca_y K` cap retained block ranks.
  A cap exceeding numerical rank uses available rank and records both values.
  Reject a cap that cuts a tied PCA eigenspace (relative singular gap <=1e-6).
  All centering, rank selection, PCA and coefficients come from training rows.
- SVD of the two whitened observation bases' cross-product gives descending
  canonical correlations and original-feature coefficients. Training canonical
  scores have sample variance one. Loadings are correlations of original
  features with their own block's canonical scores. Joint signs use the first
  largest-magnitude X coefficient as the positive pivot.
- Return all `min(retained_rank_x, retained_rank_y)` pairs, including zero
  correlations. Flag rho <= rank_tol as zero, and absolute pairwise gaps <=1e-6
  as tied. These flags describe unidentified individual directions; a returned
  basis is descriptive, not an identified component or uncertainty estimate.
  Report the forced intersection dimension `max(0,rx+ry-(n-1))` and warn when
  positive. Do not interpret structural unit correlations as evidence.
- Separate CCA outputs; no PLSC statistics, BSRs, alignment or uncertainty are
  repurposed. Unsupported inference, PLSR options, PLSC normalization, contrasts,
  split-half and CV options fail explicitly before output creation.
- Validation: independent covariance/eigen whitening, full-rank QR/SVD fitting
  reference based on PermCCA's fitting equations (normalize scores to sample
  variance one), analytic zero/tied/rank-deficient/wide cases, train-only
  projection and allocation-failure contracts, output geometry/validity/error
  tests, then unchanged PLSC/PLSR regressions in both build systems.
  No MATLAB/Octave execution is claimed for the translated fitting reference.

Reference: [PermCCA fitting helper](https://github.com/andersonwinkler/PermCCA/blob/f08f686c3cf47742320a0707e03effca8b896ebf/permcca.m),
functions `cca`/`center`. The pinned file SHA-256 is
`61902bc80dcc0e30a28301db251a721f2a4475ff0c8c8ae917aa55501a77ad60`. Its unrestricted full-rank coefficients use sqrt(N);
our explicitly declared sample-variance convention uses sqrt(N-1). Rank-aware
SVD truncation extends fitting to deficient/wide blocks. Sequential/null-space,
nuisance and restricted-exchangeability inference remain later M8 work.


Implemented in `3dPLS.c` and `thd_pls.[ch]`; no linalg, permutation, regression,
build-registration or other authors' sources changed for M8a. New tests live in
`src/pmolfese/tests/pls_audit/test_cca.py`, the existing `test_pls.c` contract
suite, and the PLS-specific main-suite pytest module. The fetched reference is
under `/tmp/pls-m8-reference`, outside the source tree.

Validation completed on macOS ARM64 using explicit Make and CMake binaries:

- Eleven CCA numerical scenarios per build: full-rank unequal dimensions in
  both directions, scalar CCA, duplicate/constant features, wide saturated
  design, wide PCA, two-block PCA, overlarge PCA requests, tied, zero and
  near-tied correlations. Independent covariance/eigen and full-rank QR/SVD
  comparisons pass. Text checks use rtol=1e-9 / atol=1e-10; float map checks use
  2e-7, matching existing PLSR output precision. No existing tolerance changed.
- Training score covariance/cross-covariance, original-feature coefficients and
  structure correlations, deterministic signs, invariant tied-space projectors,
  rank cutoff, unsupported options, metadata/geometry, mask validity, and
  no-overwrite checks pass. Pooled fitting is unchanged by Group labels.
- Shared C tests pass in Make/CMake and under AddressSanitizer/UBSan: analytic
  zero/tied/wide fits, exact constant-feature handling, tied-PCA rejection,
  separately projected X/Y rows, nonzero training means, hand-derived held-out
  scores, PCA projection, overwritten training buffers and failure at every
  local allocation. Nonfinite direct API/table inputs fail. NIfTI file input
  retains the existing AFNI loader's nonfinite-to-zero convention; this is
  checked explicitly rather than claiming the frontend sees the original NaNs.
- Existing labeled PLS/MVPA/shared regression CTests: **48/48 pass**, including
  surface tests. Main-suite PLS pytest module: **11/11 per build**, using
  `--noconftest` for synthetic tests without the global DataLad harness.
- Unchanged PLSC release audit: **39/39 pass**; external sklearn/3dMVPA PLSR
  comparisons pass in both builds. Eight pre-M8 executable comparisons give
  exactly equal numerical tables, index streams, maps and non-version metadata.
  Only executable identity and the intended M7 -> M8a version label are normalized.
- Build/test logs: `/tmp/pls-m8-*`; PLSC audit report:
  `/tmp/pls-m8-release/report.json`. Source hashes and the reference pin are in
  `pls_audit/manifest.json` under `m8a_cca_v1`.

No whole-repository suite, Linux build, MATLAB/Octave PermCCA execution, public
CCA dataset comparison, or CCA inferential calibration is claimed. The pinned
PermCCA comparison uses its fitting equations only. M8b–d must validate later
mode hypotheses, mixed null/non-null modes, nuisance ranks and restricted
exchangeability before enabling inference; the existing PLSC calibration cannot
substitute for those checks. M6's outstanding release gates remain unchanged.

## 36. M8b — unrestricted sequential CCA protocol (2026-12-02; frozen before validation)

Scope: independent, exchangeable rows, one observation per subject, one Group
and one Condition, no nuisance adjustment. Existing CCA fitting, PCA rank/sign
rules and PLSC/PLSR thresholds remain unchanged. Enable CLI inference only after
its production/reference and declared calibration checks pass.

The nested hypothesis H_k is that population canonical correlations k..K are
all zero. Its permutation interpretation additionally requires independence of
the remaining blocks under the null; zero Pearson correlations alone do not
imply this for arbitrary nonlinear/non-Gaussian dependence. Gaussian partial
nulls and independent global nulls are the declared validation families. Follow the pinned PermCCA construction: augment canonical coefficients
with their Euclidean null-space complement, retain both blocks' full selected
spaces when dimensions differ, remove columns 1..k-1, and refit CCA after each
permutation. For deficient or PCA-reduced blocks work in full-rank retained PCA
coordinates; this is an orthogonal coordinate change in the full-rank case.
Whitening each remaining subspace once is equivalent to refitting after row
permutation, because its within-block covariance is invariant under permutation.
Permute Y rows only, using identity-inclusive saved/replayed row mappings.

Use the log Wilks statistic -sum(log(1-rho_j^2)), inclusive upper-tail counts,
count/arrangements (Monte Carlo B+1 with identity; exact enumeration without
another add-one), and closed-testing adjusted p_k=max(p_1,...,p_k). Reuse the
existing relative 64*DBL_EPSILON numerical tail-tie convention, unchanged.
No per-voxel significance, interval or BSR claims follow from these tests.

Degeneracy remains explicit. CCA's existing per-mode zero/tied flags do not
change. The whole first tail is rotation-invariant even for tied modes. A later
tail beginning inside an observed tied cluster (adjacent absolute gap <=1e-6)
is undefined; a tail after that cluster can have an unadjusted p-value, but its
closed p-value remains undefined if any required earlier test was undefined.
Zero observed tails are retained with statistic zero and p=1 at the existing
rank tolerance, not dropped. Observed structural unit
correlations, or rho >=1-1e-6, make all inferential outputs undefined: do not
regularize, trim, redraw or manufacture significance from a singular Wilks
statistic. Permuted unit correlations (within the existing SVD roundoff bound
64*DBL_EPSILON*n of one) have +infinity statistic and count in the
upper tail. Failed subspace/rank/SVD computations abort the entire test, with no
draw loss. Outputs distinguish direction flags, test validity and closure
validity. Nuisance, repeated observations, multiple groups and restricted
exchangeability remain disabled for this milestone.

Frozen validation:

1. Independent NumPy/SciPy QR/eigen calculations and **unmodified pinned
   PermCCA in MATLAB**, with identical row permutations; MATLAB canoncorr adds
   a fitting cross-check, not a permutation p-value reference. Compare complete
   hypothesis families and unequal block dimensions in both directions.
2. Exact small-n enumerations, Monte Carlo identity/add-one handling, replay,
   all null-space dimensions, tied/zero/unit cases, PCA/rank-deficient cases,
   malformed indices and allocation cleanup. Numerical fit tolerance remains
   rtol=1e-9/atol=1e-10; permutation counts/p-values must agree exactly on
   continuous reference fixtures. Analytic ties use inclusive numerical tails.
3. Fresh production calibration: 2,000 datasets and 1,999 random draws each,
   alpha=.05, fixed seed 2026120209. Eight scenarios (n=60): full Gaussian null
   with p/q=3/3, 5/3, 3/5; rank-one (.8) and rank-two (.85,.6) Gaussian
   alternatives with p/q=5/3; independent t(5) global null p/q=5/3; Gaussian
   PCA global null p/q=10/8 retained 5/3; and rank-one (.8) Gaussian PCA with
   the same dimensions/caps and a prespecified high-variance signal axis.
   Record FWER over the truly null closed hypotheses and rejection of the first
   true-null unadjusted hypothesis. Flag inflation when a one-sided exact
   binomial lower bound at 1-.01/16 exceeds .05 (same M4d diagnostic approach).
   Require zero numerical failures and zero unexpected undefined tests in these
   continuous scenarios. Do not change seeds, budgets, gates or drop outcomes
   after inspecting results. Record power descriptively; it cannot rescue a
   failed null gate. These checks support only this declared distribution/rank
   family, not universal finite-sample validity.
4. Both builds; unchanged PLSC release audit, main-suite PLS tests, shared/library
   regressions, pre-M8b numerical parity and sanitizers. Preserve M6/M8c/d gates.


First full calibration (`/tmp/pls-m8b-calibration-full`) did **not** pass:
22/16,000 datasets failed with EISPACK SVD nonconvergence during tail whitening.
There were no flagged inflation diagnostics among the completed results, but
that does not override the zero-failure gate. The failing inputs are retained
as 22 fixed numerical regressions. Completed canonical tails can already have
orthonormal columns, hence repeated unit singular values. Replacing the
unnecessary tail SVD with twice-reorthogonalized QR computes the same column
space without that convergence problem. Original CCA rank selection, SVD
fitting, tail-count tolerances and calibration thresholds remain unchanged.
A normalized-column QR residual <= the existing rank tolerance is still a
hard failure; no dimension is dropped. Full unchanged-protocol reruns and
reference parity are required before enabling the CLI.


### M8b validation result — completed for the declared scope

The corrected QR implementation passed the full frozen protocol in **both**
Make/GCC14 and CMake/Clang builds: 16,000 distinct datasets per run, 1,999 random
permutations plus identity for every dataset, zero numerical failures, zero
unexpected undefined families and zero flagged inflation diagnostics. Every
per-dataset raw/closed p-value and flag agrees exactly between builds. The
CMake run uses the same frozen datasets/seeds for compiler confirmation, not
an additional 16,000 independent datasets.

| Scenario | FWER rejections / 2,000 | Rate | First true-null raw rejection rate |
| --- | ---: | ---: | ---: |
| Gaussian global null, equal dimensions | 102 | 5.10% | 5.10% |
| Gaussian global null, wider X | 111 | 5.55% | 5.55% |
| Gaussian global null, wider Y | 86 | 4.30% | 4.30% |
| Gaussian rank-one alternative | 97 | 4.85% | 4.85% |
| Gaussian rank-two alternative | 89 | 4.45% | 4.45% |
| Independent t(5) global null | 103 | 5.15% | 5.15% |
| PCA Gaussian global null | 96 | 4.80% | 4.80% |
| PCA Gaussian rank-one alternative | 89 | 4.45% | 4.45% |

These are simulation diagnostics under the declared gate, not a proof for every
sample size, distribution or data-driven analysis choice. The help states the
remaining-block independence assumption; zero correlation alone does not
justify permutation under arbitrary nonlinear dependence.

**Independent references:** the pinned, unmodified `permcca.m` was executed
in MATLAB R2026a Update 3 (26.1.0.3276743). All seven continuous reference
fixtures have exactly matching closed-testing p-values: exact equal dimensions,
exact unequal dimensions in both directions, Monte Carlo unequal dimensions in
both directions, PCA and rank deficiency (full-rank retained coordinates).
MATLAB `canoncorr` also matches their fitted correlations. Separate SciPy
QR/null-space calculations match every null statistic and raw count/p-value.
Analytic zero/tied/unit-root cases use the declared degeneracy and numerical-tie
policy rather than treating an arbitrary PermCCA basis as a unique direction.
No parametric `canoncorr` p-values are substituted for permutation results.

**CLI:** `-method cca -mode behavior -permute_test` accepts the existing
`-permute`/`-permute_exact` plus `-permute_save`, or verified `-permute_load`.
Exactly one Group, one Condition and one row per subject are required. Mapping
operations alone remain descriptive. New `.cca_inference.1D` and
`.cca_permutation.1D` outputs retain raw/closed p-values, counts, flags and every
null statistic; JSON records the hypothesis family. Undefined inferential
values remain NaN/null, with explicit flags and count=-1. No direction flags,
rank/gap cutoffs or existing PLSC/PLSR test thresholds changed.

**Regression validation:** both builds pass eleven inference fixtures, replay,
invalid-index, output-collision, unsupported-design and descriptive-only tests,
plus all 22 fixed whitening-failure regressions. The shared C tests cover
allocation cleanup, zero and unit roots, tied cuts and closure, and pass
AddressSanitizer/UBSan. Existing labeled CTests pass **48/48**; the synthetic
main-suite PLS pytest module passes **12/12 per build** (`--noconftest`, without
the global DataLad harness). The unchanged PLSC audit passes **39/39**. External
sklearn/MVPA PLSR, Make beta-pipeline and surface-equivalence tests pass.
Nineteen same-build pre-M8b comparisons (eight PLSC/PLSR and eleven CCA fit-only)
match exactly in numerical tables, index streams, maps and non-version metadata;
only executable identity and the M8a -> M8b version tag are normalized.

Changed sources are `3dPLS.c`, `thd_pls.[ch]`, the PLS calibration/unit/main-suite
tests and new CCA audit/reference scripts, plus this plan and its audit manifest.
No shared linalg/regression/permutation algorithms or build registrations changed.
Pre-existing edits outside this scope, including the history file, were checked
against the start-of-task diff and preserved.

Reproduction entry points (explicit binary paths required):

- `test_cca_inference.py --driver PATH --export-matlab /tmp/cca-fixtures.mat`
  compares the production adapter to the independent oracle and exports the
  continuous fixtures. The adapter is the existing `thd_pls_calibration` target.
- `cca_permcca_reference('/tmp/cca-fixtures.mat', '/tmp/cca-reference.json',
  '/tmp/pinned-PermCCA-directory')` runs the unchanged external reference and
  `canoncorr` in MATLAB. Put the audit directory on MATLAB's path first.
- `calibrate_cca.py --driver PATH --out NEW_DIRECTORY` runs the complete frozen
  eight-scenario protocol; `--smoke` is explicitly not a calibration pass.
- `test_cca_inference_cli.py --bin PATH` runs the new CLI contracts. The
  PLS-specific pytest module includes this case automatically.

Local evidence: `/tmp/pls-m8b-calibration-full` preserves the failed first run;
`/tmp/pls-m8b-calibration-qr` and `/tmp/pls-m8b-calibration-cmake` contain the
passing full reports. `/tmp/pls-m8b-matlab-qr.json` records actual MATLAB/PermCCA
results. Other build/audit logs use `/tmp/pls-m8b-*`; PLSC regression details are
in `/tmp/pls-m8b-release/report.json`. The manifest records source/reference
hashes and the preserved calibration binaries used for these reports.

M8b is complete for this scope. M8c nuisance handling, M8d restricted inference,
CLI held-out evaluation, public-data CCA comparison and Linux validation remain
outstanding. M6's independent release gates are unchanged.

## 37. M8c — common-nuisance partial CCA (2026-12-02; protocol frozen before validation)

Start with unrestricted partial CCA: the same finite numeric nuisance columns
are removed from X and Y, with an intercept always included. Independent rows,
one group and one condition are required. Part/bipartial CCA, restricted
exchangeability and held-out nuisance estimation remain outside this step.

The residual basis Q has n rows and d=n-rank([1,Z]) columns, Q'Q=I and
QQ'=I-[1,Z][1,Z]+. Center and normalize nonconstant nuisance columns before
relative-rank determination with the existing rank tolerance; duplicate and
constant columns do not consume extra degrees of freedom. Construct a
deterministic orthogonal complement using Householder transformations. Fit
Q'X and Q'Y in double precision WITHOUT centering these coordinates again;
use covariance denominator d and retained-rank capacity d. Project original
row scores through Q. Columns with residual norm <= rank_tol times their
original centered norm are numerically explained by nuisance and become zero;
zero residual rank in either block is a hard error. Preserve the existing
1e-6 PCA/canonical gap, 1e-10 default rank cutoff, unit-root guards, zero-tail
p=1, tied-cut/closure undefined rules and identity-inclusive counting.
No failed fit or arrangement may be dropped or redrawn.

Permutation maps index d residual coordinates, not n subjects. Replay must
identify the nuisance design and residual basis; old subject-row maps are not
compatible. Never claim that rotating residuals preserves an original block
structure. The Gaussian independent-error model guarantees exchangeability in
this basis; non-Gaussian calibration is a robustness check, not a proof of
exchangeability for arbitrary independent errors.

Validation fixed before examining results:
- Independent SciPy QR/SVD checks of the projector, residual fits, original-row
  scores and every sequential statistic; rtol=1e-9, atol=1e-10, exact count/p
  equality. Include unequal dimensions, PCA, redundant/constant nuisance,
  explained features, zero/tied/unit/forced modes, invalid inputs and maps.
- Execute the unmodified pinned PermCCA source from Section 36. Its default
  basis is not unique and its centering helper drops an explicit intercept.
  Synchronize bases through its existing matrix-valued Sel argument (S=Q);
  this reconstructs Q through its projector formula and keeps the intercept
  excluded. This is a reference adapter, NOT validation of restricted Theil
  inference. Also compare independent original-row residual fitting in MATLAB.
- Fresh calibration: seed 2026120217; 2000 datasets/scenario, 1999 random draws
  plus identity, alpha=.05. Eight n=60 scenarios: Gaussian global null with
  (p,q)=(3,3),(5,3),(3,5); rank-one (.8) and rank-two (.85,.6) alternatives
  with (5,3); t5 independent-error null (5,3); PCA null and rank-one (.8) with
  (10,8), caps (5,3). Each has three fixed nuisance columns (linear trend,
  alternating binary indicator and quadratic trend), intercept, and strong
  fixed nuisance effects in both blocks. Keep the previous binomial rule:
  simultaneous one-sided lower99 bounds (family=16) for true-null FWER and
  first-true-null raw rejection must not exceed .05; zero failures/undefined.
  No adaptive seeds, thresholds, budgets, scenario exclusions or retries.
- Both Make/CMake, previous CCA references/calibration regressions, existing PLS
  and authored-program regressions, baseline parity, allocation/sanitizer checks.

Status: completed for the declared common-nuisance scope; evidence below.


### M8c validation result — completed for common-nuisance partial CCA

**Implementation:** `-method cca -mode behavior -nuisance Age,Motion` removes
those numeric table columns plus an intercept from both blocks. The shared
`THD_cca_partial_fit`, `THD_cca_partial_scores` and `THD_cca_partial_test` API
owns the residual basis, double coordinates and original-row score projection.
The original CCA fit/test now shares its fitting/statistic engine with an explicit
residual-coordinate branch; ordinary CCA retains its original centering and
normalization. No linalg, regression or permutation-library algorithm changed.

Residual PCA, coefficients, loadings, unit-root capacity and score normalization
use d, not n-1. Numerically explained features retain zero weights and undefined
loadings. Zero/tied directions, undefined tied cuts, blocked closure and observed
unit-root families retain the M8b policies. Every failed fit aborts inference;
no redraw or arrangement exclusion is used. The help distinguishes residual
loadings/scores and zero coordinate offsets from a held-out nuisance model.

`-permute`, `-permute_exact`, `-permute_save` and `-permute_load` work with the
new `3dPLS_CCA_RESIDUAL 1` stream. It binds nuisance names/float values, original
row labels, rank tolerance, basis algorithm and every basis element to the
regenerated residual-coordinate maps. Subject-row streams, altered nuisance
values/bases/maps, trailing records and output collisions fail explicitly.
A basis difference across numerical builds also fails strict replay; it is
never treated as permission to apply a map to a different rotation. Mapping
options alone remain descriptive until `-permute_test` is requested.

**Independent checks:** twelve fixed scenarios pass SciPy projector, covariance
Eigen/QR fitting, original-feature coefficient/score/loading, complete-tail and
count/closure checks at unchanged rtol=1e-9 and atol=1e-10. Counts, p-values and
flags agree exactly. This includes unequal dimensions, PCA, constant/redundant
nuisance, explained features, zero/tied/unit/forced modes, exact enumeration,
replay and malformed input/maps. The CLI tests exercise the same twelve cases,
map validity, original-row score order, metadata, restrictions and help.
Allocation-failure tests cover fit, score scratch and inference cleanup.

**External reference:** eight continuous fixtures pass the unmodified PermCCA
commit/SHA pinned in Section 36, executed in MATLAB R2026a Update 3. Raw confounded
inputs retain nuisance effects; only the declared residual PCA/rank reduction
is applied in feature space before the reference call. `Sel=Q` synchronizes the
basis, including explicit exclusion of the intercept, and its reconstruction
is checked independently. All canonical correlations match at 1e-9/1e-10 and all
closed p-values match exactly. MATLAB `canoncorr` independently matches fitting
on original-row residuals from `[1,Z]`. No parametric p-values are substituted.
This matrix-argument adapter does not validate restricted Theil inference, nor
does it claim identical Monte Carlo results under different arbitrary bases.

**Fresh calibration:** both Make and CMake pass the frozen eight-scenario,
2000-dataset/scenario, 1999-draw-plus-identity protocol (seed 2026120217).
All 16,000 datasets per build have zero failures and zero undefined tests.
Every p-vector and degeneracy flag agrees exactly between builds. These are
compiler confirmations on the same datasets, not two independent simulations.

| Scenario | True-null FWER | First true-null raw rejection | Failures / undefined |
| --- | ---: | ---: | ---: |
| Gaussian null, 3/3 | 0.0510 | 0.0510 | 0 / 0 |
| Gaussian null, 5/3 | 0.0585 | 0.0585 | 0 / 0 |
| Gaussian null, 3/5 | 0.0510 | 0.0510 | 0 / 0 |
| Gaussian rank one | 0.0475 | 0.0475 | 0 / 0 |
| Gaussian rank two | 0.0525 | 0.0525 | 0 / 0 |
| t5 independent-error null | 0.0530 | 0.0530 | 0 / 0 |
| PCA null | 0.0520 | 0.0520 | 0 / 0 |
| PCA rank one | 0.0535 | 0.0535 | 0 / 0 |

All simultaneous one-sided binomial lower99 bounds are <=.05 under the frozen
family=16 rule. The three non-null scenarios have first-mode power 1.0. This
is finite-simulation evidence for the declared scenarios. The t5 result is a
robustness check; an arbitrary rotation does not generally preserve independent
non-Gaussian errors' exchangeability. The help states this limitation.

**Regression checks:** Make/CMake builds; 49/49 labeled CTests; 13/13 synthetic
main-suite pytest cases per build; unchanged 39/39 PLSC release audit; prior
M8b fixtures and all 22 whitening-failure regressions; external sklearn/MVPA
PLSR; beta-pipeline and surface equivalence; allocation-failure tests and
AddressSanitizer/UBSan pass. Thirty same-build baseline comparisons (eight
PLSC/PLSR, eleven CCA fit-only, eleven unrestricted CCA inference) match exactly
in numerical outputs, mappings and non-version metadata. Only argv[0] and the
M8b -> M8c version tag are normalized. No thresholds were loosened.

Reproduction entry points in `src/pmolfese/tests/pls_audit`:

- `test_cca_partial.py --driver PATH --export-matlab /tmp/partial.mat` checks the
  existing production calibration adapter and exports raw reference fixtures.
- `cca_partial_permcca_reference('/tmp/partial.mat','/tmp/reference.json',
  '/tmp/pinned-PermCCA-directory')` executes the unmodified MATLAB reference.
- `calibrate_cca_partial.py --driver PATH --out NEW_DIRECTORY` runs the frozen
  complete calibration; `--smoke` never counts as a gate pass.
- `test_cca_partial_cli.py --bin PATH` validates CLI/output/replay behavior.
  It is also registered in the main PLS pytest module and CTest.

Results and source/reference hashes are recorded under `m8c_cca_partial_v1` in
`manifest.json`; local detailed logs are `/tmp/pls-m8c-*`. Changes stay within
`3dPLS.c`, `thd_pls.[ch]`, PLS tests/registration and this plan/manifest. Existing
unrelated edits, including the history file, were preserved.

**Outstanding:** M8d requires a restricted-exchangeability construction,
independent exact reference cases and its own calibration before enabling
blocks. Separate part/bipartial nuisance designs and held-out nuisance fitting
need separate contracts/validation. M6 still needs Linux Make/CMake, a pinned
public-data comparison and final release review; this step closes none of those.
