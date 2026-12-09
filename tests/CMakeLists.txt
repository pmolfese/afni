project(TESTS)
#
# Tests -- building/running is aggregated within a separate directory so they do not
# interact/pollute main build space
#
# yoh: for some reason WORKING_DIRECTORY is not quite working for me says BAD_COMMAND
# for the binary to be executed.  That is why this solution with tests/ directory
#

add_test(afni:start ../../tests/scripts/utils/xvfb-driver -- afni -com
         "OPEN_WINDOW axialimage; SAVE_JPEG axialimage test1; QUIT"
)

# TODO: figure out how to reference it correctly, or just copy to this target tests/
# build directory Allow for 1 error and 2 failures reported -- due to the ones upon exit
add_test(
  do.examples
  ../../tests/scripts/utils/xvfb-driver
  -e
  0
  -f
  0
  --
  @DO.examples
  -auto_test
)
set_tests_properties(do.examples PROPERTIES LABELS GLX)

if(TARGET 3dInSync)
  add_test(
    NAME 3dInSync:edges-oracle
    COMMAND
      ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/run_insync_edges.py
      --bin $<TARGET_FILE:3dInSync>
  )
  set_tests_properties(3dInSync:edges-oracle PROPERTIES LABELS "3dInSync;numeric;unit")

  # Exercise the selection, model-export and inference modules in the CMake
  # binary, not just the separate Makefile-based development build.
  foreach(insync_gate selection estimation models inference)
    add_test(
      NAME 3dInSync:window-${insync_gate}
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/run_insync_${insync_gate}.py
        --program $<TARGET_FILE:3dInSync>
    )
    set_tests_properties(3dInSync:window-${insync_gate} PROPERTIES
      LABELS "3dInSync;numeric;integration;window"
      ENVIRONMENT "OMP_NUM_THREADS=2")
  endforeach()

  # Integration smoke tests: repeated conditions, the 3dISC pair-map bridge,
  # tail options, -missing, -memory_limit, and -zcensor. The script uses 3dinfo
  # and 1dcat from the same directory as 3dInSync, and bash process substitution.
  if(TARGET 3dinfo AND TARGET 1dcat)
    find_program(BASH_PROGRAM bash)
    if(BASH_PROGRAM)
      add_test(
        NAME 3dInSync:integration
        COMMAND
          ${BASH_PROGRAM}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_insync_integration.sh
          $<TARGET_FILE:3dInSync>
      )
      set_tests_properties(3dInSync:integration PROPERTIES LABELS "3dInSync;integration")
    endif()
  endif()

  # Memory-reduction options: compact in-mask store, -roi_only, -float16, and
  # -zcensor through those paths, on small synthetic data.
  if(TARGET 3dUndump AND TARGET 3dTcat AND TARGET 3dcalc AND TARGET 3dBrickStat
     AND TARGET 3dROIstats AND TARGET 1dtranspose)
    find_program(BASH_PROGRAM bash)
    if(BASH_PROGRAM)
      add_test(
        NAME 3dInSync:memory
        COMMAND
          ${BASH_PROGRAM}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_insync_memory.sh
          $<TARGET_FILE:3dInSync>
      )
      set_tests_properties(3dInSync:memory PROPERTIES LABELS "3dInSync;integration")
    endif()
  endif()

  # Output view: follows the first input unless the -mask/-atlas is in another view.
  if(TARGET 3dUndump AND TARGET 3dTcat AND TARGET 3dcalc AND TARGET 3dcopy
     AND TARGET 3drefit AND TARGET 3dinfo)
    find_program(BASH_PROGRAM bash)
    if(BASH_PROGRAM)
      add_test(
        NAME 3dInSync:view
        COMMAND
          ${BASH_PROGRAM}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_insync_view.sh
          $<TARGET_FILE:3dInSync>
      )
      set_tests_properties(3dInSync:view PROPERTIES LABELS "3dInSync;integration")
    endif()
  endif()
endif()

if(TARGET 1dXmatTool AND TARGET 3dDeconvolve AND TARGET 3dLSS)
  add_test(NAME 1dXmatTool:split-runs
    COMMAND ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/tests/scripts/check_1dXmatTool.py
      --tool $<TARGET_FILE:1dXmatTool>
      --deconvolve $<TARGET_FILE:3dDeconvolve>
      --lss $<TARGET_FILE:3dLSS>
      --workdir ${CMAKE_CURRENT_BINARY_DIR}/xmat_split_check)
  set_tests_properties(1dXmatTool:split-runs PROPERTIES
    LABELS "1dXmatTool;3dLSS;numeric;integration;xmat"
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
endif()

if(TARGET 1dXmatTool AND TARGET 1dcat AND TARGET 3dMVPA)
  add_test(NAME 1dXmatTool:features
    COMMAND ${Python_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/scripts/check_1dXmatTool_features.py
      --tool $<TARGET_FILE:1dXmatTool> --cat $<TARGET_FILE:1dcat> --mvpa $<TARGET_FILE:3dMVPA>)
  set_tests_properties(1dXmatTool:features PROPERTIES LABELS "1dXmatTool;3dMVPA;numeric;integration;xmat"
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
endif()

if(TARGET 3dSRM)
  # The library driver: the same thd_srm.c with no dataset or table code, used
  # by check_3dSRM.py as the independent reference for the fit.
  add_executable(srm_cli ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/srm_cli.c)
  target_include_directories(srm_cli PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(srm_cli PRIVATE $<TARGET_NAME_IF_EXISTS:OpenMP::OpenMP_C> m)
  target_compile_definitions(srm_cli PRIVATE "$<IF:$<TARGET_EXISTS:OpenMP::OpenMP_C>,USE_OMP,>")

  if(TARGET 3dLSS AND TARGET 3dDeconvolve)
    add_test(NAME 3dSRM:lss-items
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/tests/scripts/check_3dSRM_lss.py
        --prog $<TARGET_FILE:3dSRM>
        --deconvolve $<TARGET_FILE:3dDeconvolve>
        --lss $<TARGET_FILE:3dLSS>
        --workdir ${CMAKE_CURRENT_BINARY_DIR}/srm_lss_check)
    set_tests_properties(3dSRM:lss-items PROPERTIES LABELS "3dSRM;numeric;integration;xmat")
  endif()

  # End-to-end checks of 3dSRM (fit, CV, -model_in, -update_S, -apply_W) against
  # numpy and the driver, once with the default kernel and once with the fit
  # forced onto Gram matrices, which the small test data would not choose.
  foreach(kernel AUTO GRAM)
    string(TOLOWER ${kernel} kname)
    add_test(
      NAME 3dSRM:check-${kname}
      COMMAND
        ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/tests/scripts/check_3dSRM.py
        --prog $<TARGET_FILE:3dSRM>
        --srm-cli $<TARGET_FILE:srm_cli>
        --workdir ${CMAKE_CURRENT_BINARY_DIR}/srm_check_${kname}
        --require-deps
    )
    set_tests_properties(3dSRM:check-${kname} PROPERTIES
      LABELS "3dSRM;numeric;integration"
      ENVIRONMENT "AFNI_SRM_KERNEL=${kernel}")
  endforeach()
endif()

if(TARGET 3dRSA)
  add_test(
    NAME 3dRSA:measurement-grid
    COMMAND ${CMAKE_COMMAND} -E env "RSA_BIN=$<TARGET_FILE:3dRSA>"
      ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/rsa_audit/test7_measurement_grid.py
  )
  set_tests_properties(3dRSA:measurement-grid PROPERTIES LABELS "3dRSA;numeric;unit")

  add_test(
    NAME 3dRSA:precision-edges
    COMMAND ${CMAKE_COMMAND} -E env "RSA_BIN=$<TARGET_FILE:3dRSA>"
      ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/rsa_audit/test6_precision_edges.py
  )
  set_tests_properties(3dRSA:precision-edges PROPERTIES LABELS "3dRSA;numeric;unit")

  add_test(
    NAME 3dRSA:1d-oracle
    COMMAND
      ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/run_1d_oracle.py
      --bin $<TARGET_FILE:3dRSA>
  )
  set_tests_properties(3dRSA:1d-oracle PROPERTIES LABELS "3dRSA;numeric;unit")

  add_test(
    NAME 3dRSA:numeric
    COMMAND
      ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/run_numeric.py
      --bin $<TARGET_FILE:3dRSA>
      --require-deps
  )
  set_tests_properties(3dRSA:numeric PROPERTIES LABELS "3dRSA;numeric")
  add_test(
    NAME 3dRSA:subject-regression
    COMMAND ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_rsa_subject.py
      --bin $<TARGET_FILE:3dRSA>
  )
  set_tests_properties(3dRSA:subject-regression PROPERTIES LABELS "3dRSA;numeric")
endif()

if(TARGET 3dMVPA AND TARGET 3dUndump AND TARGET 3dbucket
   AND TARGET 3drefit AND TARGET 3dinfo AND TARGET 3dmaskave
   AND TARGET 3dmaskdump)
  find_program(BASH_PROGRAM bash)
  if(BASH_PROGRAM)
    add_test(
      NAME 3dMVPA:spatial-classification
      COMMAND
        ${BASH_PROGRAM}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_integration.sh
        $<TARGET_FILE:3dMVPA>
        $<TARGET_FILE:3dUndump>
        $<TARGET_FILE:3dbucket>
        $<TARGET_FILE:3drefit>
        $<TARGET_FILE:3dinfo>
        $<TARGET_FILE:3dmaskave>
        $<TARGET_FILE:3dmaskdump>
    )
    set_tests_properties(3dMVPA:spatial-classification PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:ridge
      COMMAND ${BASH_PROGRAM}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_ridge.sh
        $<TARGET_FILE:3dMVPA> $<TARGET_FILE:3dUndump>
        $<TARGET_FILE:3dinfo> $<TARGET_FILE:3dmaskdump>
    )
    set_tests_properties(3dMVPA:ridge PROPERTIES LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:coefficients
      COMMAND ${BASH_PROGRAM}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_coefficients.sh
        $<TARGET_FILE:3dMVPA> $<TARGET_FILE:3dUndump> $<TARGET_FILE:3dmaskdump>
    )
    set_tests_properties(3dMVPA:coefficients PROPERTIES LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:svm
      COMMAND ${BASH_PROGRAM}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_svm.sh
        $<TARGET_FILE:3dMVPA> $<TARGET_FILE:3dUndump> $<TARGET_FILE:3dmaskdump>
    )
    set_tests_properties(3dMVPA:svm PROPERTIES LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:classification-audits
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_audits.py
        $<TARGET_FILE:3dMVPA> $<TARGET_FILE:3dUndump>
    )
    set_tests_properties(3dMVPA:classification-audits PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:validate-only
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_validate.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:validate-only PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:fixed-partitions
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_partitions.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:fixed-partitions PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:transfer
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_transfer.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:transfer PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:nuisance
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_nuisance.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:nuisance PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:feature-selection
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_selection.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:feature-selection PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:tuning-objectives
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_tuning.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:tuning-objectives PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    set(MVPA_TIME_SURFACE_ARGS)
    if(TARGET CreateIcosahedron AND TARGET ConvertDset)
      list(APPEND MVPA_TIME_SURFACE_ARGS
        $<TARGET_FILE:CreateIcosahedron> $<TARGET_FILE:ConvertDset>)
    endif()
    add_test(
      NAME 3dMVPA:time-resolved
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_time.py
        $<TARGET_FILE:3dMVPA> ${MVPA_TIME_SURFACE_ARGS}
    )
    set_tests_properties(3dMVPA:time-resolved PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:pca
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_pca.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:pca PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:saved-models
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_models.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:saved-models PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:response-ridge
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_response_ridge.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:response-ridge PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:paired-comparisons
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_comparisons.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:paired-comparisons PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
    add_test(
      NAME 3dMVPA:logistic
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_logistic.py
        $<TARGET_FILE:3dMVPA>
    )
    set_tests_properties(3dMVPA:logistic PROPERTIES LABELS "3dMVPA;numeric;integration")
    foreach(regression_test regression regression_null progress)
      add_test(NAME 3dMVPA:${regression_test}
        COMMAND ${Python_EXECUTABLE}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_${regression_test}.py
          $<TARGET_FILE:3dMVPA>)
      set_tests_properties(3dMVPA:${regression_test} PROPERTIES
        LABELS "3dMVPA;numeric;integration")
    endforeach()
    if(TARGET CreateIcosahedron AND TARGET ConvertDset)
      add_test(NAME 3dMVPA:regression-surface
        COMMAND ${Python_EXECUTABLE}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_regression_surface.py
          $<TARGET_FILE:3dMVPA> $<TARGET_FILE:CreateIcosahedron> $<TARGET_FILE:ConvertDset>)
      set_tests_properties(3dMVPA:regression-surface PROPERTIES
        LABELS "3dMVPA;numeric;integration")
    endif()
    add_test(
      NAME 3dMVPA:activation-patterns
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_patterns.py
        $<TARGET_FILE:3dMVPA>
        $<TARGET_FILE:3dmaskdump>
    )
    set_tests_properties(3dMVPA:activation-patterns PROPERTIES
                         LABELS "3dMVPA;numeric;integration")
  endif()
endif()

if(TARGET 3dMVPA AND TARGET CreateIcosahedron AND TARGET ConvertDset
   AND TARGET 3dinfo)
  find_program(BASH_PROGRAM bash)
  if(BASH_PROGRAM)
    add_test(
      NAME 3dMVPA:surface-searchlight
      COMMAND
        ${BASH_PROGRAM}
        ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa_surface.sh
        $<TARGET_FILE:3dMVPA>
        $<TARGET_FILE:CreateIcosahedron>
        $<TARGET_FILE:ConvertDset>
        $<TARGET_FILE:3dinfo>
    )
    set_tests_properties(3dMVPA:surface-searchlight PROPERTIES
                         LABELS "3dMVPA;numeric;integration;surface")
  endif()
endif()

if(TARGET 1dTrdm AND TARGET 3dRSA)
  add_test(
    NAME 3dRSA:labeled-rdms
    COMMAND ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/tests/scripts/check_rsa_labeled_rdms.py
      --bin $<TARGET_FILE:3dRSA>
      --trdm-bin $<TARGET_FILE:1dTrdm>
  )
  set_tests_properties(3dRSA:labeled-rdms PROPERTIES LABELS "3dRSA;1dTrdm;numeric;integration")
  add_test(
    NAME 1dTrdm:numeric
    COMMAND
      ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/run_trdm_numeric.py
      --bin $<TARGET_FILE:1dTrdm>
      --rsa-bin $<TARGET_FILE:3dRSA>
      --require-deps
  )
  set_tests_properties(1dTrdm:numeric PROPERTIES LABELS "1dTrdm;3dRSA;numeric")
endif()

if(ENABLE_TESTS)
  # No program callers yet: exercise the shared progress module independently.
  # The unit source includes thd_progress.c to check cadence without sleeps.
  add_executable(thd_progress_unit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_progress.c)
  target_include_directories(thd_progress_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_progress_unit PRIVATE AFNI::mri
    $<TARGET_NAME_IF_EXISTS:OpenMP::OpenMP_C> m)
  target_compile_definitions(thd_progress_unit PRIVATE
    "$<IF:$<TARGET_EXISTS:OpenMP::OpenMP_C>,USE_OMP,>")
  add_test(NAME thd_progress:unit COMMAND thd_progress_unit)
  set_tests_properties(thd_progress:unit PROPERTIES LABELS "progress;unit"
    ENVIRONMENT "OMP_NUM_THREADS=4")
  if(UNIX AND Python_EXECUTABLE)
    add_test(NAME thd_progress:terminal COMMAND ${Python_EXECUTABLE}
      ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_progress_terminal.py
      $<TARGET_FILE:thd_progress_unit>)
    set_tests_properties(thd_progress:terminal PROPERTIES LABELS "progress;unit")
  endif()

  add_executable(
    thd_datatable_unit
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_datatable.c
  )
  target_include_directories(thd_datatable_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(
    thd_datatable_unit
    PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m
  )
  add_test(NAME thd_datatable:unit COMMAND thd_datatable_unit)
  set_tests_properties(thd_datatable:unit PROPERTIES LABELS "3dRSA;3dMVPA;3dInSync;numeric;unit")

  # Direct unit gate for the dataset-agnostic ISC summaries behind 3dInSync.
  add_executable(
    thd_insync_unit
    ${CMAKE_SOURCE_DIR}/src/thd_insync_stats.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_insync.c
  )
  target_include_directories(thd_insync_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_insync_unit PRIVATE m)
  add_test(NAME thd_insync:unit COMMAND thd_insync_unit)
  set_tests_properties(thd_insync:unit PROPERTIES LABELS "3dInSync;numeric;unit")

  # Shared Response Model numerics.  test_srm.c includes thd_srm.c so that it
  # can reach the static kernels, so thd_srm.c is not listed as a source.  With
  # OpenMP it also checks that results do not depend on the thread count.
  add_executable(
    thd_srm_unit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_srm.c
  )
  target_include_directories(thd_srm_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_srm_unit PRIVATE $<TARGET_NAME_IF_EXISTS:OpenMP::OpenMP_C> m)
  target_compile_definitions(thd_srm_unit PRIVATE "$<IF:$<TARGET_EXISTS:OpenMP::OpenMP_C>,USE_OMP,>")
  add_test(NAME thd_srm:unit COMMAND thd_srm_unit)

  # Design matrices (X.xmat.1D): reading, the helpers, and the table summary columns.
  add_executable(
    thd_xmat_unit
    ${CMAKE_SOURCE_DIR}/src/thd_xmat.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_xmat.c
  )
  target_include_directories(thd_xmat_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_xmat_unit PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m)
  add_test(NAME thd_xmat:unit COMMAND thd_xmat_unit)
  set_tests_properties(thd_xmat:unit PROPERTIES LABELS "3dSRM;3dMVPA;3dRSA;numeric;xmat;unit")
  set_tests_properties(thd_srm:unit PROPERTIES LABELS "3dSRM;numeric;unit"
                       ENVIRONMENT "OMP_NUM_THREADS=4")

  # M1b/M1d's dataset-agnostic inference and memory-ledger primitives have a
  # tiny direct unit gate in addition to their end-to-end consumers above.
  add_executable(
    thd_mapinfer_unit
    ${CMAKE_SOURCE_DIR}/src/thd_mapinfer.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mapinfer.c
  )
  target_include_directories(thd_mapinfer_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_mapinfer_unit PRIVATE m)
  add_test(NAME thd_mapinfer:unit COMMAND thd_mapinfer_unit)
  set_tests_properties(thd_mapinfer:unit PROPERTIES LABELS "3dRSA;1dTrdm;numeric;unit")

  add_executable(
    thd_permute_unit
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_permute.c
  )
  target_include_directories(thd_permute_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_permute_unit PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m)
  add_test(NAME thd_permute:unit COMMAND thd_permute_unit)
  set_tests_properties(thd_permute:unit PROPERTIES LABELS "3dRSA;3dMVPA;numeric;unit")

  add_executable(
    thd_patterns_unit
    ${CMAKE_SOURCE_DIR}/src/thd_patterns.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/thd_xmat.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_patterns.c
  )
  target_include_directories(thd_patterns_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(
    thd_patterns_unit
    PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m
  )
  add_test(NAME thd_patterns:unit COMMAND thd_patterns_unit)
  set_tests_properties(thd_patterns:unit PROPERTIES LABELS "3dRSA;3dMVPA;numeric;unit")

  add_executable(
    thd_rsa_unit
    ${CMAKE_SOURCE_DIR}/src/thd_phasefft.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c
    ${CMAKE_SOURCE_DIR}/src/thd_rsa.c
    ${CMAKE_SOURCE_DIR}/src/thd_simmatrix.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_rsa.c
  )
  target_include_directories(thd_rsa_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(
    thd_rsa_unit
    PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m
  )
  add_test(NAME thd_rsa:unit COMMAND thd_rsa_unit)
  set_tests_properties(thd_rsa:unit PROPERTIES LABELS "3dRSA;numeric;unit")

  add_executable(
    thd_sampleset_unit
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_xmat.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_sampleset.c
  )
  target_include_directories(thd_sampleset_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(
    thd_sampleset_unit
    PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m
  )
  add_test(NAME thd_sampleset:unit COMMAND thd_sampleset_unit)
  set_tests_properties(thd_sampleset:unit PROPERTIES LABELS "3dMVPA;numeric;unit")

  add_executable(
    thd_crossval_unit
    ${CMAKE_SOURCE_DIR}/src/thd_crossval.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_crossval.c
  )
  target_include_directories(thd_crossval_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(
    thd_crossval_unit
    PRIVATE AFNI::mri NIFTI::nifti2 NIFTI::nifticdf m
  )
  add_test(NAME thd_crossval:unit COMMAND thd_crossval_unit)
  set_tests_properties(thd_crossval:unit PROPERTIES LABELS "3dMVPA;numeric;unit")

  # Standalone projection; the test includes thd_linproj.c for allocation faults.
  add_executable(thd_linproj_unit
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_linproj.c)
  target_include_directories(thd_linproj_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_linproj_unit PRIVATE eispack m)
  set_target_properties(thd_linproj_unit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_test(NAME thd_linproj:unit COMMAND thd_linproj_unit)
  set_tests_properties(thd_linproj:unit PROPERTIES LABELS "numeric;unit")

  add_executable(thd_regression_unit
    ${CMAKE_SOURCE_DIR}/src/thd_regression.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_regression.c
  )
  target_include_directories(thd_regression_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_regression_unit PRIVATE eispack m)
  add_test(NAME thd_regression:unit COMMAND thd_regression_unit)
  set_tests_properties(thd_regression:unit PROPERTIES LABELS "3dMVPA;numeric;unit")

  add_executable(thd_plsr_alloc_unit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_plsr_alloc.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c)
  target_include_directories(thd_plsr_alloc_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_plsr_alloc_unit PRIVATE eispack m)
  set_target_properties(thd_plsr_alloc_unit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_test(NAME thd_plsr:allocation COMMAND thd_plsr_alloc_unit)
  set_tests_properties(thd_plsr:allocation PROPERTIES LABELS "3dPLS;3dMVPA;numeric;unit")

  # The test includes thd_linalg.c to inject allocation failures.
  add_executable(thd_linalg_unit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_linalg.c)
  target_include_directories(thd_linalg_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_linalg_unit PRIVATE eispack m)
  add_test(NAME thd_linalg:unit COMMAND thd_linalg_unit)
  set_tests_properties(thd_linalg:unit PROPERTIES LABELS "3dPLS;numeric;unit")

  add_executable(thd_pls_unit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c)
  target_include_directories(thd_pls_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_pls_unit PRIVATE eispack m)
  add_test(NAME thd_pls:unit COMMAND thd_pls_unit)
  set_tests_properties(thd_pls:unit PROPERTIES LABELS "3dPLS;numeric;unit")
  add_executable(thd_cca_unit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c)
  target_include_directories(thd_cca_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_unit PRIVATE eispack m)
  set_target_properties(thd_cca_unit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin)
  add_test(NAME thd_cca:unit COMMAND thd_cca_unit)
  set_tests_properties(thd_cca:unit PROPERTIES LABELS "3dCCA;numeric;unit")
  add_executable(thd_cca_rows_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/cca_rows_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_multivar_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c)
  target_sources(thd_cca_rows_audit PRIVATE ${CMAKE_SOURCE_DIR}/src/thd_crossval.c)
  target_include_directories(thd_cca_rows_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_rows_audit PRIVATE AFNI::mri eispack NIFTI::nifti2 NIFTI::nifticdf m)
  set_target_properties(thd_cca_rows_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_separate_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/cca_separate_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c)
  target_include_directories(thd_cca_separate_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_separate_audit PRIVATE eispack m)
  set_target_properties(thd_cca_separate_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_ridge_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/cca_ridge_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c)
  target_include_directories(thd_cca_ridge_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_ridge_audit PRIVATE eispack m)
  set_target_properties(thd_cca_ridge_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_heldout_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/cca_heldout_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c)
  target_include_directories(thd_cca_heldout_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_heldout_audit PRIVATE eispack m)
  set_target_properties(thd_cca_heldout_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_ridge_nested_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/cca_ridge_nested_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_crossval.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/thd_multivar_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c)
  target_include_directories(thd_cca_ridge_nested_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_ridge_nested_audit PRIVATE AFNI::mri eispack NIFTI::nifti2 NIFTI::nifticdf m)
  set_target_properties(thd_cca_ridge_nested_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_evaluation_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/cca_evaluation_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_crossval.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/thd_multivar_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c)
  target_include_directories(thd_cca_evaluation_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_evaluation_audit PRIVATE AFNI::mri eispack NIFTI::nifti2 NIFTI::nifticdf m)
  set_target_properties(thd_cca_evaluation_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_ridge_nested_alloc
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_ridge_nested_alloc.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_crossval.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/thd_multivar_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c)
  target_include_directories(thd_cca_ridge_nested_alloc PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_ridge_nested_alloc PRIVATE AFNI::mri eispack NIFTI::nifti2 NIFTI::nifticdf m)
  set_target_properties(thd_cca_ridge_nested_alloc PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_cca_evaluation_alloc
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_evaluation_alloc.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_crossval.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/thd_multivar_io.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c)
  target_include_directories(thd_cca_evaluation_alloc PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_cca_evaluation_alloc PRIVATE AFNI::mri eispack NIFTI::nifti2 NIFTI::nifticdf m)
  set_target_properties(thd_cca_evaluation_alloc PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_pls_calibration
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/calibration_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_cca.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c)
  target_include_directories(thd_pls_calibration PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_pls_calibration PRIVATE AFNI::mri eispack m)
  set_target_properties(thd_pls_calibration PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  add_executable(thd_pls_bootstrap_audit
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/bootstrap_driver.c
    ${CMAKE_SOURCE_DIR}/src/thd_pls.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_permute.c)
  target_include_directories(thd_pls_bootstrap_audit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(thd_pls_bootstrap_audit PRIVATE AFNI::mri eispack m)
  set_target_properties(thd_pls_bootstrap_audit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")
  # Developer-only binaries stay with pmolfese test artifacts, outside the
  # installed program output directory and inside the separate build tree.
  set_target_properties(thd_linalg_unit thd_pls_unit PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src/pmolfese/tests/bin")

  # NumPy is a reference-test dependency, never an AFNI runtime dependency.
  if(Python_EXECUTABLE)
    execute_process(COMMAND ${Python_EXECUTABLE} -c "import numpy"
      RESULT_VARIABLE PLS_NUMPY_STATUS OUTPUT_QUIET ERROR_QUIET)
    if(PLS_NUMPY_STATUS EQUAL 0)
      add_test(NAME 3dPLS:bootstrap-refit-oracle
        COMMAND ${Python_EXECUTABLE}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_bootstrap.py
          --bin $<TARGET_FILE:thd_pls_bootstrap_audit>)
      set_tests_properties(3dPLS:bootstrap-refit-oracle PROPERTIES
        LABELS "3dPLS;numeric;unit")
      add_test(NAME 3dPLS:calibration-smoke
        COMMAND ${Python_EXECUTABLE}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_calibration.py
          --bin $<TARGET_FILE:thd_pls_calibration>)
      set_tests_properties(3dPLS:calibration-smoke PROPERTIES
        LABELS "3dPLS;numeric;unit")
      add_test(NAME 3dPLS:design-and-svd-oracle
        COMMAND ${Python_EXECUTABLE}
          ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/run_all.py
          --svd-bin $<TARGET_FILE:thd_linalg_unit>)
      set_tests_properties(3dPLS:design-and-svd-oracle PROPERTIES
        LABELS "3dPLS;numeric;unit")
      if(TARGET 3dCCA)
        execute_process(COMMAND ${Python_EXECUTABLE} -c "import scipy"
          RESULT_VARIABLE CCA_SCIPY_STATUS OUTPUT_QUIET ERROR_QUIET)
        if(CCA_SCIPY_STATUS EQUAL 0)
          add_test(NAME 3dCCA:ridge-cli
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_ridge_cli.py
              --bin $<TARGET_FILE:3dCCA>)
          set_tests_properties(3dCCA:ridge-cli PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:ridge-nested
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_ridge_nested.py
              --driver $<TARGET_FILE:thd_cca_ridge_nested_audit>
              --alloc-driver $<TARGET_FILE:thd_cca_ridge_nested_alloc>)
          set_tests_properties(3dCCA:ridge-nested PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:ridge-production
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_ridge_production.py
              --driver $<TARGET_FILE:thd_cca_ridge_audit>)
          set_tests_properties(3dCCA:ridge-production PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:ridge-contract
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_ridge.py
              --bin $<TARGET_FILE:3dCCA>)
          set_tests_properties(3dCCA:ridge-contract PROPERTIES LABELS "3dCCA;numeric;reference"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:separate-nuisance-contract
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_separate.py)
          set_tests_properties(3dCCA:separate-nuisance-contract PROPERTIES
            LABELS "3dCCA;numeric;reference"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:separate-nuisance-production
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_separate_production.py
              --driver $<TARGET_FILE:thd_cca_separate_audit>)
          set_tests_properties(3dCCA:separate-nuisance-production PROPERTIES
            LABELS "3dCCA;numeric;unit"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:separate-nuisance-cli
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_separate_cli.py
              --bin $<TARGET_FILE:3dCCA>)
          set_tests_properties(3dCCA:separate-nuisance-cli PROPERTIES
            LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:separate-method-operator
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_separate_method.py
              --driver $<TARGET_FILE:thd_cca_separate_audit>)
          set_tests_properties(3dCCA:separate-method-operator PROPERTIES
            LABELS "3dCCA;numeric;reference"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:separate-inference-api
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_separate_inference.py
              --driver $<TARGET_FILE:thd_cca_separate_audit>)
          set_tests_properties(3dCCA:separate-inference-api PROPERTIES
            LABELS "3dCCA;numeric;unit"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:evaluation-cli
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_evaluation_cli.py
              --bin $<TARGET_FILE:3dCCA>)
          set_tests_properties(3dCCA:evaluation-cli PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:grouped-evaluation
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_evaluation.py
              --driver $<TARGET_FILE:thd_cca_evaluation_audit>
              --alloc-driver $<TARGET_FILE:thd_cca_evaluation_alloc>)
          set_tests_properties(3dCCA:grouped-evaluation PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:heldout-production
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_heldout_production.py
              --driver $<TARGET_FILE:thd_cca_heldout_audit>)
          set_tests_properties(3dCCA:heldout-production PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:heldout-contract
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_heldout.py
              --bin $<TARGET_FILE:3dCCA>)
          set_tests_properties(3dCCA:heldout-contract PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:cluster
            COMMAND ${Python_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/scripts/test_3dCCA.py
              --bin $<TARGET_FILE:3dCCA> --case cluster)
          set_tests_properties(3dCCA:cluster PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:restricted-rows-replay
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_rows.py
              --driver $<TARGET_FILE:thd_cca_rows_audit>
              --numeric-driver $<TARGET_FILE:thd_pls_calibration>)
          set_tests_properties(3dCCA:restricted-rows-replay PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
          add_test(NAME 3dCCA:restricted-reference
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cca_restricted_production.py
              --driver $<TARGET_FILE:thd_pls_calibration>)
          set_tests_properties(3dCCA:restricted-reference PROPERTIES LABELS "3dCCA;numeric;unit"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
        endif()
        foreach(cca_case fit inference partial command)
          add_test(NAME 3dCCA:${cca_case}
            COMMAND ${Python_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/scripts/test_3dCCA.py
              --bin $<TARGET_FILE:3dCCA> --case ${cca_case})
          set_tests_properties(3dCCA:${cca_case} PROPERTIES LABELS "3dCCA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
        endforeach()
      endif()
      if(TARGET 3dPLS)
        add_test(NAME 3dPLS:bootstrap-cli-replay
          COMMAND ${Python_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_bootstrap_cli.py
            --bin $<TARGET_FILE:3dPLS>)
        set_tests_properties(3dPLS:bootstrap-cli-replay PROPERTIES
          LABELS "3dPLS;numeric;integration")
        add_test(NAME 3dPLS:behavior-cli-oracle
          COMMAND ${Python_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_cli.py
            --bin $<TARGET_FILE:3dPLS>)
        set_tests_properties(3dPLS:behavior-cli-oracle PROPERTIES
          LABELS "3dPLS;numeric;integration")
        add_test(NAME 3dPLS:task-contrast-cli-oracle
          COMMAND ${Python_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_task_cli.py
            --bin $<TARGET_FILE:3dPLS>)
        set_tests_properties(3dPLS:task-contrast-cli-oracle PROPERTIES
          LABELS "3dPLS;numeric;integration")
        add_test(NAME 3dPLS:permutation-mapping-replay
          COMMAND ${Python_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_permutation_cli.py
            --bin $<TARGET_FILE:3dPLS>)
        set_tests_properties(3dPLS:permutation-mapping-replay PROPERTIES
          LABELS "3dPLS;numeric;integration")
        add_test(NAME 3dPLS:permutation-null-statistics
          COMMAND ${Python_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_null_cli.py
            --bin $<TARGET_FILE:3dPLS>)
        set_tests_properties(3dPLS:permutation-null-statistics PROPERTIES
          LABELS "3dPLS;numeric;integration")
        # Main-suite entry points share the unchanged synthetic PLS audits.
        # These cover M5/M6 and partial CCA without running long calibration studies.
        foreach(pls_case bootstrap-cone nested evaluation release-schema)
          add_test(NAME 3dPLS:${pls_case}
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/tests/scripts/test_3dPLS.py
              --bin $<TARGET_FILE:3dPLS> --case ${pls_case})
          set_tests_properties(3dPLS:${pls_case} PROPERTIES
            LABELS "3dPLS;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
        endforeach()
        if(TARGET 3dMVPA)
          add_test(NAME 3dPLS:regression-shared-oracle
            COMMAND ${Python_EXECUTABLE}
              ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/pls_audit/test_plsr.py
              --bin $<TARGET_FILE:3dPLS> --mvpa $<TARGET_FILE:3dMVPA>)
          set_tests_properties(3dPLS:regression-shared-oracle PROPERTIES
            LABELS "3dPLS;3dMVPA;numeric;integration"
            ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;VECLIB_MAXIMUM_THREADS=1")
        endif()
      endif()
    else()
      message(STATUS "Skipping 3dPLS design/SVD oracle: NumPy is unavailable")
    endif()
  endif()

  add_executable(
    thd_mvpa_unit
    ${CMAKE_SOURCE_DIR}/src/thd_mvpa.c
    ${CMAKE_SOURCE_DIR}/src/thd_regression.c
    ${CMAKE_SOURCE_DIR}/src/thd_linalg.c
    ${CMAKE_SOURCE_DIR}/src/thd_crossval.c
    ${CMAKE_SOURCE_DIR}/src/thd_sampleset.c
    ${CMAKE_SOURCE_DIR}/src/thd_datatable.c
    ${CMAKE_SOURCE_DIR}/src/pmolfese/tests/test_mvpa.c
  )
  target_include_directories(thd_mvpa_unit PRIVATE ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(
    thd_mvpa_unit
    PRIVATE AFNI::mri eispack NIFTI::nifti2 NIFTI::nifticdf m
  )
  add_test(NAME thd_mvpa:unit COMMAND thd_mvpa_unit)
  set_tests_properties(thd_mvpa:unit PROPERTIES LABELS "3dMVPA;numeric;unit")
endif()
