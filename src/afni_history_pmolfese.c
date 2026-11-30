
/** cf. afni_history.h **/

#include "afni_history.h"

/*  (for starting a new file, search for CHANGE)

    basic format: 3-field date, user, program_name, impact_level,
                  short description without newline
                  (optional) long description with intermediate newlines

    copy entire section: { ... } ,

    Notes: - months are JAN ... DEC (see afni_history.h)

           - levels are :
                    MICRO           - users don't see
                    MINOR           - small effect on users
                    MAJOR           - larger effect on users
                    SUPER           - important changes, like new programs
                    SUPERDUPER      - we expect users to know

           - types are:
                    TYPE_GENERAL    - unspecified update type
                    TYPE_NEW_PROG   - new program
                    TYPE_NEW_OPT    - new program option
                    TYPE_NEW_ENV    - new environment variable or change
                    TYPE_BUG_FIX    - bug fix
                    TYPE_MODIFY     - a change (not new, not a fix)
                    TYPE_ENHANCE    - general improvement
                    TYPE_REMOVE     - deleted
                    TYPE_REINSTATE  - un-deleted

           - PLEASE, stick to what fits on an 80 column terminal
           - it may be nice to put the newest entries at the top
           - leave the last "99, NULL" entry as it is

 -- examples (newest at top) --

 { 30 , FEB , 2008 , GC , "3dLME.R" , SUPERDUPER , TYPE_NEW_OPT ,
   "added the ability for it to write the paper, too" ,
   NULL
 } ,

 { 19 , FEB , 2008 , GC , "my_program" , SUPER , TYPE_NEW_PROG ,
   "short description of change" ,
   "(optional) description of where to get more information\n"
   "   - with newlines, if you babble for multiple lines\n"
   "   (but none at the end)"
 } ,

 { 99,99,99, NULL,NULL, 99,99, NULL,NULL}

*/

afni_history_struct pmolfese_history[] = {

 /* PR #1044 */
 { 19 , NOV , 2026 , PJM , "thd_regression" , MICRO , TYPE_GENERAL ,
   "add shared regression routines for predictive modeling" ,
   "Add thd_regression.c/.h and thd_regression_internal.h, extracting\n"
   "reusable regression routines from thd_mvpa."
 } ,

 /* PR #1030 */
 {  5 , NOV , 2026 , PJM , "3dInSync" , MAJOR , TYPE_ENHANCE ,
   "add windowed ISC analyses and supporting analysis modules" ,
   "Add thd_insync_select.c/.h, thd_insync_model.c/.h, and\n"
   "thd_insync_infer.c/.h for selection, model fitting, and inference\n"
   "in windowed intersubject analyses."
 } ,

 /* PR #1023 */
 {  3 , NOV , 2026 , PJM , "3dMVPA" , SUPER , TYPE_NEW_PROG ,
   "new program for multivariate classification, decoding, and encoding" ,
   "Predict categorical or continuous responses in ROIs and volume or\n"
   "surface searchlights, with grouped cross-validation, training-only\n"
   "preprocessing and tuning, and permutation inference.\n"
   "Uses thd_mvpa and shared sample, pattern, and cross-validation code;\n"
   "the initial supporting modules entered upstream on 28 Oct 2026."
 } ,

 {  3 , NOV , 2026 , PJM , "3dSRM" , SUPER , TYPE_NEW_PROG ,
   "new program for probabilistic and deterministic Shared Response Models" ,
   "Map subjects' time series or aligned trial/condition patterns into\n"
   "a common low-dimensional space, allowing different feature counts.\n"
   "Includes held-out evaluation, model saving, and mapping new data.\n"
   "Uses thd_srm.c/.h, first merged upstream on 28 Oct 2026."
 } ,

 {  3 , NOV , 2026 , PJM , "thd_progress" , MICRO , TYPE_GENERAL ,
   "add shared progress-reporting support" ,
   "Add thd_progress.c/.h for terminal and log progress displays,\n"
   "including batched updates and tasks with unknown totals.\n"
   "Program migration has yet to begin!"
 } ,

 /* PR #1020 */
 { 28 , OCT , 2026 , PJM , "3dRSA" , MAJOR , TYPE_ENHANCE ,
   "add X-matrix workflows and shared pattern-analysis modules" ,
   "Add thd_rsa.c/.h for reusable RSA model construction and analysis.\n"
   "Also introduce thd_sampleset.c/.h and thd_crossval.c/.h for sample\n"
   "handling and cross-validation, and the initial thd_mvpa.c/.h and\n"
   "thd_srm.c/.h modules ahead of their command programs."
 } ,

 { 28 , OCT , 2026 , PJM , "3dInSync" , MICRO , TYPE_MODIFY ,
   "separate the analysis driver and numerical summary routines" ,
   "Move dataset processing into INSYNC_run in thd_insync.c, leaving\n"
   "argument parsing and help in 3dInSync.c.  Add thd_insync_stats.c\n"
   "for numerical summaries."
 } ,

 { 28 , OCT , 2026 , PJM , "1dXmatTool" , SUPER , TYPE_NEW_PROG ,
   "new utility for inspecting and extracting AFNI design matrices" ,
   "Describe and validate X matrices, select or compare regressors,\n"
   "extract run-local designs for 3dLSS, and export trial tables with\n"
   "explicit event mappings.  Add shared thd_xmat.c/.h support."
 } ,

 /* PR #989 */
 {  8 , OCT , 2026 , PJM , "3dInSync" , SUPER , TYPE_NEW_PROG ,
   "new program for direct intersubject correlation analysis" ,
   "Compute pairwise or leave-one-out ISC from aligned subject time\n"
   "series, with bootstrap intervals, temporal nulls, group/condition\n"
   "comparisons, and ROI/edge summaries.  Export pair maps and tables\n"
   "for mixed-effects analysis in 3dISC.\n"
   "Includes the supporting thd_insync.c/.h module."
 } ,

 /* PR #969 */
 { 17 , SEP , 2026 , PJM , "3dRSA" , SUPER , TYPE_NEW_PROG ,
   "new program for representational similarity analysis" ,
   "Compare neural and model similarity structures using classic\n"
   "within-subject RSA or intersubject RSA, with permutation inference\n"
   "and support for volume and surface data.\n"
   "Add shared .c/.h modules: thd_simmatrix (similarity matrices),\n"
   "thd_patterns (feature extraction), thd_permute (permutation tests),\n"
   "thd_mapinfer (map inference), thd_datatable (long-format tables),\n"
   "and thd_phasefft (FFT support for phase-randomization nulls)."
 } ,

 { 17 , SEP , 2026 , PJM , "1dTrdm" , SUPER , TYPE_NEW_PROG ,
   "new utility for temporal representational dissimilarity matrices" ,
   "Build labeled, time-resolved RDM sequences from timecourse data\n"
   "for use in 3dRSA, including MEG/EEG representational comparisons."
 } ,

 /* PR #931 */
 {  1 , SEP , 2026 , PJM , "SurfFWHM" , MINOR , TYPE_NEW_OPT ,
   "add -acf estimation of surface spatial autocorrelation" ,
   "Estimate autocorrelation versus geodesic distance and fit the\n"
   "mixed Gaussian/exponential model used by 3dFWHMx -acf.\n"
   "Write parameters and the measured/fitted curves for use with\n"
   "SurfClustSim -acf_file; share helpers through SUMA_SurfACF.h."
 } ,

 {  1 , SEP , 2026 , PJM , "SurfClustSim" , SUPER, TYPE_NEW_PROG ,
   "new SurfClustSim program, a faster replacement for slow_surf_clustsim.py",
   "Run surface cluster Monte Carlo simulations in a single C program,\n"
   "keeping the surface graph in memory and using OpenMP over simulations.\n"
   "Estimate cluster-area thresholds with compatibility, fixed-smoothing,\n"
   "or mixed-ACF noise modes, sidedness options, and joint calibration\n"
   "across multiple cluster-forming thresholds (-multithresh).\n"
   "Includes SUMA_SurfClustSim_core.c/.h and SUMA_SurfACF.h support."
 } ,

 /* PR #915 */
 { 20 , AUG , 2026 , PJM , "3dShuffle" , SUPER , TYPE_NEW_PROG ,
   "new program for permutation and sign-flip tests" ,
   "Run paired/repeated-measures and one-sample sign-flip tests or\n"
   "independent-group label-shuffle tests, with exact or random\n"
   "permutations, voxelwise empirical p-values, and max-statistic FWE\n"
   "correction.  Support single-brick and brickwise multi-brick inputs."
 } ,

 { 99,99,99, NULL,NULL, 99,99, NULL,NULL}  /** the end (do not delete) **/

} ;
