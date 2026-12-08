#ifndef THD_LINPROJ_H
#define THD_LINPROJ_H

/* Double-precision nuisance projection of exactly the supplied Z[n][k].
   No implicit intercept, centering, scaling, or normal equations. Relative
   SVD rank policy: s > rank_tol*smax in supplied units. Recovery returns the
   minimum-norm nuisance coefficients; redundant columns retain their mapping.
   k=0 is supported (identity projection, no nuisance coefficients).
   Immutable plans own their factors; a private workspace borrows the plan.
   Buffers are compact row-major with active q strides. Project permits exact
   input/output aliasing; solve requires separate output. No fit allocations.
   Projection makes a second pass to suppress roundoff, and treats residual
   norms <=64*DBL_EPSILON*max(n,k)*input_norm as numerical zero. */
typedef struct THD_linproj THD_linproj;
typedef struct THD_linproj_workspace THD_linproj_workspace;
THD_linproj *THD_linproj_prepare(const double *z, int n, int k, double rank_tol, char *err, int nerr);
int THD_linproj_rank(const THD_linproj *plan);
void THD_linproj_free(THD_linproj *plan);
THD_linproj_workspace *THD_linproj_workspace_alloc(const THD_linproj *plan, int max_response, char *err,
                                                   int nerr);
void THD_linproj_workspace_free(THD_linproj_workspace *w);
int THD_linproj_project(THD_linproj_workspace *w, const double *y, int q, double *projected, char *err,
                        int nerr);
int THD_linproj_solve(THD_linproj_workspace *w, const double *y, int q, double *gamma, char *err,
                      int nerr);

#endif
