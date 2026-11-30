#ifndef THD_LINALG_H
#define THD_LINALG_H

/* Related AFNI routines in cs_symeig.c (declared in cs.h): svd_double()
   computes a column-major SVD, and symeig_double()/symeigval_double() solve
   symmetric eigenproblems (used by 3dpc). This adapter uses the same EISPACK
   svd_() backend as svd_double(), with a separate row-major thin-factor API,
   explicit failure reporting, and per-call ordering rather than the global
   set_svd_sort() setting. It does not use svd_double()'s randomized recovery
   path; failed decompositions are reported to the caller. */

/* Thin double-precision SVD of a finite compact row-major matrix X[n][p].
   No centering, scaling of variables, or truncation is implied. Input is
   borrowed only during prepare and is never modified. Successful results own
   U[n][r], s[r], V[p][r], r=min(n,p), satisfying X=U diag(s) V'. Read these
   arrays without mutation; release the result with THD_svd_free (NULL-safe).
   rank counts s > cutoff=rank_tol*max(s); rank_tol must be finite in (0,1).
   All r columns are returned, including those below cutoff.

   CANONICAL gives descending nonnegative singular values and fixes each
   paired U/V sign so the first largest-magnitude V entry is positive. Tied
   singular vectors are not unique; compare subspaces across implementations.
   Zero input returns rank=0 and coordinate-basis U/V columns in this mode.
   NATIVE preserves the historical EISPACK order/signs and zero input's zero
   factors, for compatibility with existing fractional-ridge calculations.

   Returns NULL for invalid input, allocation failure, nonconvergence,
   failed reconstruction, or unrepresentable singular values. If err!=NULL
   and nerr>0, writes a terminated diagnostic on failure. Scratch and outputs
   cost O(n*p + r*r); no p*p allocation when p>n. Calls own their scratch and
   change no global EISPACK settings. */
#define THD_SVD_NATIVE 0
#define THD_SVD_CANONICAL 1

typedef struct {
   int n, p, r, rank;
   double *u, *s, *v, cutoff;
} THD_svd;

THD_svd *THD_svd_prepare(const double *x, int n, int p, double rank_tol,
                         int order, char *err, int nerr);
void THD_svd_free(THD_svd *s);

#endif
