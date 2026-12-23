/* abspack.h - the stable C interface of ABSPACK 2.
 *
 * This is the ONLY header that bindings (Python, R, Julia, Fortran, ...) need.  It is plain C99, it
 * exposes no C++ type and no struct, only numbers, arrays and one opaque handle, so that it can be
 * called from any language.  Full description with examples: docs/C_API.md.
 *
 * CONVENTIONS, the same for every function
 *   Names       absp_d<operation>.  The "d" means double precision, as in LAPACK.
 *   Matrices    COLUMN-MAJOR as in LAPACK, Fortran, R and Julia: element (i,j), counted from 0, is
 *               A[i + j*lda], with lda >= max(1, number of rows).
 *   Integers    absp_int is always 64 bits, on every platform and with every BLAS.
 *   Inputs      are never modified (they are const) and must not overlap the outputs.
 *   Tolerances  a NEGATIVE value means "choose for me":
 *                 dep_tol  an equation counts as dependent on the previous ones when its new part is
 *                          smaller than dep_tol times its norm.  Default 1e-11.  Smaller values
 *                          suit matrices known to have full rank with a condition number above 1e12;
 *                          on the others rounding errors may then be taken for new equations.
 *                 res_tol  a dependent equation a'x = beta counts as satisfied when
 *                          |a'x - beta| <= res_tol (|beta| + ||a|| ||x||).  Default 1e-8.
 *   Result      every computational function returns an int status:
 *                 = 0   success
 *                 = -i  the i-th argument (counted from 1) is invalid: wrong size, NULL, or an input
 *                       array containing NaN or infinity.  The outputs are not touched.
 *                 > 0   the computation ran, but the PROBLEM has a peculiarity (enum below)
 *                 <= -1000  the library could not do its work (enum below)
 *   Threads     all functions can be called from several threads at the same time; one stream handle
 *               must be used by one thread at a time.
 */
#ifndef ABSPACK_H
#define ABSPACK_H

#include <stdint.h>

#define ABSP_VERSION_MAJOR 2
#define ABSP_VERSION_MINOR 0
#define ABSP_VERSION_PATCH 0

/* ABSP_STATIC must be defined by programs that link the static library on Windows (CMake does it). */
#if defined(ABSP_STATIC)
#  define ABSP_API
#elif defined(_WIN32)
#  if defined(ABSP_BUILDING)
#    define ABSP_API __declspec(dllexport)
#  else
#    define ABSP_API __declspec(dllimport)
#  endif
#elif defined(__GNUC__)
#  define ABSP_API __attribute__((visibility("default")))
#else
#  define ABSP_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef int64_t absp_int;

/* Status codes other than "-i = invalid argument i".  The values never change. */
enum {
    ABSP_OK = 0,
    ABSP_INCOMPATIBLE = 1,   /* the equations contradict each other: no exact solution exists */
    ABSP_SINGULAR = 2,       /* the minimiser does not exist or is not unique (absp_dkkt) */
    ABSP_NOT_CONVERGED = 3,  /* the iteration stopped before reaching the tolerance (absp_dlp) */
    ABSP_NO_MEMORY = -1000,
    ABSP_INTERNAL = -1001    /* unexpected failure, please report it */
};

/* ---- information ---------------------------------------------------------------------------- */

/* Version of the library in use, as 10000*major + 100*minor + patch (20000 for 2.0.0). */
ABSP_API int absp_version(void);

/* What performs the matrix products: "external BLAS" or "built-in". */
ABSP_API const char *absp_blas(void);

/* Fixed English description of a status code. Never NULL. */
ABSP_API const char *absp_status_string(int status);

/* Details on the last status != 0 returned to the CALLING THREAD, for example the name of the invalid
 * argument.  Never NULL; valid until the next call made by the same thread. */
ABSP_API const char *absp_last_error(void);

/* ---- linear systems and least squares -------------------------------------------------------- */

/* Solve A X = B, with A m x n of ANY shape and rank, by the implicit LX algorithm.
 *   B is m x nrhs, X is n x nrhs.  When the solution is not unique X is a "basic" one, with at least
 *   n - rank zeros.  rank (may be NULL) receives the numerical rank.
 * ABSP_INCOMPATIBLE: at least one column of B has no exact solution; X then satisfies only the
 *   independent equations selected by the algorithm.  Use absp_dlstsq for a best fit. */
ABSP_API int absp_dsolve(absp_int m, absp_int n, absp_int nrhs,
                         const double *A, absp_int lda, const double *B, absp_int ldb,
                         double dep_tol, double res_tol,
                         double *X, absp_int ldx, absp_int *rank);

/* As absp_dsolve, but X is the solution of MINIMUM Euclidean norm (modified Huang algorithm). */
ABSP_API int absp_dminnorm(absp_int m, absp_int n, absp_int nrhs,
                           const double *A, absp_int lda, const double *B, absp_int ldb,
                           double dep_tol, double res_tol,
                           double *X, absp_int ldx, absp_int *rank);

/* Least squares: minimise ||A x - b|| for every column b of B; any shape, any rank.  When the
 * minimiser is not unique, the one of minimum norm is returned.
 * Here dep_tol refers to the COLUMNS of A. */
ABSP_API int absp_dlstsq(absp_int m, absp_int n, absp_int nrhs,
                         const double *A, absp_int lda, const double *B, absp_int ldb,
                         double dep_tol,
                         double *X, absp_int ldx, absp_int *rank);

/* Rank of A and a basis of its null space (A Z = 0).
 *   Z has room for n columns (n x n); only the first n - rank are written.  Z may be NULL to obtain
 *   the rank alone.  The basis is not orthogonal: it contains an identity matrix in the rows of the
 *   unknowns that can be chosen freely. */
ABSP_API int absp_dnullspace(absp_int m, absp_int n, const double *A, absp_int lda,
                             double dep_tol,
                             double *Z, absp_int ldz, absp_int *rank);

/* ---- optimisation --------------------------------------------------------------------------- */

/* Quadratic programming with equality constraints:
 *        minimise 1/2 p'G p - g'p   subject to   C p = c
 *   G is n x n symmetric (both triangles are read), C is k x n and may have redundant rows.
 *   p has n elements.  lambda (k elements, may be NULL) receives the multipliers, defined by
 *   G p + C' lambda = g and equal to zero on redundant constraints.  rank (may be NULL) = rank of C.
 *   If G is indefinite on the null space of C, p is a stationary point and not a minimum: this is
 *   not detected.
 * ABSP_INCOMPATIBLE: the constraints contradict each other.
 * ABSP_SINGULAR: G is singular on the null space of C.  In both cases p and lambda are not
 *   meaningful. */
ABSP_API int absp_dkkt(absp_int n, absp_int k,
                       const double *G, absp_int ldg, const double *g,
                       const double *C, absp_int ldc, const double *c,
                       double dep_tol, double res_tol,
                       double *p, double *lambda, absp_int *rank);

/* Linear programming, by a primal-dual interior point method:
 *        minimise c'x   subject to   A x = b ,  0 <= x <= u        (A is m x n, m and n >= 1)
 *   u may be NULL (no upper bounds) and may contain +infinity; its values must be positive.
 *   tol <= 0 means 1e-8 (relative infeasibility and gap); max_iter <= 0 means 100.
 *   y (m multipliers), objective and iterations may be NULL.
 * ABSP_NOT_CONVERGED: x and y are the best point found.  Infeasible and unbounded problems end here
 *   too: they are not told apart. */
ABSP_API int absp_dlp(absp_int m, absp_int n,
                      const double *A, absp_int lda, const double *b,
                      const double *c, const double *u,
                      double tol, absp_int max_iter,
                      double *x, double *y, double *objective, absp_int *iterations);

/* ---- equations arriving one at a time ------------------------------------------------------- */

typedef struct absp_dstream absp_dstream;   /* opaque */

/* Which solution the stream keeps up to date.  The values never change. */
enum {
    ABSP_STREAM_BASIC = 0,    /* basic solution (implicit LX); n*n numbers of memory */
    ABSP_STREAM_MINNORM = 1   /* minimum norm (Huang); n*rank numbers of memory */
};

/* Create a stream for n unknowns, with no equations and solution x = 0.
 * Release it with absp_dstream_free. */
ABSP_API int absp_dstream_create(int kind, absp_int n, double dep_tol, double res_tol,
                                 absp_dstream **stream);

/* Add the equation a'x = beta.  a has n elements at distance inca >= 1 (row i of a column-major
 * matrix A is a = A + i, inca = lda).  added (may be NULL) receives 1 if the equation is new and 0 if
 * the previous ones already imply it.
 * ABSP_INCOMPATIBLE: it contradicts the previous ones; it is ignored and the stream stays usable. */
ABSP_API int absp_dstream_add(absp_dstream *stream, const double *a, absp_int inca, double beta,
                              int *added);

/* Copy the current solution into x (n elements).  rank (may be NULL) = independent equations. */
ABSP_API int absp_dstream_solution(const absp_dstream *stream, double *x, absp_int *rank);

/* Basis of the null space of the equations so far; Z and ldz as in absp_dnullspace. */
ABSP_API int absp_dstream_nullspace(const absp_dstream *stream, double *Z, absp_int ldz);

/* Release the stream.  NULL is accepted. */
ABSP_API void absp_dstream_free(absp_dstream *stream);

#ifdef __cplusplus
}
#endif
#endif /* ABSPACK_H */
