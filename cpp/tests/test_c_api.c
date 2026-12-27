/* test_c_api.c - the C interface used from C, as a binding would do.
 * Checks results, status codes, leading dimensions and behaviour on wrong input. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "abspack.h"

static int failures = 0, checks = 0;
static void check(int ok, const char *what) {
    ++checks;
    if (!ok) ++failures;
    printf("%s %s\n", ok ? "ok:  " : "FAIL:", what);
}

/* Reproducible numbers in [-1,1], the same on every platform. */
static uint32_t seed = 1;
static double rnd(void) {
    seed = seed * 1664525u + 1013904223u;
    return (double)(seed >> 8) / 8388608.0 - 1.0;
}
static void fill(double *a, int n) { while (n-- > 0) *a++ = rnd(); }

/* Largest |A X - B|, or |A' (A X - B)| if normal != 0. */
static double residual(int m, int n, int k, const double *A, int lda, const double *X, int ldx,
                       const double *B, int ldb, int normal) {
    double worst = 0, *r = malloc(sizeof(double) * (size_t)(m + 1));
    int i, j, c;
    for (c = 0; c < k; ++c) {
        for (i = 0; i < m; ++i) {
            r[i] = -B[i + c * ldb];
            for (j = 0; j < n; ++j) r[i] += A[i + j * lda] * X[j + c * ldx];
            if (!normal && !(fabs(r[i]) <= worst)) worst = fabs(r[i]);
        }
        if (normal)
            for (j = 0; j < n; ++j) {
                double s = 0;
                for (i = 0; i < m; ++i) s += A[i + j * lda] * r[i];
                if (!(fabs(s) <= worst)) worst = fabs(s);
            }
    }
    free(r);
    return worst;
}
static double norm2(const double *x, int n) {
    double s = 0;
    while (n-- > 0) s += *x * *x, ++x;
    return s;
}

static void test_info(void) {
    check(absp_version() == 20300, "version");
    printf("      matrix products: %s\n", absp_blas());
    check(strcmp(absp_status_string(ABSP_OK), "success") == 0 && absp_status_string(12345) != NULL &&
          strcmp(absp_status_string(-3), "invalid argument") == 0, "status strings");
}

/* m x n systems with padding (lda > m), two right-hand sides; the padding must stay untouched. */
static void test_systems(int m, int n) {
    enum { K = 2 };
    const int lda = m + 3, ldb = m + 2, ldx = n + 1, small = m < n ? m : n;
    double *A = malloc(sizeof(double) * (size_t)(lda * n)), *B = calloc((size_t)(ldb * K), sizeof(double));
    double *X = malloc(sizeof(double) * (size_t)(ldx * K)), *Y = malloc(sizeof(double) * (size_t)(ldx * K));
    double *x0 = malloc(sizeof(double) * (size_t)n), *copy = malloc(sizeof(double) * (size_t)(lda * n));
    absp_int rank = -1;
    int i, j, c;
    char text[100];
    fill(A, lda * n);
    for (j = 0; j < n; ++j) A[m + j * lda] = NAN;       /* padding is never read */
    memcpy(copy, A, sizeof(double) * (size_t)(lda * n));
    for (c = 0; c < K; ++c) {                           /* B = A x0: compatible by construction */
        fill(x0, n);
        for (j = 0; j < n; ++j)
            for (i = 0; i < m; ++i) B[i + c * ldb] += A[i + j * lda] * x0[j];
    }
    for (c = 0; c < K; ++c) X[n + c * ldx] = Y[n + c * ldx] = 42;
    sprintf(text, "dsolve %dx%d", m, n);
    check(absp_dsolve(m, n, K, A, lda, B, ldb, -1, -1, X, ldx, &rank) == ABSP_OK && rank == small &&
          residual(m, n, K, A, lda, X, ldx, B, ldb, 0) < 1e-9, text);
    sprintf(text, "dminnorm %dx%d", m, n);
    check(absp_dminnorm(m, n, K, A, lda, B, ldb, -1, -1, Y, ldx, &rank) == ABSP_OK && rank == small &&
          residual(m, n, K, A, lda, Y, ldx, B, ldb, 0) < 1e-9 && norm2(Y, n) <= norm2(X, n) * (1 + 1e-9), text);
    check(X[n] == 42 && X[n + ldx] == 42 && Y[n] == 42 && Y[n + ldx] == 42 &&
          memcmp(A, copy, sizeof(double) * (size_t)(lda * n)) == 0, "  padding and inputs untouched");
    fill(B, ldb * K);
    sprintf(text, "dlstsq %dx%d", m, n);
    check(absp_dlstsq(m, n, K, A, lda, B, ldb, -1, X, ldx, &rank) == ABSP_OK && rank == small &&
          residual(m, n, K, A, lda, X, ldx, B, ldb, 1) < 1e-9, text);
    {                                                   /* the same solution, refined */
        double change[K], d = 0;
        check(absp_dlstsq_refined(m, n, K, A, lda, B, ldb, -1, Y, ldx, &rank, change) == ABSP_OK && rank == small &&
              change[0] < 1e-9 && change[1] < 1e-9, "  dlstsq_refined converges");
        for (c = 0; c < K; ++c)
            for (j = 0; j < n; ++j) d = fmax(d, fabs(X[j + c * ldx] - Y[j + c * ldx]));
        check(d < 1e-9, "  and agrees with dlstsq");
    }
    if (m > n)
        check(absp_dsolve(m, n, K, A, lda, B, ldb, -1, -1, X, ldx, NULL) == ABSP_INCOMPATIBLE &&
              absp_dminnorm(m, n, K, A, lda, B, ldb, -1, -1, X, ldx, NULL) == ABSP_INCOMPATIBLE &&
              strstr(absp_last_error(), "incompatible") != NULL, "  incompatible systems reported");
    free(A), free(B), free(X), free(Y), free(x0), free(copy);
}

/* Staircase matrices with real numbers (6 nonzeros in each row, moving to the right).  Their first rows are often
 * ill-conditioned all together, although each has a good part of its own: a basis chosen in the order of the rows spoils
 * the other equations.  With deficient != 0 one column in seven is proportional to the one before, so that the rank is
 * smaller than n.  The solution is taken in the space of the rows, x0 = A^T y: it is the one of minimum norm. */
static double uniform(unsigned long long *state) {
    *state = *state * 6364136223846793005ull + 1442695040888963407ull;
    return (double)(*state >> 11) / 9007199254740992.0 * 2.8 - 1.4;
}
static void test_staircase(int m, int n, int deficient) {
    unsigned long long state = 7;
    double *A = malloc(sizeof(double) * (size_t)(m * n)), *x0 = malloc(sizeof(double) * (size_t)n),
           *x = malloc(sizeof(double) * (size_t)n), *b = malloc(sizeof(double) * (size_t)m), worst;
    int trial, i, j, wrong = 0, rank_wanted = n;
    char text[100];
    if (deficient)
        for (j = 3; j < n; j += 7) --rank_wanted;
    if (rank_wanted > m) rank_wanted = m;
    for (trial = 0; trial < 100; ++trial) {
        absp_int rank = 0;
        int status;
        memset(A, 0, sizeof(double) * (size_t)(m * n));
        for (i = 0; i < m; ++i)
            for (j = i * n / m; j < n && j < i * n / m + 6; ++j) A[i + j * m] = uniform(&state);
        if (deficient)
            for (j = 3; j < n; j += 7) {
                const double factor = 1.0 + (double)(int)(uniform(&state) * 2) / 9;
                for (i = 0; i < m; ++i) A[i + j * m] = A[i + (j - 1) * m] * factor;
            }
        for (j = 0; j < n; ++j) x0[j] = 0;
        for (i = 0; i < m; ++i) {
            const double y = uniform(&state) / 3;
            for (j = 0; j < n; ++j) x0[j] += A[i + j * m] * y;
        }
        for (i = 0; i < m; ++i)
            for (b[i] = 0, j = 0; j < n; ++j) b[i] += A[i + j * m] * x0[j];
        status = absp_dminnorm(m, n, 1, A, m, b, m, -1, -1, x, n, &rank);
        for (worst = 0, j = 0; j < n; ++j) worst = fmax(worst, fabs(x[j] - x0[j]) / (1 + fabs(x0[j])));
        if (status != ABSP_OK || rank != rank_wanted || worst > 1e-7) ++wrong;
        if (m >= n) {                                  /* the same x is the least squares solution of minimum norm */
            status = absp_dlstsq(m, n, 1, A, m, b, m, -1, x, n, &rank);
            for (worst = 0, j = 0; j < n; ++j) worst = fmax(worst, fabs(x[j] - x0[j]) / (1 + fabs(x0[j])));
            if (status != ABSP_OK || rank != rank_wanted || worst > 1e-7) ++wrong;
        }
    }
    sprintf(text, "dminnorm, dlstsq on staircase matrices %dx%d%s (%d wrong)", m, n, deficient ? ", deficient" : "", wrong);
    check(wrong == 0, text);
    free(A), free(x0), free(x), free(b);
}

/* Integer data with a known solution: the Hilbert matrix of order 8 times 360360, cond 1.5e10. */
/* cond 1e13 and 5e14, with 2000 right-hand sides.  For some of them the first solution is by chance much better than the others, and
   its second correction is not smaller than the first: the iteration must go on. */
static void test_refined_many(absp_int n, double lcm) {      /* lcm: least common multiple of 1, ..., 2 n - 1 */
    enum { K = 2000, MAX = 11 };
    static double A[2 * MAX * MAX], B[2 * MAX * K], X[MAX * K], Y[MAX * K];
    const absp_int m = 2 * n;
    absp_int i, j, k, rank = 0;
    unsigned long g = 1;
    double worst = 0;
    int status;
    for (i = 0; i < n; ++i)
        for (j = 0; j < n; ++j) A[i + j * m] = A[i + n + j * m] = lcm / (double)(i + j + 1);        /* integers */
    for (k = 0; k < K; ++k) {
        for (j = 0; j < n; ++j) {
            g = (1103515245UL * g + 12345UL) & 0x7fffffffUL;
            X[j + k * n] = 1.0 + (double)((g >> 16) % 8);
        }
        for (i = 0; i < n; ++i) {                                  /* the residual (s, -s) is orthogonal to the columns */
            double sum = 0, s;
            g = (1103515245UL * g + 12345UL) & 0x7fffffffUL;
            s = (double)((g >> 16) % 2001) - 1000.0;
            for (j = 0; j < n; ++j) sum += A[i + j * m] * X[j + k * n];
            B[i + k * m] = sum + s, B[i + n + k * m] = sum - s;
        }
    }
    status = absp_dlstsq_refined(m, n, K, A, m, B, m, -1, Y, n, &rank, NULL);
    for (i = 0; i < n * K; ++i) worst = fmax(worst, fabs(Y[i] / X[i] - 1));
    check(status == ABSP_OK && rank == n && worst < 1e-14, "refined least squares, 2000 right-hand sides, cond above 1e13");
}

static void test_refined(void) {
    enum { N = 8 };
    double A[2 * N * N], b[2 * N], x[2 * N], change, before = 0, after = 0;
    absp_int rank;
    int i, j;
    const double singular[] = {1, 2, 3, 2, 4, 6}, rhs[] = {1, 2, 4};
    for (i = 0; i < N; ++i) {
        b[i] = i + 1, b[N + i] = -i - 1;                /* orthogonal to the columns of (A; A) */
        for (j = 0; j < N; ++j) {
            A[i + 2 * N * j] = A[N + i + 2 * N * j] = 360360 / (i + j + 1);
            b[i] += A[i + 2 * N * j] * (j - 3), b[N + i] += A[i + 2 * N * j] * (j - 3);
        }
    }
    absp_dlstsq(2 * N, N, 1, A, 2 * N, b, 2 * N, 1e-14, x, N, NULL);
    for (j = 0; j < N; ++j) before = fmax(before, fabs(x[j] - (j - 3)));
    check(absp_dlstsq_refined(2 * N, N, 1, A, 2 * N, b, 2 * N, -1, x, N, &rank, &change) == ABSP_OK && rank == N, "refined least squares, cond 1e10");
    for (j = 0; j < N; ++j) after = fmax(after, fabs(x[j] - (j - 3)));
    printf("      error %.1e, without refinement %.1e, estimated %.1e\n", after, before, change);
    check(after < 1e-14 && before > 1e-10 && change > before / 100 && change < before * 100, "  exact to the last digits, and the error before is estimated");
    check(absp_dlstsq_refined(3, 2, 1, singular, 3, rhs, 3, -1, x, 2, &rank, &change) == ABSP_NOT_CONVERGED && rank == 1 &&
          change != change && fabs(x[1] - 2 * x[0]) < 1e-14, "  deficient rank: status, and the ordinary solution");
    {   /* The last unknown is negligible in the scaled problem and the largest of x: (1, ..., 1, -9), apart from 1e-30.  The
           answer must be right with any BLAS: once, with some processors, it was called right with an error of 1e-12. */
        enum { M = 8 };
        const double tiny = ldexp(1.0, -100);
        double T[M * M], c[M], y[M], error = 0;
        int i, j, status;
        for (j = 0; j < M; ++j)
            for (i = 0; i < M; ++i)
                T[i + j * M] = i < 7 && j < 7 ? 360360.0 / (i + j + 1) : i == j ? 3 * tiny : tiny * (1 + (i < j ? i : j));
        for (i = 0; i < M; ++i)
            for (c[i] = i < 7 ? 0 : tiny, j = 0; i < 7 && j < 7; ++j) c[i] += T[i + j * M];
        status = absp_dlstsq_refined(M, M, 1, T, M, c, M, -1, y, M, &rank, &change);
        for (i = 0; i < M; ++i) error = fmax(error, fabs(y[i] - (i < 7 ? 1 : -9)));
        check(status == ABSP_OK && error < 1e-13, "  right with a row and a column of 1e-30");
    }
    check(absp_dlstsq_refined(3, 2, 1, singular, 2, rhs, 3, -1, x, 2, &rank, &change) == -5, "  invalid argument");
    check(absp_dlstsq_refined(0, 2, 1, NULL, 1, NULL, 1, -1, x, 2, &rank, NULL) == 0 && x[0] == 0 && x[1] == 0, "  no equations");
}

static void test_small(void) {
    /* x + y + z = 3, twice, and x - y = 0 */
    const double A[] = {1, 2, 1, 1, 2, -1, 1, 2, 0}, b[] = {3, 6, 0}, wrong[] = {3, 7, 0};
    double x[3], Z[9];
    absp_int rank;
    int st = absp_dminnorm(3, 3, 1, A, 3, b, 3, -1, -1, x, 3, &rank);
    check(st == 0 && rank == 2 && fabs(x[0] - 1) + fabs(x[1] - 1) + fabs(x[2] - 1) < 1e-14, "minimum norm, by hand");
    check(absp_dsolve(3, 3, 1, A, 3, wrong, 3, -1, -1, x, 3, &rank) == ABSP_INCOMPATIBLE && rank == 2, "contradiction");
    st = absp_dnullspace(3, 3, A, 3, -1, Z, 3, &rank);
    check(st == 0 && rank == 2 && fabs(Z[0] - Z[1]) < 1e-15 && fabs(Z[0] + Z[1] + Z[2]) < 1e-15 && norm2(Z, 3) > 0.5, "null space");
    rank = 0;
    check(absp_dnullspace(3, 3, A, 3, -1, NULL, 0, &rank) == 0 && rank == 2, "rank only");
    /* empty problems */
    x[0] = x[1] = 9;
    check(absp_dsolve(0, 2, 1, NULL, 1, NULL, 1, -1, -1, x, 2, &rank) == 0 && rank == 0 && x[0] == 0 && x[1] == 0, "no equations: x = 0");
    x[0] = x[1] = 9;
    check(absp_dminnorm(0, 2, 1, NULL, 1, NULL, 1, -1, -1, x, 2, &rank) == 0 && x[0] == 0 && x[1] == 0 &&
          absp_dlstsq(0, 2, 1, NULL, 1, NULL, 1, -1, x, 2, &rank) == 0 && x[1] == 0, "the same, minimum norm and least squares");
    check(absp_dsolve(2, 0, 1, NULL, 2, b, 2, -1, -1, NULL, 1, &rank) == ABSP_INCOMPATIBLE &&
          absp_dsolve(2, 2, 0, A, 3, NULL, 2, -1, -1, NULL, 2, &rank) == 0, "no unknowns, no right-hand sides");
}

/* A = L R of rank r, m x n, and a right-hand side that has no exact solution.  Rounding noise must not be
 * taken for a new equation: the rank would be wrong and the solution of the order of 1e14. */
static void test_deficient(int m, int n, int r) {
    double *L = malloc(sizeof(double) * (size_t)(m * r)), *R = malloc(sizeof(double) * (size_t)(r * n));
    double *A = calloc((size_t)(m * n), sizeof(double)), *b = malloc(sizeof(double) * (size_t)m);
    double *x = malloc(sizeof(double) * (size_t)n), *row = malloc(sizeof(double) * (size_t)n);
    int i, j, t, trial, kind, ranks = 1, refused = 1, fit = 1, streams = 1;
    char text[100];
    for (trial = 0; trial < 5; ++trial) {
        absp_int k1, k2, k3, k4;
        fill(L, m * r), fill(R, r * n), fill(b, m);
        memset(A, 0, sizeof(double) * (size_t)(m * n));
        for (j = 0; j < n; ++j)
            for (t = 0; t < r; ++t)
                for (i = 0; i < m; ++i) A[i + j * m] += L[i + t * m] * R[t + j * r];
        refused = refused && absp_dsolve(m, n, 1, A, m, b, m, -1, -1, x, n, &k1) == ABSP_INCOMPATIBLE &&
                  absp_dminnorm(m, n, 1, A, m, b, m, -1, -1, x, n, &k2) == ABSP_INCOMPATIBLE;
        fit = fit && absp_dlstsq(m, n, 1, A, m, b, m, -1, x, n, &k3) == ABSP_OK && norm2(x, n) < 1e6 &&
              residual(m, n, 1, A, m, x, n, b, m, 1) < 1e-8;
        ranks = ranks && absp_dnullspace(m, n, A, m, -1, NULL, 1, &k4) == ABSP_OK &&
                k1 == r && k2 == r && k3 == r && k4 == r;
        for (kind = 0; kind < 2 && trial == 0; ++kind) {
            absp_dstream *s = NULL;
            absp_dstream_create(kind, n, -1, -1, &s);
            for (i = 0; i < m; ++i) {
                for (j = 0; j < n; ++j) row[j] = A[i + j * m];
                absp_dstream_add(s, row, 1, b[i], NULL);
            }
            streams = streams && absp_dstream_solution(s, x, &k1) == ABSP_OK && k1 == r;
            absp_dstream_free(s);
        }
    }
    sprintf(text, "rank %d of %dx%d: exact rank", r, m, n);
    check(ranks, text);
    check(refused, "  contradiction reported");
    check(fit, "  least squares");
    check(streams, "  streams");
    free(L), free(R), free(A), free(b), free(x), free(row);
}

static void test_arguments(void) {
    double A[4] = {1, 0, 0, 1}, b[2] = {1, 2}, x[2] = {7, 7}, bad[4] = {1, 0, NAN, 1};
    check(absp_dsolve(-1, 2, 1, A, 2, b, 2, -1, -1, x, 2, NULL) == -1 &&
          absp_dsolve(2, 2, 1, NULL, 2, b, 2, -1, -1, x, 2, NULL) == -4 &&
          absp_dsolve(2, 2, 1, bad, 2, b, 2, -1, -1, x, 2, NULL) == -4 &&
          absp_dsolve(2, 2, 1, A, 1, b, 2, -1, -1, x, 2, NULL) == -5 &&
          absp_dsolve(2, 2, 1, A, 2, b, 2, NAN, -1, x, 2, NULL) == -8 &&
          absp_dsolve(2, 2, 1, A, 2, b, 2, -1, -1, x, 1, NULL) == -11, "invalid arguments are numbered");
    check(strstr(absp_last_error(), "ldx") != NULL, "  and named in the message");
    check(x[0] == 7 && x[1] == 7, "  and the output is not touched");
    check(absp_dstream_add(NULL, b, 1, 0, NULL) == -1 && absp_dstream_create(9, 2, -1, -1, NULL) == -1, "stream arguments");
    {
        absp_dstream *s = NULL;
        check(absp_dstream_create(ABSP_STREAM_BASIC, INT64_MAX, -1, -1, &s) == ABSP_NO_MEMORY && s == NULL, "impossible size: no memory");
    }
}

static void test_kkt(void) {
    enum { N = 40, K = 12 };
    static double M[N * N], G[N * N], C[K * N], g[N], c[K], p[N], l[K];
    double worst = 0;
    absp_int rank;
    int i, j, t, st;
    fill(M, N * N), fill(C, K * N), fill(g, N), fill(c, K);
    for (i = 0; i < N; ++i)
        for (j = 0; j < N; ++j)
            for (G[i + j * N] = (i == j), t = 0; t < N; ++t) G[i + j * N] += M[t + i * N] * M[t + j * N];
    for (j = 0; j < N; ++j) C[5 + j * K] = 2 * C[1 + j * K];         /* a redundant constraint */
    c[5] = 2 * c[1];
    st = absp_dkkt(N, K, G, N, g, C, K, c, -1, -1, p, l, &rank);
    for (i = 0; i < N; ++i) {
        double r = -g[i];
        for (j = 0; j < N; ++j) r += G[i + j * N] * p[j];
        for (t = 0; t < K; ++t) r += C[t + i * K] * l[t];
        worst = fmax(worst, fabs(r));
    }
    worst = fmax(worst, residual(K, N, 1, C, K, p, N, c, K, 0));
    check(st == 0 && rank == K - 1 && l[5] == 0 && worst < 1e-10, "dkkt: optimality conditions");
    c[5] += 1;
    check(absp_dkkt(N, K, G, N, g, C, K, c, -1, -1, p, NULL, NULL) == ABSP_INCOMPATIBLE, "dkkt: incompatible constraints");
    memset(G, 0, sizeof G);
    check(absp_dkkt(N, 5, G, N, g, C, K, c, -1, -1, p, l, NULL) == ABSP_SINGULAR, "dkkt: singular");
    for (i = 0; i < N; ++i) G[i + i * N] = 2;
    check(absp_dkkt(N, 0, G, N, g, NULL, 1, NULL, -1, -1, p, NULL, NULL) == 0 && fabs(p[3] - g[3] / 2) < 1e-15, "dkkt: no constraints");
}

static void test_lp(void) {
    /* max 3x + 5y,  x <= 4, 2y <= 12, 3x + 2y <= 18 (Wyndor): x = 2, y = 6, value 36 */
    const double A[] = {1, 0, 3, 0, 2, 2, 1, 0, 0, 0, 1, 0, 0, 0, 1}, b[] = {4, 12, 18}, c[] = {-3, -5, 0, 0, 0};
    const double u[] = {INFINITY, 5, INFINITY, INFINITY, INFINITY}, zero[] = {1, 1, 0, 1, 1};
    double x[5], y[3], value;
    absp_int it;
    int st = absp_dlp(3, 5, A, 3, b, c, NULL, 0, 0, x, y, &value, &it);
    check(st == 0 && fabs(value + 36) < 1e-5 && fabs(x[0] - 2) < 1e-5 && fabs(x[1] - 6) < 1e-5 && it > 0, "dlp");
    check(fabs(4 * y[0] + 12 * y[1] + 18 * y[2] + 36) < 1e-5, "dlp: multipliers");
    st = absp_dlp(3, 5, A, 3, b, c, u, 0, 0, x, NULL, &value, NULL);
    check(st == 0 && fabs(x[1] - 5) < 1e-5 && fabs(x[0] - 8.0 / 3) < 1e-5, "dlp: upper bound");
    check(absp_dlp(3, 5, A, 3, b, c, zero, 0, 0, x, NULL, NULL, NULL) == -7, "dlp: invalid bound");
    check(absp_dlp(3, 5, A, 3, b, c, NULL, 0, 1, x, NULL, NULL, NULL) == ABSP_NOT_CONVERGED, "dlp: iteration limit");
    {
        /* x + y + z = -1 has no solution with x, y, z >= 0.  Proof: A'y <= 0 and b'y = 1 */
        const double B[] = {1, 1, 1}, r[] = {-1}, k[] = {1, 1, 1};
        st = absp_dlp(1, 3, B, 1, r, k, NULL, 0, 0, x, y, &value, NULL);
        check(st == ABSP_INCOMPATIBLE && isnan(x[0]) && value > 0 && isinf(value) && fabs(y[0] + 1) < 1e-9, "dlp: infeasible");
    }
    {
        /* min -x with x - y = 1: the direction (1, 1) */
        const double B[] = {1, -1}, r[] = {1}, k[] = {-1, 0};
        st = absp_dlp(1, 2, B, 1, r, k, NULL, 0, 0, x, y, &value, NULL);
        check(st == ABSP_UNBOUNDED && fabs(x[0] - 1) < 1e-9 && fabs(x[1] - 1) < 1e-9 && isnan(y[0]) && value < 0 && isinf(value),
              "dlp: unbounded");
        check(strcmp(absp_status_string(st), "the objective has no minimum") == 0, "dlp: name of the status");
    }
}

static void test_stream(int kind) {
    enum { M = 6, N = 9 };
    double A[M * N], b[M], x[N], y[N], Z[N * N], row[N];
    absp_dstream *s = NULL;
    absp_int rank = -1;
    int i, j, c, added = -1, ok = 1;
    double worst = 0;
    fill(A, M * N), fill(b, M);
    check(absp_dstream_create(kind, N, -1, -1, &s) == 0 && s != NULL, kind == 0 ? "stream, basic" : kind == 1 ? "stream, minimum norm" : "stream, editable");
    for (i = 0; i < M; ++i) ok = ok && absp_dstream_add(s, A + i, M, b[i], &added) == 0 && added == 1;
    ok = ok && absp_dstream_solution(s, x, &rank) == 0 && rank == M;
    check(ok && residual(M, N, 1, A, M, x, N, b, M, 0) < 1e-12, "  solution");
    if (kind == ABSP_STREAM_MINNORM) {
        absp_dminnorm(M, N, 1, A, M, b, M, -1, -1, y, N, NULL);
        for (j = 0; j < N; ++j) worst = fmax(worst, fabs(x[j] - y[j]));
        check(worst < 1e-12, "  equals dminnorm");
    }
    for (j = 0; j < N; ++j) row[j] = A[0 + j * M] - A[3 + j * M];
    check(absp_dstream_add(s, row, 1, b[0] - b[3], &added) == 0 && added == 0, "  redundant equation");
    check(absp_dstream_add(s, row, 1, b[0] - b[3] + 1, &added) == ABSP_INCOMPATIBLE && added == 0 &&
          absp_dstream_solution(s, y, &rank) == 0 && rank == M && memcmp(x, y, sizeof x) == 0, "  contradiction ignored");
    ok = absp_dstream_nullspace(s, Z, N) == 0;
    memset(b, 0, sizeof b);
    for (c = 0, worst = 0; c < N - M; ++c) {
        worst = fmax(worst, residual(M, N, 1, A, M, Z + c * N, N, b, M, 0));
        ok = ok && norm2(Z + c * N, N) >= 1;
    }
    check(ok && worst < 1e-12, "  null space");
    absp_dstream_free(s);
    absp_dstream_free(NULL);
}

/* ---- functions added in 2.1.0 --------------------------------------------------------------------- */

/* Random strictly convex problems with equations and inequalities: the optimality conditions, which for a
 * convex problem are also sufficient, are checked one by one. */
static void test_qp(void) {
    enum { N = 30, M = 5, K = 60, LDA = M + 2, LDC = K + 1 };
    static double R[N * N], G[N * N], A[LDA * N], C[LDC * N], g[N], b[M], d[K], x0[N], x[N], y[M], z[K];
    double gradient = 0, equations, outside = 0, sign = 0, complementarity = 0, slack;
    absp_int it = -1;
    int i, j, t, st, active = 0;
    fill(R, N * N), fill(A, LDA * N), fill(C, LDC * N), fill(g, N), fill(x0, N);
    for (j = 0; j < N; ++j) g[j] *= 50;                     /* far from the constraints: many become active */
    for (i = 0; i < N; ++i)
        for (j = 0; j < N; ++j)
            for (G[i + j * N] = (i == j), t = 0; t < N; ++t) G[i + j * N] += R[t + i * N] * R[t + j * N];
    for (i = 0; i < M; ++i)
        for (b[i] = 0, j = 0; j < N; ++j) b[i] += A[i + j * LDA] * x0[j];
    for (i = 0; i < K; ++i)                                 /* x0 satisfies everything */
        for (d[i] = 0.1, j = 0; j < N; ++j) d[i] += C[i + j * LDC] * x0[j];
    st = absp_dqp(N, M, K, G, N, g, A, LDA, b, C, LDC, d, 0, -1, 0, x, y, z, &it);
    for (j = 0; j < N; ++j) {
        double r = -g[j];
        for (i = 0; i < N; ++i) r += G[j + i * N] * x[i];
        for (i = 0; i < M; ++i) r += A[i + j * LDA] * y[i];
        for (i = 0; i < K; ++i) r += C[i + j * LDC] * z[i];
        gradient = fmax(gradient, fabs(r));
    }
    equations = residual(M, N, 1, A, LDA, x, N, b, M, 0);
    for (i = 0; i < K; ++i) {
        for (slack = d[i], j = 0; j < N; ++j) slack -= C[i + j * LDC] * x[j];
        outside = fmax(outside, -slack);
        sign = fmax(sign, -z[i]);
        complementarity = fmax(complementarity, fabs(z[i] * slack));
        active += z[i] > 0;
    }
    check(st == ABSP_OK && it > 0 && gradient < 1e-9 && equations < 1e-9, "dqp: gradient and equations");
    check(outside < 1e-9 && sign == 0 && complementarity < 1e-8 && active > 0, "dqp: inequalities and signs of the multipliers");

    /* without inequalities it is the problem of absp_dkkt, with the same signs */
    {
        static double p[N], l[M];
        double worst = 0;
        absp_dkkt(N, M, G, N, g, A, LDA, b, -1, -1, p, l, NULL);
        st = absp_dqp(N, M, 0, G, N, g, A, LDA, b, NULL, 1, NULL, 0, -1, 0, x, y, NULL, NULL);
        for (j = 0; j < N; ++j) worst = fmax(worst, fabs(p[j] - x[j]));
        for (i = 0; i < M; ++i) worst = fmax(worst, fabs(l[i] - y[i]));
        check(st == ABSP_OK && worst < 1e-9, "dqp: equals dkkt without inequalities");
    }
    /* programs in sequence: the answers of absp_dqp */
    {
        absp_dqp_sequence *s = NULL, *none = NULL;
        static double p[N], u[M], v[K];
        double worst = 0;
        int t, same = absp_dqp_create(N, M, K, G, N, A, LDA, C, LDC, 0, -1, 0, &s) == ABSP_OK;
        for (t = 0; t < 5; ++t) {
            g[0] += t, d[1] += 0.01 * t;
            same = same && absp_dqp(N, M, K, G, N, g, A, LDA, b, C, LDC, d, 0, -1, 0, x, y, z, NULL) == ABSP_OK &&
                   absp_dqp_next(s, g, b, d, p, u, v, &it) == ABSP_OK;
            for (j = 0; j < N; ++j) worst = fmax(worst, fabs(p[j] - x[j]));
            for (i = 0; i < M; ++i) worst = fmax(worst, fabs(u[i] - y[i]));
            for (i = 0; i < K; ++i) worst = fmax(worst, fabs(v[i] - z[i]));
        }
        check(same && worst < 1e-8, "dqp_next: equals dqp");
        check(absp_dqp_next(NULL, g, b, d, p, u, v, NULL) == -1 && absp_dqp_next(s, NULL, b, d, p, u, v, NULL) == -2 &&
              absp_dqp_next(s, g, b, NULL, p, u, v, NULL) == -4 && absp_dqp_next(s, g, b, d, NULL, u, v, NULL) == -5 &&
              absp_dqp_create(N, M, K, G, N - 1, A, LDA, C, LDC, 0, -1, 0, &none) == -5 && none == NULL &&
              absp_dqp_create(N, M, K, G, N, A, LDA, C, LDC, 0, -1, 0, NULL) == -13, "dqp_create, dqp_next: arguments");
        absp_dqp_free(s);
        absp_dqp_free(NULL);
    }
    check(absp_dqp(N, M, K, G, N, g, A, LDA, b, C, LDC, d, 0, -1, 1, x, y, z, &it) == ABSP_NOT_CONVERGED && it == 1 &&
          isfinite(x[0]), "dqp: iteration limit");
    G[0] = -1;
    {
        absp_dqp_sequence *s = NULL;
        check(absp_dqp_create(N, M, K, G, N, A, LDA, C, LDC, 0, -1, 0, &s) == ABSP_NOT_POSITIVE_DEFINITE && s == NULL,
              "dqp_create: G not positive definite");
    }
    check(absp_dqp(N, M, K, G, N, g, A, LDA, b, C, LDC, d, 0, -1, 0, x, y, z, NULL) == ABSP_NOT_POSITIVE_DEFINITE &&
          isnan(x[0]) && isnan(y[0]) && isnan(z[0]), "dqp: G not positive definite");
}

static void test_qp_small(void) {
    /* the point of  x + y <= 1, x >= 0  nearest to (2, 1) is (1, 0), with multiplier 1 */
    const double I[] = {1, 0, 0, 1}, x0[] = {2, 1}, C[] = {1, -1, 1, 0}, d[] = {1, 0};
    const double contradiction[] = {1, -2};                 /* x + y <= 1 and x >= 2, y >= 0 */
    const double C3[] = {1, -1, 0, 1, 0, -1}, d3[] = {1, -2, 0};
    double x[2], y[1], z[3], v = -1;
    int st = absp_dqp(2, 0, 2, I, 2, x0, NULL, 1, NULL, C, 2, d, 0, -1, 0, x, NULL, z, NULL);
    check(st == 0 && fabs(x[0] - 1) + fabs(x[1]) < 1e-14 && fabs(z[0] - 1) + fabs(z[1]) < 1e-14, "dqp: nearest point, by hand");
    check(absp_dqp(2, 0, 3, I, 2, x0, NULL, 1, NULL, C3, 3, d3, 0, -1, 0, x, NULL, z, NULL) == ABSP_INCOMPATIBLE && isnan(x[0]),
          "dqp: incompatible constraints");
    st = absp_dfeasible(2, 0, 2, NULL, 1, NULL, C, 2, contradiction, 0, -1, 0, x, NULL, z, &v);
    check(st == 0 && v < 1e-9 && x[0] >= 2 - 1e-9 && x[0] + x[1] <= 1 + 1e-9 && z[0] == 0, "dfeasible: a point");
    st = absp_dfeasible(2, 0, 3, NULL, 1, NULL, C3, 3, d3, 0, -1, 0, x, NULL, z, &v);
    check(st == ABSP_INCOMPATIBLE && v > 0 && z[0] >= 0 && z[1] >= 0 && z[2] >= 0 &&
          fabs(z[0] - z[1]) + fabs(z[0] - z[2]) < 1e-12 && fabs(z[0] - 2 * z[1] + 1) < 1e-12, "dfeasible: proof, by hand");
    {   /* x + y = 1, 2x + 2y = 3: the proof uses the equations alone */
        const double A[] = {1, 2, 1, 2}, b[] = {1, 3};
        double w[2];
        st = absp_dfeasible(2, 2, 0, A, 2, b, NULL, 1, NULL, 0, -1, 0, x, w, NULL, NULL);
        check(st == ABSP_INCOMPATIBLE && fabs(w[0] + 2 * w[1]) < 1e-12 && fabs(w[0] + 3 * w[1] + 1) < 1e-12, "dfeasible: proof with equations");
    }
    /* no unknowns: 0 <= d is true or false */
    check(absp_dfeasible(0, 0, 1, NULL, 1, NULL, NULL, 1, d, 0, -1, 0, NULL, NULL, NULL, NULL) == 0 &&
          absp_dfeasible(0, 0, 2, NULL, 1, NULL, NULL, 2, contradiction, 0, -1, 0, NULL, NULL, z, NULL) == ABSP_INCOMPATIBLE &&
          absp_dqp(0, 0, 2, NULL, 1, NULL, NULL, 1, NULL, NULL, 2, contradiction, 0, -1, 0, NULL, NULL, NULL, NULL) == ABSP_INCOMPATIBLE &&
          absp_dqp(2, 0, 0, I, 2, x0, NULL, 1, NULL, NULL, 1, NULL, 0, -1, 0, x, NULL, NULL, NULL) == 0 && x[0] == 2, "dqp, dfeasible: empty problems");
    check(absp_dqp(2, 0, 2, I, 1, x0, NULL, 1, NULL, C, 2, d, 0, -1, 0, x, NULL, z, NULL) == -5 &&
          absp_dqp(2, 0, 2, I, 2, x0, NULL, 1, NULL, NULL, 2, d, 0, -1, 0, x, NULL, z, NULL) == -10 &&
          absp_dqp(2, 0, 2, I, 2, x0, NULL, 1, NULL, C, 2, d, NAN, -1, 0, x, NULL, z, NULL) == -13 &&
          absp_dqp(2, 0, 2, I, 2, x0, NULL, 1, NULL, C, 2, d, 0, -1, 0, NULL, NULL, z, NULL) == -16 &&
          absp_dfeasible(2, 1, 0, NULL, 1, d, NULL, 1, NULL, 0, -1, 0, x, NULL, NULL, NULL) == -4 &&
          absp_dfeasible(2, 0, 2, NULL, 1, NULL, C, 1, d, 0, -1, 0, x, NULL, NULL, NULL) == -8 &&
          absp_dfeasible(2, 0, 2, NULL, 1, NULL, C, 2, d, 0, -1, 0, NULL, y, NULL, NULL) == -13, "dqp, dfeasible: invalid arguments are numbered");
}

/* A long random sequence of additions, removals and rank-one changes, against a plain copy of the equations
 * changed in the same way.  At the end x must be small and accurate, which also checks that it does not
 * drift in the null space. */
static void test_editable(void) {
    enum { N = 12, LD = N };
    static double A[LD * N], b[N], u[N], v[N], x[N], Z[N * N], zero[N];
    absp_dstream *s = NULL;
    absp_int removed = 7, rank = 0;
    int i, j, k = 0, step, ok, added;
    double worst = 0, largest = 0;
    ok = absp_dstream_create(ABSP_STREAM_EDITABLE, N, -1, -1, &s) == 0;
    for (step = 0; ok && step < 3000; ++step) {
        const double choice = rnd();
        if (k < 4 || (k < N - 2 && choice < -0.4)) {                 /* add */
            for (j = 0; j < N; ++j) A[k + j * LD] = v[j] = rnd();
            b[k] = rnd();
            ok = absp_dstream_add(s, v, 1, b[k], &added) == 0 && added == 1;
            ++k;
        } else if (choice < 0) {                                     /* remove */
            const int r = (int)(seed % (uint32_t)k);
            ok = absp_dstream_remove(s, r) == 0;
            for (i = r; i + 1 < k; ++i)
                for (b[i] = b[i + 1], j = 0; j < N; ++j) A[i + j * LD] = A[i + 1 + j * LD];
            --k;
        } else {                                                     /* A <- A + u v', shrunk now and then */
            const double size = choice < 0.5 ? 0.5 : 0;
            for (i = 0; i < k; ++i) u[i] = size * rnd() + (size == 0 && i == 0);
            for (j = 0; j < N; ++j) v[j] = size == 0 ? rnd() - A[0 + j * LD] : rnd();   /* size 0: replace row 0 */
            ok = absp_dstream_rank_one(s, u, v, &removed) == 0 && removed == -1;
            for (i = 0; i < k; ++i)
                for (j = 0; j < N; ++j) A[i + j * LD] += u[i] * v[j];
        }
        ok = ok && absp_dstream_solution(s, x, &rank) == 0 && rank == k;
        worst = fmax(worst, residual(k, N, 1, A, LD, x, N, b, LD, 0) / (1 + sqrt(norm2(x, N))));
        largest = fmax(largest, sqrt(norm2(x, N)));
    }
    printf("      3000 changes: residual %.1e, largest |x| %.1e\n", worst, largest);
    check(ok && worst < 1e-8, "editable stream: long random sequence");
    absp_dstream_nullspace(s, Z, N);
    check(residual(k, N, N - k, A, LD, Z, N, zero, 0, 0) < 1e-7, "  null space");
    fill(b, k);
    check(absp_dstream_set_rhs(s, b) == 0 && absp_dstream_solution(s, x, NULL) == 0 &&
          residual(k, N, 1, A, LD, x, N, b, LD, 0) < 1e-8, "  new right-hand sides");
    check(absp_dstream_remove(s, k) == -2 && absp_dstream_remove(s, -1) == -2 && absp_dstream_rank_one(s, NULL, v, NULL) == -2 &&
          absp_dstream_set_rhs(s, NULL) == -2 && absp_dstream_remove(NULL, 0) == -1, "  invalid arguments");
    absp_dstream_free(s);
}

static void test_editable_small(void) {
    /* x = 1, y = 2.  Row 2 becomes (1,0): the equation x = 2 contradicts x = 1, x = 1 repeats it. */
    const double e1[] = {1, 0}, e2[] = {0, 1}, v[] = {1, -1}, same[] = {1, 1};
    double x[2];
    absp_int removed = 7, rank = 0;
    absp_dstream *s = NULL, *plain = NULL;
    absp_dstream_create(ABSP_STREAM_EDITABLE, 2, -1, -1, &s);
    check(absp_dstream_rank_one(s, NULL, v, &removed) == 0 && removed == -1 && absp_dstream_set_rhs(s, NULL) == 0,
          "editable stream: no equations");
    absp_dstream_add(s, e1, 1, 1, NULL), absp_dstream_add(s, e2, 1, 2, NULL);
    check(absp_dstream_rank_one(s, e2, v, &removed) == ABSP_INCOMPATIBLE && removed == -1 &&
          absp_dstream_solution(s, x, &rank) == 0 && rank == 2 && x[0] == 1 && x[1] == 2, "  contradiction: nothing changed");
    absp_dstream_set_rhs(s, same);
    check(absp_dstream_rank_one(s, e2, v, &removed) == 0 && (removed == 0 || removed == 1) &&
          absp_dstream_solution(s, x, &rank) == 0 && rank == 1 && x[0] == 1 && x[1] == 0, "  one equation repeats another: removed");
    absp_dstream_free(s);
    absp_dstream_create(ABSP_STREAM_BASIC, 2, -1, -1, &plain);
    absp_dstream_add(plain, e1, 1, 1, NULL);
    check(absp_dstream_remove(plain, 0) == -1 && strstr(absp_last_error(), "EDITABLE") != NULL &&
          absp_dstream_rank_one(plain, e1, e1, NULL) == -1 && absp_dstream_set_rhs(plain, e1) == -1, "  refused for the other kinds");
    absp_dstream_free(plain);
}

static void test_integers(int reduction) {
    /* 6x + 10y + 15z = 1 and x + y + z = 1 */
    enum { M = 2, N = 3, LDA = 4 };
    const int64_t A[] = {6, 1, 99, 99, 10, 1, 99, 99, 15, 1, 99, 99}, b[] = {1, 1};
    const int64_t even[] = {2, 4}, odd[] = {3}, twice[] = {1, 2, 1, 2}, wrong[] = {1, 3};
    int64_t x[N], z[N], L[M * M], U[N * N], *huge;
    absp_integers *X = NULL, *Z = NULL, *H = NULL, *V = NULL;
    absp_int rank = 0, rows = 0, columns = 0, where = 7, pivots[M], length = 0;
    int i, j, t, st, ok;
    char text[64], name[60];
    sprintf(name, "isolve, reduction %d", reduction);
    st = absp_isolve(M, N, A, LDA, b, reduction, &X, &Z, &rank, &where);
    ok = st == 0 && rank == 2 && where == -1 && absp_integers_size(Z, &rows, &columns) == 0 && rows == N && columns == 1 &&
         absp_integers_get(X, x, N) == 0 && absp_integers_get(Z, z, N) == 0;
    ok = ok && 6 * x[0] + 10 * x[1] + 15 * x[2] == 1 && x[0] + x[1] + x[2] == 1;
    /* the null space is generated by the cross product (-5, 9, -4), whose entries have no common factor */
    check(ok && llabs(z[0]) == 5 && llabs(z[1]) == 9 && llabs(z[2]) == 4 && z[0] + z[1] + z[2] == 0, name);
    sprintf(name, "%lld", (long long)z[1]);
    check(absp_integers_text(Z, 1, 0, NULL, 0, &length) == 0 && length == (absp_int)strlen(name) &&
          absp_integers_text(Z, 1, 0, text, length + 1, NULL) == 0 && strcmp(text, name) == 0 &&
          absp_integers_text(Z, 1, 0, text, length, NULL) == -5 && absp_integers_text(Z, 1, 1, text, 9, NULL) == -3, "  entry as text");
    absp_integers_free(X), absp_integers_free(Z);

    st = absp_isolve(1, 2, even, 1, odd, reduction, &X, &Z, NULL, &where);         /* 2x + 4y = 3 */
    check(st == ABSP_NO_INTEGER_SOLUTION && where == 0 && X == NULL && Z == NULL, "  no integer solution");
    st = absp_isolve(2, 2, twice, 2, wrong, reduction, &X, NULL, NULL, &where);    /* x + y = 1, 2x + 2y = 3 */
    check(st == ABSP_INCOMPATIBLE && where == 1 && strstr(absp_last_error(), "row 1") != NULL, "  contradiction");

    st = absp_ihermite(M, N, A, LDA, reduction, &H, &V, &rank, pivots);
    ok = st == 0 && rank == 2 && pivots[0] == 0 && pivots[1] == 1 && absp_integers_get(H, L, M) == 0 && absp_integers_get(V, U, N) == 0;
    for (i = 0; i < M && ok; ++i)
        for (j = 0; j < N; ++j) {
            int64_t sum = j < 2 ? -L[i + j * M] : 0;                                  /* A U - [L 0] */
            for (t = 0; t < N; ++t) sum += A[i + t * LDA] * U[t + j * N];
            ok = ok && sum == 0;
        }
    check(ok && L[2] == 0 && L[0] > 0 && L[3] > 0 && L[1] >= 0 && L[1] < L[3] && L[0] * L[3] == 1, "  Hermite form");
    absp_integers_free(H), absp_integers_free(V);

    /* a diagonal matrix with 7 along the diagonal and ones below it: the determinant 7^40 has 34 digits */
    huge = calloc(40 * 40, sizeof *huge);
    for (j = 0; j < 40; ++j)
        for (i = j; i < 40; ++i) huge[i + j * 40] = i == j ? 7 : 1;
    for (j = 0; j < 40; ++j) huge[0 + j * 40] = 1;           /* and the first row full: no longer triangular */
    st = absp_ihermite(40, 40, huge, 40, reduction, &H, NULL, &rank, NULL);
    check(st == 0 && rank == 40, "  Hermite form 40 x 40");
    huge[0] = 42;
    check(absp_integers_get(H, huge, 40) == ABSP_TOO_LARGE && huge[0] == 42 &&
          absp_integers_text(H, 39, 39, NULL, 0, &length) == 0 && length > 19, "  numbers beyond 64 bits");
    absp_integers_free(H);
    free(huge);
}

static void test_integers_arguments(void) {
    const int64_t A[] = {1, 2}, extreme[] = {INT64_MIN, 1};
    int64_t x[2] = {0, 0};
    absp_integers *X = NULL, *Z = (absp_integers *)&X;       /* any address: it must stay as it is */
    absp_int rows = -1, columns = -1;
    check(absp_isolve(-1, 2, A, 1, A, 0, &X, &Z, NULL, NULL) == -1 && absp_isolve(1, 2, NULL, 1, A, 0, &X, &Z, NULL, NULL) == -3 &&
          absp_isolve(1, 2, A, 0, A, 0, &X, &Z, NULL, NULL) == -4 && absp_isolve(1, 2, A, 1, NULL, 0, &X, &Z, NULL, NULL) == -5 &&
          absp_isolve(1, 2, A, 1, A, 9, &X, &Z, NULL, NULL) == -6 && absp_ihermite(1, 2, A, 1, 9, &X, &Z, NULL, NULL) == -5 &&
          X == NULL && Z == (absp_integers *)&X, "integers: invalid arguments, outputs not touched");
    check(absp_integers_get(NULL, x, 1) == -1 && absp_integers_size(NULL, NULL, NULL) == -1, "  NULL objects");
    absp_integers_free(NULL);
    /* the most negative number has no 64-bit opposite: a trap for the change of sign */
    check(absp_isolve(1, 2, extreme, 1, extreme, 0, &X, NULL, NULL, NULL) == 0 && absp_integers_get(X, x, 2) == 0 &&
          ((x[0] == 1 && x[1] == 0) || (x[0] == 0 && x[1] == INT64_MIN)), "  the most negative 64-bit number");
    absp_integers_free(X);
    check(absp_isolve(0, 2, NULL, 1, NULL, 0, NULL, &Z, NULL, NULL) == 0 && absp_integers_size(Z, &rows, &columns) == 0 &&
          rows == 2 && columns == 2, "  no equations: every integer vector");
    absp_integers_free(Z);
}

static void test_integer_inequalities(void) {
    /* 6x + 10y + 15z <= 7,  x + 3z <= 4: every solution is X_k - M eta + N q */
    enum { M = 2, N = 3, LDA = 3 };
    const int64_t A[] = {6, 1, 99, 10, 0, 99, 15, 3, 99}, b[] = {7, 4}, c[] = {-7, -10, -18}, free_c[] = {1, 0, 0};
    const int64_t two[] = {2, 0, 0, 2}, odd[] = {3, 5}, minus[] = {-1, -1}, same[] = {1, 2, 2, 4}, big[] = {1000003, 0, 1, 999983};
    int64_t x[64], S[M * N], Z[N], v, w, r[N];
    absp_integers *X = NULL, *T = NULL, *K = NULL, *V = NULL, *R = NULL, *B = NULL;
    absp_int rows = 0, points = 0;
    int i, j, k, ok, complete = -1, st = absp_iinequalities(M, N, A, LDA, b, 0, 20, &X, &T, &K, &complete);
    ok = st == 0 && complete == 1 && absp_integers_size(X, &rows, &points) == 0 && rows == N && points >= 1 && points <= 20 &&
         absp_integers_get(X, x, N) == 0 && absp_integers_get(T, S, N) == 0 && absp_integers_get(K, Z, N) == 0;
    for (i = 0; i < M && ok; ++i) {
        int64_t s = 0;
        for (j = 0; j < N; ++j) s += A[i + j * LDA] * Z[j];
        ok = ok && s == 0;
        for (k = 0; k < points; ++k) {
            for (s = 0, j = 0; j < N; ++j) s += A[i + j * LDA] * x[j + k * N];
            ok = ok && s <= b[i];
        }
        for (k = 0; k < M; ++k) {
            for (s = 0, j = 0; j < N; ++j) s += A[i + j * LDA] * S[j + k * N];
            ok = ok && (i == k ? s > 0 : s == 0);
        }
    }
    check(ok, "integer inequalities");
    absp_integers_free(X), absp_integers_free(T), absp_integers_free(K);
    /* a diagonal matrix: the cell is made of one point; for "big" it has 1000003 points and one is given */
    st = absp_iinequalities(2, 2, two, 2, b, 0, 1, &X, NULL, NULL, &complete);
    ok = st == 0 && complete == 1 && absp_integers_size(X, &rows, &points) == 0 && rows == 2 && points == 1;
    absp_integers_free(X);
    st = absp_iinequalities(2, 2, big, 2, b, 0, 1000, &X, NULL, NULL, &complete);
    ok = ok && st == 0 && complete == 0 && absp_integers_size(X, &rows, &points) == 0 && rows == 2 && points == 1;
    check(ok, "  one point in the cell, too many points in the cell");
    absp_integers_free(X);
    X = T = (absp_integers *)&st;
    check(absp_iinequalities(2, 2, same, 2, b, 0, 1, &X, NULL, NULL, &complete) == ABSP_DEPENDENT_ROWS && X == NULL && complete == 0 &&
          absp_iinequalities(3, 1, A, 3, A, 0, 1, NULL, &T, NULL, NULL) == ABSP_DEPENDENT_ROWS && T == NULL, "  dependent rows");
    check(absp_iinequalities(2, 2, same, 2, NULL, 0, 1, &X, NULL, NULL, NULL) == -5 &&
          absp_iinequalities(2, 2, same, 2, b, 5, 1, &X, NULL, NULL, NULL) == -6 &&
          absp_iinequalities(2, 2, same, 2, b, 0, 0, &X, NULL, NULL, NULL) == -7, "  invalid arguments");

    /* c = - row 0 - row 1: the smallest c'x is -11 if both can be equations */
    st = absp_ilp(M, N, c, A, LDA, b, 0, &X, &V, &R, &B);
    ok = st == 0 && absp_integers_get(X, x, N) == 0 && absp_integers_get(V, &v, 1) == 0 && absp_integers_get(B, &w, 1) == 0 && R == NULL;
    check(ok && -7 * x[0] - 10 * x[1] - 18 * x[2] == v && v == w && v == -11 && 6 * x[0] + 10 * x[1] + 15 * x[2] == 7 &&
          x[0] + 3 * x[2] == 4, "ilp: optimum");
    absp_integers_free(X), absp_integers_free(V), absp_integers_free(B);
    /* 2x <= 3, 2y <= 5, minimise -x - y: (1, 2), above the real bound -4 */
    st = absp_ilp(2, 2, minus, two, 2, odd, 0, &X, &V, NULL, &B);
    ok = st == 0 && absp_integers_get(X, x, 2) == 0 && absp_integers_get(V, &v, 1) == 0 && absp_integers_get(B, &w, 1) == 0;
    check(ok && x[0] == 1 && x[1] == 2 && v == -3 && w == -4, "  an optimum different from the bound");
    absp_integers_free(X), absp_integers_free(V), absp_integers_free(B);
    st = absp_ilp(M, N, free_c, A, LDA, b, 0, &X, NULL, &R, &B);
    ok = st == ABSP_UNBOUNDED && B == NULL && absp_integers_get(X, x, N) == 0 && absp_integers_get(R, r, N) == 0;
    check(ok && r[0] < 0 && 6 * r[0] + 10 * r[1] + 15 * r[2] <= 0 && r[0] + 3 * r[2] <= 0, "  unbounded, with a direction");
    absp_integers_free(X), absp_integers_free(R);
    X = V = R = B = (absp_integers *)&st;
    check(absp_ilp(2, 2, minus, same, 2, odd, 0, &X, &V, &R, &B) == ABSP_DEPENDENT_ROWS && !X && !V && !R && !B, "  dependent rows");
    /* minimise -(1 1) A x with det A about 10^12: with one step only the first point is known */
    {
        const int64_t cost[] = {-1000003, -999984};
        st = absp_ilp(2, 2, cost, big, 2, b, 1, &X, NULL, NULL, &B);
        ok = st == ABSP_NOT_CONVERGED && strstr(absp_last_error(), "max_steps") != NULL && absp_integers_get(X, x, 2) == 0;
        check(ok && big[0] * x[0] + big[2] * x[1] <= b[0] && big[3] * x[1] <= b[1], "  max_steps");
        absp_integers_free(X), absp_integers_free(B);
    }
    check(absp_ilp(1, 2, NULL, A, 1, b, 0, NULL, NULL, NULL, NULL) == -3 && absp_ilp(1, 2, c, NULL, 1, b, 0, NULL, NULL, NULL, NULL) == -4 &&
          absp_ilp(1, 2, c, A, 0, b, 0, NULL, NULL, NULL, NULL) == -5 && absp_ilp(1, 2, c, A, 1, NULL, 0, NULL, NULL, NULL, NULL) == -6 &&
          absp_ilp(1, 2, c, A, 1, b, 0, NULL, NULL, NULL, NULL) == ABSP_UNBOUNDED, "  invalid arguments, no outputs");
}

/* Largest |B d - y| for a sparse B. */
static double secant_error(int m, const absp_int *ptr, const absp_int *col, const double *val, const double *d, const double *y) {
    double worst = 0;
    int i;
    absp_int q;
    for (i = 0; i < m; ++i) {
        double s = -y[i];
        for (q = ptr[i]; q < ptr[i + 1]; ++q) s += val[q] * d[col[q]];
        if (!(fabs(s) <= worst)) worst = fabs(s);
    }
    return worst;
}

static void test_sparse_secant(void) {
    /* 3 x 3 tridiagonal; the columns of the second row are not in order, and one stored element is zero */
    const absp_int ptr[] = {0, 2, 5, 7}, col[] = {0, 1, 2, 1, 0, 1, 2}, twice[] = {0, 1, 1, 1, 0, 1, 2}, lower[] = {0, 2, 2, 1, 0, 1, 2};
    const double val[] = {1, 0, 2, 1, 0, 2, 1}, d[] = {1, 0, -2}, y[] = {1, 1, -1}, bad[] = {1, 5, 2, 1, 0, 2, 1};
    const int fixed[] = {0, 1, 0, 0, 1, 0, 0};
    const double step[] = {1, 1}, change[] = {1, -3};
    const absp_int ptr2[] = {0, 1, 2}, col2[] = {0, 1};
    double v[7], keep[7];
    absp_int failed = 7;
    int k, ok = 1;
    for (k = 0; k <= 3; ++k) {
        int st = absp_dsparse_secant(k, 3, 3, ptr, col, val, NULL, d, y, v, &failed);
        ok = ok && st == 0 && failed == -1 && secant_error(3, ptr, col, v, d, y) < 1e-14;
        if (k != ABSP_SECANT_GENERAL) ok = ok && v[1] == v[4] && v[2] == v[5];
    }
    check(ok, "sparse secant: four methods, d with a zero");
    check(absp_dsparse_secant(ABSP_SECANT_EXPLICIT, 3, 3, ptr, col, val, fixed, d, y, v, &failed) == 0 && v[1] == 0 && v[4] == 0 &&
          secant_error(3, ptr, col, v, d, y) < 1e-14, "  prescribed elements");
    memcpy(keep, val, sizeof keep);
    check(absp_dsparse_secant(ABSP_SECANT_LEAST_CHANGE, 3, 3, ptr, col, keep, NULL, d, y, keep, NULL) == 0 &&
          secant_error(3, ptr, col, keep, d, y) < 1e-14, "  in place");
    v[0] = v[1] = 1;
    check(absp_dsparse_secant(ABSP_SECANT_GENERAL, 2, 2, ptr2, col2, v, NULL, d, change, v, &failed) == ABSP_INCOMPATIBLE &&
          failed == 1 && v[0] == 1, "  impossible row");
    v[0] = v[1] = 1;
    check(absp_dsparse_secant(ABSP_SECANT_DEFINITE, 2, 2, ptr2, col2, v, NULL, step, change, v, &failed) ==
          ABSP_NOT_POSITIVE_DEFINITE && v[0] == 1 && v[1] == -3, "  no definite matrix");
    check(absp_dsparse_secant(9, 3, 3, ptr, col, val, NULL, d, y, v, NULL) == -1 &&
          absp_dsparse_secant(0, 2, 3, ptr, col, val, NULL, d, y, v, NULL) == -3 &&
          absp_dsparse_secant(0, 3, 3, ptr, twice, val, NULL, d, y, v, NULL) == -5 &&
          absp_dsparse_secant(0, 3, 3, ptr, lower, val, NULL, d, y, v, NULL) == -5 &&
          absp_dsparse_secant(0, 3, 3, ptr, col, bad, NULL, d, y, v, NULL) == -6 &&
          absp_dsparse_secant(0, 3, 3, ptr, col, val, NULL, NULL, y, v, NULL) == -8 &&
          absp_dsparse_secant(0, 3, 3, ptr, col, val, NULL, d, y, NULL, NULL) == -10, "  invalid arguments");
}

/* f = sum (x_i^2 + x_{i+1}^2)^2 - 4 x_i + 3, Hessian tridiagonal; data: calls left before stopping. */
enum { ENGVAL = 200 };
static int engval(const double *x, double *f, double *g, void *data) {
    int i, *left = data;
    if ((*left)-- == 0) return 1;
    for (i = 0; i < ENGVAL; ++i) g[i] = 0;
    for (*f = 0, i = 0; i + 1 < ENGVAL; ++i) {
        const double t = x[i] * x[i] + x[i + 1] * x[i + 1];
        *f += t * t - 4 * x[i] + 3;
        g[i] += 4 * t * x[i] - 4;
        g[i + 1] += 4 * t * x[i + 1];
    }
    return 0;
}
static void test_sparse_minimize(void) {
    static absp_int ptr[ENGVAL + 1], col[2 * ENGVAL];
    static double x0[ENGVAL], x[ENGVAL], g[ENGVAL];
    const int methods[] = {ABSP_SECANT_EXPLICIT, ABSP_SECANT_LEAST_CHANGE, ABSP_HESSIAN_DIFFERENCES};
    double value, first = 0;
    absp_int iterations, evaluations, q = 0;
    int i, k, left;
    for (i = 0; i < ENGVAL; ++i) {                  /* the diagonal is not given */
        if (i > 0) col[q++] = i - 1;
        if (i + 1 < ENGVAL) col[q++] = i + 1;
        ptr[i + 1] = q;
        x0[i] = 2;
    }
    for (k = 0; k < 3; ++k) {
        double worst = 0;
        char name[60];
        int st;
        left = -1;
        st = absp_dsparse_minimize(methods[k], ENGVAL, ptr, col, engval, &left, x0, 0, 0, x, &value, g, &iterations, &evaluations);
        for (i = 0; i < ENGVAL; ++i) worst = fabs(g[i]) > worst ? fabs(g[i]) : worst;
        if (k == 0) first = value;
        sprintf(name, "sparse minimize, method %d: %d evaluations", methods[k], (int)evaluations);
        check(st == 0 && worst < 1e-3 && fabs(value - first) < 1e-6 * first && evaluations == -1 - left && evaluations < 200, name);
    }
    left = 5, x[0] = 77;
    check(absp_dsparse_minimize(0, ENGVAL, ptr, col, engval, &left, x0, 0, 0, x, NULL, NULL, NULL, NULL) == ABSP_STOPPED && x[0] == 77,
          "  the callback stops");
    left = -1;
    check(absp_dsparse_minimize(0, ENGVAL, ptr, col, engval, &left, x0, 0, 2, x, NULL, NULL, NULL, NULL) == ABSP_NOT_CONVERGED, "  max_iter");
    check(absp_dsparse_minimize(ABSP_SECANT_GENERAL, ENGVAL, ptr, col, engval, &left, x0, 0, 0, x, NULL, NULL, NULL, NULL) == -1 &&
          absp_dsparse_minimize(0, ENGVAL, ptr, col, NULL, &left, x0, 0, 0, x, NULL, NULL, NULL, NULL) == -5 &&
          absp_dsparse_minimize(0, ENGVAL, ptr, col, engval, &left, NULL, 0, 0, x, NULL, NULL, NULL, NULL) == -7, "  invalid arguments");
}

static void test_stochastic(void) {
    /* x + y = b with b ~ N(2, 4): the minimum-variance solution is (b/2, b/2). */
    const double A[2] = {1, 1}, mean = 2, var = 4, prior[4] = {1, 0, 0, 3};
    double x[2], C[4], G[2];
    absp_int rank = -1;
    check(absp_dstochastic(ABSP_STOCH_MIN_VARIANCE, 1, 2, A, 1, &mean, &var, 1, NULL, NULL, 1, -1, -1, -1,
                           x, C, 2, G, 2, &rank) == ABSP_OK && rank == 1, "stochastic: status and rank");
    check(fabs(x[0] - 1) + fabs(x[1] - 1) + fabs(G[0] - 0.5) + fabs(G[1] - 0.5) + fabs(C[0] - 1) + fabs(C[1] - 1) < 1e-12,
          "stochastic: mean, covariance and G");
    /* Prior N(0, diag(1, 3)) conditioned on x + y = 2: mean (0.5, 1.5), variance 0.75. */
    check(absp_dstochastic(ABSP_STOCH_CONDITIONAL, 1, 2, A, 1, &mean, NULL, 1, NULL, prior, 2, -1, -1, -1,
                           x, C, 2, NULL, 1, NULL) == ABSP_OK && fabs(x[0] - 0.5) + fabs(x[1] - 1.5) < 1e-12 &&
          fabs(C[0] - 0.75) + fabs(C[1] + 0.75) + fabs(C[3] - 0.75) < 1e-12, "stochastic: conditional law");
    {
        const double A2[4] = {1, 1, 1, 1}, m2[2] = {2, 2}, S2[4] = {1, 0, 0, 1};
        check(absp_dstochastic(0, 2, 2, A2, 2, m2, S2, 2, NULL, NULL, 1, -1, -1, -1, x, NULL, 1, NULL, 1, NULL) ==
                  ABSP_INCOMPATIBLE && x[0] != x[0], "stochastic: dependent rows, independent right-hand sides");
        check(absp_dstochastic(0, 2, 2, A2, 2, m2, NULL, 1, NULL, NULL, 1, -1, -1, -1, x, NULL, 1, NULL, 1, &rank) ==
                  ABSP_OK && rank == 1, "stochastic: constant redundant equation");
    }
    check(absp_dstochastic(1, 1, 2, A, 1, &mean, NULL, 1, NULL, NULL, 1, -1, -1, -1, x, NULL, 1, NULL, 1, NULL) == -10,
          "stochastic: prior required");
    check(absp_dstochastic(2, 1, 2, A, 1, &mean, NULL, 1, NULL, NULL, 1, -1, -1, -1, x, NULL, 1, NULL, 1, NULL) == -1,
          "stochastic: unknown kind");
}

/* ---- sparse matrices and iterative methods ------------------------------------------------------- */

/* The matrix of -u'' + c u' on n points: tridiagonal, symmetric if skew = 0.  Rows by rows (CSR). */
typedef struct { absp_int n, row_ptr[401], col[1200]; double val[1200]; int calls, transposed, limit; } sparse;
static void tridiagonal(sparse *A, int n, double skew) {
    int i, q = 0;
    A->n = n; A->calls = A->transposed = 0; A->limit = -1;
    for (i = 0; i < n; ++i) {
        A->row_ptr[i] = q;
        if (i > 0) A->col[q] = i - 1, A->val[q++] = -1 - skew;
        A->col[q] = i; A->val[q++] = 2.5;
        if (i + 1 < n) A->col[q] = i + 1, A->val[q++] = -1 + skew;
    }
    A->row_ptr[n] = q;
}
static int product(int transposed, const double *x, double *y, void *data) {
    sparse *A = data;
    absp_int i, q;
    if (A->calls++ == A->limit) return 1;
    A->transposed += transposed;
    for (i = 0; i < A->n; ++i) y[i] = 0;
    for (i = 0; i < A->n; ++i)
        for (q = A->row_ptr[i]; q < A->row_ptr[i + 1]; ++q) {
            if (transposed) y[A->col[q]] += A->val[q] * x[i];
            else y[i] += A->val[q] * x[A->col[q]];
        }
    return 0;
}
static const absp_int zero_rows[] = {0};
static double distance(const double *x, const double *y, int n) {
    double worst = 0;
    int i;
    for (i = 0; i < n; ++i) if (!(fabs(x[i] - y[i]) <= worst)) worst = fabs(x[i] - y[i]);
    return worst;
}

static void test_sparse(void) {
    static sparse A;
    double x0[400], b[400], x[400];
    absp_int rank = -1, entries = -1;
    int pivoting;
    tridiagonal(&A, 400, 0.3);
    fill(x0, 400);
    product(0, x0, b, &A);
    for (pivoting = 0; pivoting < 2; ++pivoting)
        check(absp_dsparse_solve(400, 400, A.row_ptr, A.col, A.val, b, pivoting, -1, -1, x, &rank, &entries) == 0 &&
              rank == 400 && distance(x, x0, 400) < 1e-9 && entries > 0 && entries < 4000, "sparse solve, tridiagonal");
    {
        /* [1 1 0; 0 0 2; 1 1 2], columns not in order and an entry given in two parts: rank 2. */
        const absp_int r[] = {0, 3, 4, 7}, c[] = {1, 0, 1, 2, 2, 0, 1};
        const double v[] = {0.5, 1, 0.5, 2, 2, 1, 1}, good[] = {3, 4, 7}, bad[] = {3, 4, 8};
        check(absp_dsparse_solve(3, 3, r, c, v, good, 0, -1, -1, x, &rank, NULL) == 0 && rank == 2 &&
              fabs(x[0] + x[1] - 3) + fabs(x[2] - 2) < 1e-14, "sparse solve, redundant equation and repeated entries");
        check(absp_dsparse_solve(3, 3, r, c, v, bad, 0, -1, -1, x, &rank, NULL) == ABSP_INCOMPATIBLE && x[0] != x[0],
              "sparse solve, incompatible");
        check(absp_dsparse_solve(3, 1, r, c, v, good, 0, -1, -1, x, NULL, NULL) == -4, "sparse: column out of range");
        check(absp_dsparse_solve(3, 3, r, c, v, good, 2, -1, -1, x, NULL, NULL) == -7, "sparse: unknown pivoting");
        check(absp_dsparse_solve(3, 3, NULL, c, v, good, 0, -1, -1, x, NULL, NULL) == -3, "sparse: no row_ptr");
        check(absp_dsparse_solve(3, 3, c, c, v, good, 0, -1, -1, x, NULL, NULL) == -3, "sparse: wrong row_ptr");
    }
    {
        const absp_int none[] = {0, 0};
        const double zero = 0;
        check(absp_dsparse_solve(1, 2, none, NULL, NULL, &zero, 0, -1, -1, x, &rank, NULL) == 0 && rank == 0 && x[0] == 0,
              "sparse solve, zero matrix");
    }
}

/* A cyclic matrix: 2.5 on the diagonal, -1 beside it and in the two corners.  As a band with a border of one row and one column. */
static int cyclic_row(absp_int i, double *a, void *data) {
    const absp_int n = *(absp_int *)data;
    if (n < 0) return 1;
    a[i] = 2.5;
    a[(i + 1) % n] = -1;
    a[(i + n - 1) % n] = -1;
    return 0;
}
static int nan_row(absp_int i, double *a, void *data) {
    (void)data;
    a[0] = i == 1 ? sqrt(-1.0) : 1;
    return 0;
}
static void test_banded(void) {
    enum { n = 50 };
    double ab[4 * (n - 1)], last_col[n], last_row[2 * n], x0[n], b[n], x[n], y[n];
    absp_int rank = -1, size = n, stop = -1;
    int i;
    fill(x0, n);
    for (i = 0; i < n; ++i) b[i] = 2.5 * x0[i] - x0[(i + 1) % n] - x0[(i + n - 1) % n];
    for (i = 0; i < 4 * (n - 1); ++i) ab[i] = sqrt(-1.0);             /* the places out of the matrix are not read */
    for (i = 0; i < n - 1; ++i) {
        ab[4 * i + 1] = 2.5;
        if (i > 0) ab[4 * i] = -1;
        if (i < n - 2) ab[4 * i + 2] = -1;
        last_col[i] = i == 0 || i == n - 2 ? -1 : 0;
    }
    for (i = 0; i < n; ++i) last_row[2 * i] = i == n - 1 ? 2.5 : i == 0 || i == n - 2 ? -1 : 0;
    check(absp_dbanded_solve(n, n, 1, 1, 1, 1, ab, 4, last_col, n, last_row, 2, b, -1, -1, x, &rank) == 0 && rank == n &&
          distance(x, x0, n) < 1e-13, "banded: cyclic system");
    check(absp_dbanded_rows(n, n, 1, 1, 1, 1, cyclic_row, &size, b, -1, -1, y, &rank) == 0 && rank == n && distance(x, y, n) == 0,
          "banded: the same, one row at a time");
    check(absp_dbanded_rows(n, n, n, n, 0, 0, cyclic_row, &size, b, -1, -1, y, NULL) == 0 && distance(x0, y, n) < 1e-13,
          "banded: kl and ku as large as the matrix");
    y[0] = 77;
    check(absp_dbanded_rows(n, n, 1, 1, 1, 1, cyclic_row, &stop, b, -1, -1, y, NULL) == ABSP_STOPPED && y[0] == 77, "banded: stopped");
    check(absp_dbanded_rows(n, n, 1, 1, 0, 0, nan_row, NULL, b, -1, -1, y, NULL) == ABSP_NOT_CONVERGED && y[0] != y[0], "banded: NaN in a row");
    {
        /* [1 1; 1 1]: redundant or contradictory. */
        const double one[] = {0, 1, 1, 1, 1, 0}, good[] = {2, 2}, bad[] = {2, 3};
        check(absp_dbanded_solve(2, 2, 1, 1, 0, 0, one, 3, NULL, 2, NULL, 1, good, -1, -1, x, &rank) == 0 && rank == 1 && x[0] + x[1] == 2,
              "banded: redundant equation");
        check(absp_dbanded_solve(2, 2, 1, 1, 0, 0, one, 3, NULL, 2, NULL, 1, bad, -1, -1, x, &rank) == ABSP_INCOMPATIBLE && x[0] != x[0],
              "banded: incompatible");
    }
    {
        /* Two equations that hold only up to the overflow of the elimination: never a wrong answer declared right. */
        const double wide[] = {0, 1e-300, 1e300, 1e300, 1e300, 0}, rhs[] = {1e300, 1};
        const int status = absp_dbanded_solve(2, 2, 1, 1, 0, 0, wide, 3, NULL, 2, NULL, 1, rhs, -1, -1, x, NULL);
        check(status >= 0, "banded: very different sizes");
    }
    check(absp_dbanded_solve(0, 0, 0, 0, 0, 0, NULL, 1, NULL, 1, NULL, 1, NULL, -1, -1, NULL, &rank) == 0 && rank == 0, "banded: empty");
    check(absp_dbanded_solve(n, n, 1, 1, 1, 1, ab, 2, last_col, n, last_row, 2, b, -1, -1, x, NULL) == -8 &&
          absp_dbanded_solve(n, n, 1, 1, 1, 1, NULL, 4, last_col, n, last_row, 2, b, -1, -1, x, NULL) == -7 &&
          absp_dbanded_solve(n, n, 1, 1, 1, 1, ab, 4, NULL, n, last_row, 2, b, -1, -1, x, NULL) == -9 &&
          absp_dbanded_solve(n, n, 1, 1, 1, 1, ab, 4, last_col, 3, last_row, 2, b, -1, -1, x, NULL) == -10 &&
          absp_dbanded_solve(n, n, 1, 1, 1, 1, ab, 4, last_col, n, NULL, 2, b, -1, -1, x, NULL) == -11 &&
          absp_dbanded_solve(n, n, 1, 1, 1, 1, ab, 4, last_col, n, last_row, 0, b, -1, -1, x, NULL) == -12 &&
          absp_dbanded_solve(n, n, 1, 1, n + 1, 1, ab, 4, last_col, n, last_row, 2, b, -1, -1, x, NULL) == -5 &&
          absp_dbanded_solve(n, n, -1, 1, 1, 1, ab, 4, last_col, n, last_row, 2, b, -1, -1, x, NULL) == -3 &&
          absp_dbanded_rows(n, n, 1, 1, 1, 1, NULL, NULL, b, -1, -1, x, NULL) == -7 &&
          absp_dbanded_rows(n, n, 1, 1, 1, 1, cyclic_row, &size, NULL, -1, -1, x, NULL) == -9, "banded: invalid arguments");
}

static void test_sparse_direct(void) {
    /* Rows x1, x2, x1 + x2, 0 of three unknowns (the third does not appear).  Least squares for b = (1, 2, 6, 5): x = (2, 3, 0). */
    const absp_int r[] = {0, 1, 2, 4, 4}, c[] = {0, 1, 0, 1};
    const double v[] = {1, 1, 1, 1}, b[] = {1, 2, 6, 5}, good[] = {1, 2, 3, 0}, nan = sqrt(-1.0);
    double x[4], residual = -1;
    absp_int rank = -1;
    check(absp_dsparse_lstsq(4, 3, r, c, v, b, -1, x, &residual, &rank) == 0 && rank == 2 && fabs(x[0] - 2) + fabs(x[1] - 3) + fabs(x[2]) < 1e-14 &&
          fabs(residual - sqrt(28.0)) < 1e-14, "sparse least squares, direct");
    check(absp_dsparse_minnorm(4, 3, r, c, v, good, -1, -1, x, &residual, &rank) == 0 && rank == 2 &&
          fabs(x[0] - 1) + fabs(x[1] - 2) + fabs(x[2]) < 1e-14 && residual < 1e-14, "sparse minimum norm, redundant equation");
    check(absp_dsparse_minnorm(4, 3, r, c, v, b, -1, -1, x, NULL, NULL) == ABSP_INCOMPATIBLE && x[0] != x[0], "sparse minimum norm, incompatible");
    {
        /* x1 + x2 = 2, x2 + x3 = 2 and minimum norm: (2, 4, 2) / 3. */
        const absp_int r2[] = {0, 2, 4}, c2[] = {0, 1, 1, 2};
        const double b2[] = {2, 2}, huge[] = {1e308, 1e308, 1e308, 1e308};
        check(absp_dsparse_minnorm(2, 3, r2, c2, v, b2, -1, -1, x, NULL, NULL) == 0 &&
              fabs(3 * x[0] - 2) + fabs(3 * x[1] - 4) + fabs(3 * x[2] - 2) < 1e-14, "sparse minimum norm");
        check(absp_dsparse_minnorm(2, 3, r2, c2, huge, b2, -1, -1, x, NULL, NULL) >= 0, "sparse minimum norm, near the overflow");
    }
    check(absp_dsparse_lstsq(4, 3, r, c, v, NULL, -1, x, NULL, NULL) == -6 && absp_dsparse_lstsq(4, 1, r, c, v, b, -1, x, NULL, NULL) == -4 &&
          absp_dsparse_lstsq(4, 3, r, c, v, b, nan, x, NULL, NULL) == -7 && absp_dsparse_lstsq(4, 3, r, c, v, b, -1, NULL, NULL, NULL) == -8 &&
          absp_dsparse_minnorm(4, 3, r, c, v, b, -1, nan, x, NULL, NULL) == -8 &&
          absp_dsparse_minnorm(4, 3, r, c, v, b, -1, -1, NULL, NULL, NULL) == -9, "sparse direct: invalid arguments");
    check(absp_dsparse_lstsq(0, 0, zero_rows, NULL, NULL, NULL, -1, NULL, NULL, &rank) == 0 && rank == 0, "sparse direct: empty");
}

static void test_krylov(void) {
    static sparse S, U, K;
    double x0[60], b[60], x[60], y[60], history[201], residual;
    absp_int iterations;
    int method, restart;
    tridiagonal(&S, 60, 0);
    tridiagonal(&U, 60, 0.4);
    tridiagonal(&K, 60, 0);                    /* symmetric indefinite: the signs of the diagonal alternate */
    { absp_int i, k; for (i = 1; i < 60; i += 2) for (k = K.row_ptr[i]; k < K.row_ptr[i + 1]; ++k) if (K.col[k] == i) K.val[k] = -K.val[k]; }
    fill(x0, 60);
    for (method = ABSP_CG; method <= ABSP_BICG; ++method)
        for (restart = 0; restart <= 20; restart += 20) {
            sparse *A = method == ABSP_CG || method == ABSP_ABS_CG ? &S : method == ABSP_FRIDMAN ? &K : &U;
            char text[80];
            int forward = method == ABSP_CG || method == ABSP_ABS_CG || method == ABSP_GMRES || method == ABSP_FRIDMAN;
            product(0, x0, b, A);
            sprintf(text, "krylov, method %d, restart %d", method, restart);
            check(absp_dsparse_krylov(method, 60, 60, A->row_ptr, A->col, A->val, b, 1e-12, 200, restart, x, &iterations,
                                      &residual, history) == 0 && distance(x, x0, 60) < 1e-10 && residual <= 1e-11 &&
                  iterations > 0 && iterations <= 200 && history[0] == 1 && history[iterations] <= 1e-11, text);
            A->transposed = 0;
            check(absp_dkrylov(method, 60, 60, product, A, b, 1e-12, 200, restart, y, NULL, NULL, NULL) == 0 &&
                  distance(x, y, 60) < 1e-11 && (A->transposed == 0) == forward, "  the same through a callback");
        }
    U.calls = 0; U.limit = 5;
    check(absp_dkrylov(ABSP_GMRES, 60, 60, product, &U, b, 0, 0, 0, x, NULL, NULL, NULL) == ABSP_STOPPED && U.calls == 6,
          "krylov: the callback stops");
    check(absp_dsparse_krylov(ABSP_CG, 60, 60, S.row_ptr, S.col, S.val, b, 1e-12, 3, 0, x, &iterations, &residual, NULL) ==
              ABSP_NOT_CONVERGED && iterations == 3 && residual > 1e-12 && residual < 1, "krylov: max_iter");
    check(absp_dsparse_krylov(ABSP_CG, 60, 60, S.row_ptr, S.col, S.val, b, 0, 0, 0, x, NULL, NULL, history) == -9,
          "krylov: history needs max_iter");
    check(absp_dsparse_krylov(ABSP_CG, 59, 60, S.row_ptr, S.col, S.val, b, 0, 0, 0, x, NULL, NULL, NULL) == -3,
          "krylov: CG needs a square matrix");
    check(absp_dsparse_krylov(ABSP_FRIDMAN, 59, 60, S.row_ptr, S.col, S.val, b, 0, 0, 0, x, NULL, NULL, NULL) == -3 &&
          absp_dsparse_krylov(ABSP_BICG + 1, 60, 60, S.row_ptr, S.col, S.val, b, 0, 0, 0, x, NULL, NULL, NULL) == -1,
          "krylov: wrong arguments");
    {
        /* Least squares: x = 1, x = 2, 2 y = 2.  Minimum norm: x + y = 2. */
        const absp_int r[] = {0, 1, 2, 3}, c[] = {0, 0, 1}, r1[] = {0, 2}, c1[] = {0, 1}, r2[] = {0, 1, 2};
        const double v[] = {1, 1, 2}, d[] = {1, 2, 2}, one[] = {1, 1}, two = 2, zero[] = {0, 0, 0}, sign[] = {1, -1};
        check(absp_dsparse_krylov(ABSP_LSQR, 3, 2, r, c, v, d, 0, 0, 0, x, NULL, NULL, NULL) == 0 &&
              fabs(x[0] - 1.5) + fabs(x[1] - 1) < 1e-8, "krylov: least squares, LSQR");
        check(absp_dsparse_krylov(ABSP_ABS_LSQR, 3, 2, r, c, v, d, 0, 0, 0, x, NULL, NULL, NULL) == 0 &&
              fabs(x[0] - 1.5) + fabs(x[1] - 1) < 1e-8, "krylov: least squares, ABS");
        check(absp_dsparse_krylov(ABSP_CRAIG, 1, 2, r1, c1, one, &two, 0, 0, 0, x, NULL, NULL, NULL) == 0 &&
              fabs(x[0] - 1) + fabs(x[1] - 1) < 1e-8, "krylov: minimum norm, Craig");
        check(absp_dsparse_krylov(ABSP_CRAIG, 3, 2, r, c, v, d, 0, 0, 0, x, NULL, NULL, NULL) == ABSP_NOT_CONVERGED,
              "krylov: incompatible system, Craig");
        check(absp_dsparse_krylov(ABSP_LSQR, 3, 2, r, c, v, zero, 0, 0, 0, x, &iterations, &residual, NULL) == 0 &&
              x[0] == 0 && x[1] == 0 && residual == 0, "krylov: b = 0");
        check(absp_dsparse_krylov(ABSP_CG, 2, 2, r2, c1, sign, one, 0, 0, 0, x, NULL, NULL, NULL) ==
              ABSP_NOT_POSITIVE_DEFINITE, "krylov: indefinite matrix");
    }
    {
        /* Singular values from 1 to 1e-9: A = (I - 2 u u'/u'u) D (I - 2 v v'/v'v), all its elements stored. */
        enum { K = 60 };
        static double full[K * K], rhs[K], y[K];
        static absp_int start[K + 1], column[K * K];
        double u[K], w[K], uu = 0, ww = 0;
        int i, j, k;
        for (i = 0; i < K; ++i) u[i] = 1 + i % 3, w[i] = 1 + i % 5, uu += u[i] * u[i], ww += w[i] * w[i];
        for (i = 0; i < K; ++i) {
            start[i + 1] = (i + 1) * K;
            rhs[i] = 0;
            for (j = 0; j < K; ++j) {
                double s = 0;
                for (k = 0; k < K; ++k)
                    s += ((i == k) - 2 * u[i] * u[k] / uu) * pow(1e-9, k / (K - 1.0)) * ((k == j) - 2 * w[k] * w[j] / ww);
                column[i * K + j] = j;
                full[i * K + j] = s;
                rhs[i] += s * (1 + j % 2);
            }
        }
        check(absp_dsparse_krylov(ABSP_ABS_CRAIG, K, K, start, column, full, rhs, 1e-8, 0, 0, y, &iterations, &residual, NULL) == 0 &&
              residual <= 1e-7 && iterations < 2 * K, "krylov: ABS Craig, ill-conditioned matrix");
    }
}

static void test_sparse_kkt(void) {
    /* The point of the plane x + y + z = 3 nearest to (1, 2, 3), then the one nearest to 0. */
    const absp_int r[] = {0, 1, 2, 3}, c[] = {0, 1, 2}, rc[] = {0, 3, 6}, cc[] = {0, 1, 2, 0, 1, 2};
    const double I[] = {1, 1, 1}, J[] = {1, -1, -1}, g[] = {1, 2, 3}, zero[] = {0, 0, 0}, C[] = {1, 1, 1, 2, 2, 2};
    const double d[] = {3, 6}, wrong[] = {3, 7};
    double p[3], l[2];
    absp_int rank = -1;
    check(absp_dsparse_kkt(3, 2, r, c, I, g, rc, cc, C, d, 0, -1, 0, p, l, &rank, NULL) == 0 && rank == 1 &&
          fabs(p[0]) + fabs(p[1] - 1) + fabs(p[2] - 2) < 1e-12 && fabs(l[0] + 2 * l[1] - 1) < 1e-12, "sparse kkt");
    check(absp_dsparse_kkt(3, 1, r, c, I, zero, rc, cc, C, d, 0, -1, 0, p, NULL, NULL, NULL) == 0 &&
          fabs(p[0] - 1) + fabs(p[1] - 1) + fabs(p[2] - 1) < 1e-12, "sparse kkt, g = 0");
    check(absp_dsparse_kkt(3, 0, r, c, I, g, zero_rows, NULL, NULL, NULL, 0, -1, 0, p, NULL, NULL, NULL) == 0 &&
          distance(p, g, 3) < 1e-12, "sparse kkt without constraints");
    check(absp_dsparse_kkt(3, 2, r, c, I, g, rc, cc, C, wrong, 0, -1, 0, p, l, NULL, NULL) == ABSP_INCOMPATIBLE &&
          p[0] != p[0], "sparse kkt, incompatible");
    check(absp_dsparse_kkt(3, 1, r, c, J, g, rc, cc, C, d, 0, -1, 0, p, l, NULL, NULL) == ABSP_NOT_POSITIVE_DEFINITE,
          "sparse kkt, indefinite");
    {
        const absp_int ru[] = {0, 2, 3, 4}, cu[] = {0, 1, 1, 2};
        const double upper[] = {1, 1, 1, 1};
        check(absp_dsparse_kkt(3, 1, ru, cu, upper, g, rc, cc, C, d, 0, -1, 0, p, l, NULL, NULL) == -5,
              "sparse kkt: G must be symmetric");
    }
    {
        /* G tridiagonal (-1, 2.5, -1), sum of the unknowns 1, and g zero or a multiple of the constraint: its projection
         * is only rounding noise, and must not be the measure of the residual. */
        enum { N = 1000 };
        static absp_int row[N + 1], col[3 * N], one_row[] = {0, N}, all[N];
        static double val[3 * N], ones[N], gg[N], pp[N], Gp[N];
        const double one = 1;
        absp_int q = 0, i, j, iterations;
        int multiple;
        for (i = 0; i < N; ++i) {
            for (j = i > 0 ? i - 1 : 0; j < N && j <= i + 1; ++j) col[q] = j, val[q++] = i == j ? 2.5 : -1;
            row[i + 1] = q, all[i] = i, ones[i] = 1;
        }
        for (multiple = 0; multiple < 3; ++multiple) {
            double sum = 0, worst = 0, multiplier;
            int status;
            for (i = 0; i < N; ++i) gg[i] = 0.1 * multiple;
            status = absp_dsparse_kkt(N, 1, row, col, val, gg, one_row, all, ones, &one, 0, -1, 0, pp, &multiplier, NULL,
                                      &iterations);
            for (i = 0; i < N; ++i)
                for (sum += pp[i], Gp[i] = 0, q = row[i]; q < row[i + 1]; ++q) Gp[i] += val[q] * pp[col[q]];
            for (i = 0; i < N; ++i) worst = fmax(worst, fabs(Gp[i] + multiplier - gg[i]));
            check(status == 0 && iterations < 100 && fabs(sum - 1) < 1e-12 && worst < 1e-11,
                  "sparse kkt, g is a multiple of the constraint");
        }
    }
}

/* ---- nonlinear problems ------------------------------------------------------------------------- */

/* x_0^2 + x_1^2 = 4, x_0 x_1 = 1 and, if there are more unknowns, x_i = x_{i-1}^2 / 2. */
typedef struct { int n, whole, calls, limit, wrong; } equations;
static double component(int i, const double *x) {
    return i == 0 ? x[0] * x[0] + x[1] * x[1] - 4 : i == 1 ? x[0] * x[1] - 1 : x[i] - x[i - 1] * x[i - 1] / 2;
}
static int system_f(absp_int i, const double *x, double *out, void *data) {
    equations *e = data;
    int k;
    if (e->whole != (i == -1)) e->wrong = 1;
    if (e->calls++ == e->limit) return 7;
    if (i >= 0) *out = component((int)i, x);
    else for (k = 0; k < e->n; ++k) out[k] = component(k, x);
    return 0;
}
static int system_jacobian(absp_int i, const double *x, double *out, void *data) {
    equations *e = data;
    int k, j, step = i >= 0 ? 1 : e->n;
    if (e->whole != (i == -1)) e->wrong = 1;
    for (k = i >= 0 ? (int)i : 0; k < (i >= 0 ? (int)i + 1 : e->n); ++k) {
        double *row = i >= 0 ? out : out + k;
        for (j = 0; j < e->n; ++j) row[j * step] = 0;
        if (k == 0) row[0] = 2 * x[0], row[step] = 2 * x[1];
        else if (k == 1) row[0] = x[1], row[step] = x[0];
        else row[k * step] = 1, row[(k - 1) * step] = -x[k - 1];
    }
    return 0;
}

/* log(x) = 0. Below zero it is not defined and the function gives NaN, which must never pass for a solution. */
static int logarithm(absp_int i, const double *x, double *out, void *data) {
    (void)i, (void)data;
    out[0] = x[0] > 0 ? log(x[0]) : NAN;
    return 0;
}

static void test_nonlinear(void) {
    const double x0[] = {2, 0.3, 1, 1, 1};
    double x[5], fnorm;
    absp_int iterations, evaluations;
    int method, whole, analytic, safeguards;
    for (method = ABSP_NL_IMPLICIT_LU; method <= ABSP_NL_QUASI_NEWTON; ++method)
        for (safeguards = 0; safeguards < 2; ++safeguards) {
            /* from 10 the full step of Newton ends at -13, where log is not defined */
            const double ten = 10, minus = -1;
            const int status = absp_dnonlinear(method, 1, 0, logarithm, NULL, NULL, &ten, safeguards, 0, 0, x, NULL, NULL, NULL);
            check(status == 0 ? fabs(x[0] - 1) < 1e-9 : status == ABSP_NOT_CONVERGED && x[0] > 0,
                  "nonlinear: a point where F is NaN is not a solution");
            check(absp_dnonlinear(method, 1, 0, logarithm, NULL, NULL, &minus, safeguards, 0, 0, x, &fnorm, NULL, NULL) ==
                  ABSP_NOT_CONVERGED && x[0] == -1 && !(fnorm < 1), "nonlinear: F is NaN at the start");
        }
    for (method = ABSP_NL_IMPLICIT_LU; method <= ABSP_NL_QUASI_NEWTON; ++method)
        for (whole = 0; whole < 2; ++whole)
            for (analytic = 0; analytic < 2; ++analytic)
                for (safeguards = 0; safeguards < 2; ++safeguards) {
                    equations e = {5, 0, 0, -1, 0};
                    char text[100];
                    int k, ok;
                    e.whole = whole;
                    ok = absp_dnonlinear(method, 5, whole, system_f, analytic ? system_jacobian : NULL, &e, x0, safeguards,
                                         0, 0, x, &fnorm, &iterations, &evaluations) == 0;
                    for (k = 0; k < 5; ++k) ok = ok && fabs(component(k, x)) <= 1e-10;
                    sprintf(text, "nonlinear: method %d, whole %d, jacobian %d, safeguards %d", method, whole, analytic, safeguards);
                    check(ok && fnorm <= 1e-10 && iterations > 0 && evaluations == e.calls && !e.wrong, text);
                }
    {
        equations e = {2, 0, 0, 3, 0}, never = {2, 0, 0, -1, 0};
        const double far[] = {0, 0}, bad[] = {NAN, 0};
        check(absp_dnonlinear(0, 2, 0, system_f, NULL, &e, x0, 1, 0, 0, x, NULL, NULL, NULL) == ABSP_STOPPED && e.calls == 4,
              "nonlinear: the callback stops");
        check(absp_dnonlinear(0, 2, 0, system_f, system_jacobian, &never, far, 1, 0, 0, x, &fnorm, NULL, NULL) ==
              ABSP_NOT_CONVERGED && fnorm == 4 && strstr(absp_last_error(), "minimum") != NULL, "nonlinear: stationary point");
        check(absp_dnonlinear(0, 2, 0, NULL, NULL, NULL, x0, 1, 0, 0, x, NULL, NULL, NULL) == -4, "nonlinear: no function");
        check(absp_dnonlinear(0, 2, 0, system_f, NULL, &never, bad, 1, 0, 0, x, NULL, NULL, NULL) == -7, "nonlinear: x0 is NaN");
        check(absp_dnonlinear(4, 2, 0, system_f, NULL, &never, x0, 1, 0, 0, x, NULL, NULL, NULL) == -1, "nonlinear: unknown method");
    }
}

/* Fit of y = x_0 exp(x_1 t) to 6 points; the residuals at the minimum are not zero. */
static int exponential(const double *x, const double *d, double *out, void *data) {
    static const double y[] = {2.1, 2.9, 4.6, 6.4, 9.9, 15.2};
    int i, *left = data;
    if ((*left)-- == 0) return 1;
    for (i = 0; i < 6; ++i) {
        const double t = 0.4 * i, e = exp(x[1] * t);
        out[i] = d ? e * d[0] + x[0] * t * e * d[1] : x[0] * e - y[i];
    }
    return 0;
}

static void test_nonlinear_lstsq(void) {
    const double x0[] = {1, 1}, e0[] = {1, 0}, e1[] = {0, 1};
    double x[2], f[6], j0[6], j1[6], sum, first = 0;
    absp_int iterations, evaluations;
    int method, derivatives, i;
    for (method = ABSP_NLS_PREDICTED; method <= ABSP_NLS_GAUSS_NEWTON; ++method)
        for (derivatives = 0; derivatives < 2; ++derivatives) {
            int left = -1;
            double g0 = 0, g1 = 0;
            const int status = absp_dnonlinear_lstsq(method, 6, 2, exponential, derivatives, &left, x0, 0, 0, x, &sum,
                                                     &iterations, &evaluations);
            exponential(x, NULL, f, &left);
            exponential(x, e0, j0, &left);
            exponential(x, e1, j1, &left);
            for (i = 0; i < 6; ++i) g0 += j0[i] * f[i], g1 += j1[i] * f[i];
            if (method == 0 && derivatives == 0) first = sum;
            check(status == 0 && fabs(g0) + fabs(g1) < 1e-5 && fabs(sum - first) < 1e-12 && iterations > 0 && evaluations > 0,
                  "nonlinear least squares");
        }
    i = 4;
    check(absp_dnonlinear_lstsq(0, 6, 2, exponential, 0, &i, x0, 0, 0, x, NULL, NULL, NULL) == ABSP_STOPPED,
          "nonlinear least squares: the callback stops");
    i = -1;
    check(absp_dnonlinear_lstsq(0, 6, 2, exponential, 1, &i, x0, 0, 1, x, &sum, NULL, NULL) == ABSP_NOT_CONVERGED && sum < 1e3,
          "nonlinear least squares: max_iter");
}

/* Rosenbrock's function of x / scale, times size.  Not defined where x_0 < -1.5 scale. */
typedef struct { double scale, size; int left, calls, gradients; } valley;
static int rosenbrock(const double *x, double *f, double *g, void *data) {
    valley *v = data;
    const double a = x[0] / v->scale, b = x[1] / v->scale, t = b - a * a;
    if (v->left-- == 0) return 1;
    ++v->calls;
    *f = a < -1.5 ? NAN : v->size * (100 * t * t + (1 - a) * (1 - a));
    if (g) ++v->gradients, g[0] = v->size * (-400 * t * a - 2 * (1 - a)) / v->scale, g[1] = v->size * 200 * t / v->scale;
    return 0;
}
static int slope(const double *x, double *f, double *g, void *data) {
    (void)data;
    *f = x[0];
    if (g) g[0] = 1, g[1] = 0;
    return 0;
}

static void test_minimize(void) {
    static const double sizes[] = {1, 1e-15, 1e15};
    const double A[] = {1, 1}, C[] = {1, 1, 0, 1}, none = 0;       /* x_0 + x_1;  x_0 and x_0 + x_1, by columns 2 x 2 */
    double x[2], y, z[2], value, g[2], x0[2], b, d[2];
    absp_int iterations, evaluations;
    int s, t, derivatives, status;
    for (s = 0; s < 3; ++s)
        for (t = 0; t < 3; ++t)
            for (derivatives = 0; derivatives < 2; ++derivatives) {
                valley v = {1, 1, -1, 0, 0};
                const double unit = sizes[s] / sizes[t];
                char text[120];
                v.size = sizes[s], v.scale = sizes[t];
                sprintf(text, "minimize: f in units of %g, x in units of %g, derivatives %d", v.size, v.scale, derivatives);
                x0[0] = -1.2 * v.scale, x0[1] = v.scale;
                /* no constraints: (1, 1) */
                status = absp_dminimize(2, 0, 0, rosenbrock, derivatives, &v, NULL, 1, NULL, NULL, 1, NULL, x0, 0, 0, x, NULL,
                                        NULL, &value, &iterations, &evaluations);
                check(status == 0 && fabs(x[0] / v.scale - 1) < 1e-5 && fabs(x[1] / v.scale - 1) < 1e-5 && iterations > 0 &&
                          evaluations == v.calls && v.gradients == (derivatives ? v.calls : 0), text);
                /* x_0 <= 0.5 active, x_0 + x_1 <= 5 not; x0 is a feasible point */
                d[0] = 0.5 * v.scale, d[1] = 5 * v.scale;
                status = absp_dminimize(2, 0, 2, rosenbrock, derivatives, &v, NULL, 1, NULL, C, 2, d, x0, 0, 0, x, NULL, z, &value,
                                        NULL, NULL);
                check(status == 0 && fabs(x[0] / v.scale - 0.5) < 1e-12 && fabs(x[1] / v.scale - 0.25) < 1e-5 &&
                          fabs(value / v.size - 0.25) < 1e-9 && fabs(z[0] / unit - 1) < 1e-3 && z[1] == 0, text);
                /* x_0 + x_1 = 1, from a point that does not satisfy it */
                b = v.scale, x0[0] = 1.2 * v.scale;
                status = absp_dminimize(2, 1, 0, rosenbrock, derivatives, &v, A, 1, &b, NULL, 1, NULL, x0, 0, 0, x, &y, NULL, NULL,
                                        NULL, NULL);
                rosenbrock(x, &value, g, &v);
                check(status == 0 && fabs((x[0] + x[1]) / v.scale - 1) < 1e-12 && fabs(g[0] + y) < 1e-4 * unit &&
                          fabs(g[1] + y) < 1e-4 * unit && fabs(x[0] / v.scale - 0.61879562) < 1e-6, text);
            }
    {
        valley v = {1, 1, 5, 0, 0}, free = {1, 1, -1, 0, 0};
        const double minus = -1, C2[] = {1, -1, 0, 0}, d2[] = {0, -1}, bad[] = {-2, 0}, start[] = {1, 1};
        x[0] = 77;
        check(absp_dminimize(2, 0, 0, rosenbrock, 1, &v, NULL, 1, NULL, NULL, 1, NULL, start, 1e-300, 0, x, NULL, NULL, NULL,
                             NULL, NULL) == ABSP_OK, "minimize: starting from the solution");
        x[0] = 77, v.left = 5, x0[0] = -1.2, x0[1] = 1;
        check(absp_dminimize(2, 0, 0, rosenbrock, 1, &v, NULL, 1, NULL, NULL, 1, NULL, x0, 0, 0, x, NULL, NULL, NULL, NULL, NULL) ==
                      ABSP_STOPPED && x[0] == 77, "minimize: the callback stops");
        check(absp_dminimize(2, 0, 0, rosenbrock, 1, &free, NULL, 1, NULL, NULL, 1, NULL, x0, 0, 2, x, NULL, NULL, &value, NULL,
                             NULL) == ABSP_NOT_CONVERGED && value < 24.2, "minimize: max_iter");
        check(absp_dminimize(2, 0, 0, rosenbrock, 0, &free, NULL, 1, NULL, NULL, 1, NULL, bad, 0, 0, x, NULL, NULL, NULL, NULL,
                             NULL) == ABSP_NOT_CONVERGED && strstr(absp_last_error(), "starting") != NULL,
              "minimize: f is NaN at the start");
        check(absp_dminimize(2, 0, 2, rosenbrock, 1, &free, NULL, 1, NULL, C2, 2, d2, x0, 0, 0, x, NULL, z, NULL, NULL, NULL) ==
                      ABSP_INCOMPATIBLE && isnan(x[0]) && isnan(z[0]), "minimize: no feasible point");
        check(absp_dminimize(2, 1, 0, slope, 0, NULL, A, 1, &none, NULL, 1, NULL, x0, 0, 0, x, NULL, NULL, NULL, NULL, NULL) ==
                      ABSP_UNBOUNDED, "minimize: no minimum");
        check(absp_dminimize(2, 0, 0, NULL, 0, NULL, NULL, 1, NULL, NULL, 1, NULL, x0, 0, 0, x, NULL, NULL, NULL, NULL, NULL) == -4,
              "minimize: no function");
        check(absp_dminimize(2, 1, 0, slope, 0, NULL, A, 0, &minus, NULL, 1, NULL, x0, 0, 0, x, NULL, NULL, NULL, NULL, NULL) == -8,
              "minimize: lda");
        check(absp_dminimize(2, 0, 0, slope, 0, NULL, NULL, 1, NULL, NULL, 1, NULL, x0, NAN, 0, x, NULL, NULL, NULL, NULL, NULL) == -14,
              "minimize: tol is NaN");
    }
}

int main(void) {
    test_info();
    test_systems(4, 4);
    test_systems(90, 90);
    test_systems(120, 50);
    test_systems(50, 120);
    test_staircase(60, 25, 0);
    test_staircase(60, 25, 1);
    test_staircase(200, 30, 0);
    test_staircase(200, 30, 1);
    test_staircase(25, 60, 1);
    test_refined();
    test_refined_many(10, 232792560.0);
    test_refined_many(11, 232792560.0);
    test_small();
    test_deficient(60, 60, 30);
    test_deficient(200, 200, 130);
    test_deficient(80, 200, 50);
    test_arguments();
    test_kkt();
    test_lp();
    test_stream(ABSP_STREAM_BASIC);
    test_stream(ABSP_STREAM_MINNORM);
    test_stream(ABSP_STREAM_EDITABLE);
    test_qp();
    test_qp_small();
    test_editable();
    test_editable_small();
    test_integers(ABSP_REDUCE_EACH_STEP);
    test_integers(ABSP_REDUCE_AT_END);
    test_integers(ABSP_REDUCE_NEVER);
    test_integers_arguments();
    test_integer_inequalities();
    test_sparse_secant();
    test_sparse_minimize();
    test_stochastic();
    test_sparse();
    test_banded();
    test_sparse_direct();
    test_krylov();
    test_sparse_kkt();
    test_nonlinear();
    test_nonlinear_lstsq();
    test_minimize();
    printf("\n%d checks, %d failed\n", checks, failures);
    return failures != 0;
}
