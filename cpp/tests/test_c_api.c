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
    check(absp_version() == 20100, "version");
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

/* Integer data with a known solution: the Hilbert matrix of order 8 times 360360, cond 1.5e10. */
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
    check(absp_dqp(N, M, K, G, N, g, A, LDA, b, C, LDC, d, 0, -1, 1, x, y, z, &it) == ABSP_NOT_CONVERGED && it == 1 &&
          isfinite(x[0]), "dqp: iteration limit");
    G[0] = -1;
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

int main(void) {
    test_info();
    test_systems(4, 4);
    test_systems(90, 90);
    test_systems(120, 50);
    test_systems(50, 120);
    test_refined();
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
    test_stochastic();
    printf("\n%d checks, %d failed\n", checks, failures);
    return failures != 0;
}
