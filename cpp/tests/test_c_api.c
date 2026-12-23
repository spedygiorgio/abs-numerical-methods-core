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
    check(absp_version() == 20000, "version");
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
    if (m > n)
        check(absp_dsolve(m, n, K, A, lda, B, ldb, -1, -1, X, ldx, NULL) == ABSP_INCOMPATIBLE &&
              absp_dminnorm(m, n, K, A, lda, B, ldb, -1, -1, X, ldx, NULL) == ABSP_INCOMPATIBLE &&
              strstr(absp_last_error(), "incompatible") != NULL, "  incompatible systems reported");
    free(A), free(B), free(X), free(Y), free(x0), free(copy);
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
}

static void test_stream(int kind) {
    enum { M = 6, N = 9 };
    double A[M * N], b[M], x[N], y[N], Z[N * N], row[N];
    absp_dstream *s = NULL;
    absp_int rank = -1;
    int i, j, c, added = -1, ok = 1;
    double worst = 0;
    fill(A, M * N), fill(b, M);
    check(absp_dstream_create(kind, N, -1, -1, &s) == 0 && s != NULL, kind ? "stream, minimum norm" : "stream, basic");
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

int main(void) {
    test_info();
    test_systems(4, 4);
    test_systems(90, 90);
    test_systems(120, 50);
    test_systems(50, 120);
    test_small();
    test_deficient(60, 60, 30);
    test_deficient(200, 200, 130);
    test_deficient(80, 200, 50);
    test_arguments();
    test_kkt();
    test_lp();
    test_stream(ABSP_STREAM_BASIC);
    test_stream(ABSP_STREAM_MINNORM);
    printf("\n%d checks, %d failed\n", checks, failures);
    return failures != 0;
}
