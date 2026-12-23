// benchmark_number_types.cpp - single precision, double precision and complex numbers in the compiled library.
//
//   benchmark_number_types [n1 n2 ...]       default 500 1000
//
// Random n x n systems (solve and minnorm against LAPACK ?gesv) and 2n x n least squares (lstsq against ?gels).  Seconds, best
// of three; then the largest relative error of the known solution.  Threads: those of the BLAS (OPENBLAS_NUM_THREADS=1).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "abspack.h"

using C = std::complex<float>;
using Z = std::complex<double>;
#ifdef HAVE_LAPACK
#define LAPACK(T, l)                                                                                                       \
    extern "C" void l##gesv_(const int*, const int*, T*, const int*, int*, T*, const int*, int*);                          \
    extern "C" void l##gels_(const char*, const int*, const int*, const int*, T*, const int*, T*, const int*, T*, const int*, int*, std::size_t); \
    static void gesv(int n, T* A, int* p, T* b) { int one = 1, info; l##gesv_(&n, &one, A, &n, p, b, &n, &info); }         \
    static void gels(int m, int n, T* A, T* b, T* w, int lw) { int one = 1, info; l##gels_("N", &m, &n, &one, A, &m, b, &m, w, &lw, &info, 1); }
LAPACK(float, s)
LAPACK(double, d)
LAPACK(C, c)
LAPACK(Z, z)
#endif
#define FAMILY(T, P, l)                                                                                                    \
    static void solve(int n, const T* A, const T* b, T* x) { absp_##l##solve(n, n, 1, (const P*)A, n, (const P*)b, n, -1, -1, (P*)x, n, nullptr); }     \
    static void minnorm(int n, const T* A, const T* b, T* x) { absp_##l##minnorm(n, n, 1, (const P*)A, n, (const P*)b, n, -1, -1, (P*)x, n, nullptr); } \
    static void lstsq(int m, int n, const T* A, const T* b, T* x) { absp_##l##lstsq(m, n, 1, (const P*)A, m, (const P*)b, m, -1, (P*)x, n, nullptr); }
FAMILY(float, float, s)
FAMILY(double, double, d)
FAMILY(C, float, c)
FAMILY(Z, double, z)

static std::mt19937 rng(1);
static std::normal_distribution<double> normal;
static void draw(float& v) { v = float(normal(rng)); }
static void draw(double& v) { v = normal(rng); }
template <class R> void draw(std::complex<R>& v) { const double re = normal(rng); v = {R(re), R(normal(rng))}; }

template <class F> double best(F f) {
    double t = 1e300;
    for (int k = 0; k < 3; ++k) {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        t = std::min(t, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    return t;
}
// Relative error for the solution (1, ..., 1).
template <class T> double error(const std::vector<T>& x, int n) {
    double e = 0;
    for (int i = 0; i < n; ++i) e = std::max(e, double(std::abs(x[i] - T(1))));
    return e;
}

template <class T> void run(const char* name, int n) {
    const int m = 2 * n;
    std::vector<T> A(std::size_t(n) * n), V(std::size_t(m) * n), b(n), f(m), x(m), y(m), z(m);
    for (T& v : A) draw(v);
    for (T& v : V) draw(v);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) b[i] += A[i + std::size_t(j) * n];
        for (int i = 0; i < m; ++i) f[i] += V[i + std::size_t(j) * m];
    }
    const double t1 = best([&] { solve(n, A.data(), b.data(), x.data()); });
    const double t2 = best([&] { minnorm(n, A.data(), b.data(), y.data()); });
    const double t3 = best([&] { lstsq(m, n, V.data(), f.data(), z.data()); });
    double t4 = NAN, t5 = NAN, e4 = NAN, e5 = NAN;
#ifdef HAVE_LAPACK
    std::vector<T> M, r, w(std::size_t(m) * 64);
    std::vector<int> p(n);
    t4 = best([&] { M = A, r = b; gesv(n, M.data(), p.data(), r.data()); });
    e4 = error(r, n);
    t5 = best([&] { M = V, r = f; gels(m, n, M.data(), r.data(), w.data(), int(w.size())); });
    e5 = error(r, n);
#endif
    std::printf("%5d %-14s %8.3f %8.3f %8.3f %8.3f %8.3f   %8.0e %8.0e %8.0e %8.0e %8.0e\n", n, name, t1, t2, t4, t3, t5,
                error(x, n), error(y, n), e4, error(z, n), e5);
}

int main(int argc, char** argv) {
    std::vector<int> sizes;
    for (int i = 1; i < argc; ++i) sizes.push_back(std::atoi(argv[i]));
    if (sizes.empty()) sizes = {500, 1000};
    std::printf("matrix products: %s\n%5s %-14s %44s   %44s\n", absp_blas(), "", "", "seconds", "largest error");
    std::printf("%5s %-14s", "n", "type");
    for (int k = 0; k < 2; ++k) std::printf(" %8s %8s %8s %8s %8s%s", "solve", "minnorm", "?gesv", "lstsq", "?gels", k ? "\n" : "  ");
    for (int n : sizes) {
        run<float>("single", n);
        run<double>("double", n);
        run<C>("single complex", n);
        run<Z>("double complex", n);
    }
}
