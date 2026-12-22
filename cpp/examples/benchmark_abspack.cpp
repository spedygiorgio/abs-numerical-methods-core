// benchmark_abspack.cpp - speed and accuracy of the compiled library (abspack.h) against LAPACK.
//
//   benchmark_abspack [n1 n2 ...]        sizes for the speed table, default 500 1000 2000
//
// Speed: random square systems (dsolve, dminnorm against dgesv) and 2n x n least squares (dlstsq
// against dgels), best of three runs.  The number of threads is that of the BLAS, for example
// OPENBLAS_NUM_THREADS=1.  Accuracy: n = 200, singular values between 1 and 1/cond, known solution.
// Without LAPACK its columns are not printed.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "abspack.h"

#ifdef HAVE_LAPACK
extern "C" {
void dgesv_(const int*, const int*, double*, const int*, int*, double*, const int*, int*);
void dgels_(const char*, const int*, const int*, const int*, double*, const int*, double*, const int*,
            double*, const int*, int*, std::size_t);
}
#endif

using Vec = std::vector<double>;
static std::mt19937 generator(1);

static Vec random_vec(std::size_t n) {
    std::normal_distribution<double> d;
    Vec v(n);
    for (double& t : v) t = d(generator);
    return v;
}

// m x n matrix (m >= n) with singular values 1 ... 1/cond: a diagonal matrix between random reflections.
static Vec with_condition(int m, int n, double cond) {
    Vec A(std::size_t(m) * n, 0.0);
    for (int j = 0; j < n; ++j) A[j + std::size_t(j) * m] = std::pow(cond, -double(j) / (n - 1));
    for (int k = 0; k < 4; ++k) {
        const Vec u = random_vec(m), v = random_vec(n);
        double uu = 0, vv = 0;
        for (double t : u) uu += t * t;
        for (double t : v) vv += t * t;
        for (int j = 0; j < n; ++j) {                       // A <- (I - 2uu'/u'u) A
            double s = 0;
            for (int i = 0; i < m; ++i) s += u[i] * A[i + std::size_t(j) * m];
            for (int i = 0; i < m; ++i) A[i + std::size_t(j) * m] -= 2 * s / uu * u[i];
        }
        for (int i = 0; i < m; ++i) {                       // A <- A (I - 2vv'/v'v)
            double s = 0;
            for (int j = 0; j < n; ++j) s += A[i + std::size_t(j) * m] * v[j];
            for (int j = 0; j < n; ++j) A[i + std::size_t(j) * m] -= 2 * s / vv * v[j];
        }
    }
    return A;
}
static Vec times(int m, int n, const Vec& A, const Vec& x) {
    Vec b(m, 0.0);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < m; ++i) b[i] += A[i + std::size_t(j) * m] * x[j];
    return b;
}
static double relative_error(const Vec& x, const Vec& y) {
    double e = 0, s = 0;
    for (std::size_t i = 0; i < y.size(); ++i) e += (x[i] - y[i]) * (x[i] - y[i]), s += y[i] * y[i];
    return std::sqrt(e / s);
}

static void lapack_solve(int m, int n, Vec A, Vec b, Vec& x) {
#ifdef HAVE_LAPACK
    const int one = 1;
    int info;
    if (m == n) {
        std::vector<int> pivots(n);
        dgesv_(&n, &one, A.data(), &m, pivots.data(), b.data(), &m, &info);
    } else {
        Vec work(std::size_t(m + n) * 64);
        const int lwork = int(work.size());
        dgels_("N", &m, &n, &one, A.data(), &m, b.data(), &m, work.data(), &lwork, &info, 1);
    }
    x.assign(b.begin(), b.begin() + n);
#else
    (void)m, (void)A, (void)b;
    x.assign(n, NAN);
#endif
}

template <class F>
static double seconds(F&& f) {
    double best = 1e300;
    for (int k = 0; k < 3; ++k) {
        const auto t = std::chrono::steady_clock::now();
        f();
        best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count());
    }
    return best;
}

int main(int argc, char** argv) {
    std::vector<int> sizes;
    for (int i = 1; i < argc; ++i) sizes.push_back(std::atoi(argv[i]));
    if (sizes.empty()) sizes = {500, 1000, 2000};
    std::printf("abspack %d, matrix products: %s\n\n", absp_version(), absp_blas());

    std::printf("seconds   n      dsolve   dminnorm      dgesv  |    dlstsq      dgels   (2n x n)\n");
    for (int n : sizes) {
        const int m = 2 * n;
        const Vec A = random_vec(std::size_t(n) * n), b = random_vec(n), T = random_vec(std::size_t(m) * n), c = random_vec(m);
        Vec x(n);
        const double t1 = seconds([&] { absp_dsolve(n, n, 1, A.data(), n, b.data(), n, -1, -1, x.data(), n, nullptr); });
        const double t2 = seconds([&] { absp_dminnorm(n, n, 1, A.data(), n, b.data(), n, -1, -1, x.data(), n, nullptr); });
        const double t3 = seconds([&] { lapack_solve(n, n, A, b, x); });
        const double t4 = seconds([&] { absp_dlstsq(m, n, 1, T.data(), m, c.data(), m, -1, x.data(), n, nullptr); });
        const double t5 = seconds([&] { lapack_solve(m, n, T, c, x); });
        std::printf("       %5d  %8.4f   %8.4f   %8.4f  |  %8.4f   %8.4f\n", n, t1, t2, t3, t4, t5);
    }

    std::printf("\nrelative error, n = 200\n  cond      dsolve   dminnorm      dgesv  |    dlstsq      dgels   (400 x 200)\n");
    for (double cond : {1e2, 1e6, 1e10, 1e13}) {
        const int n = 200, m = 400;
        const Vec A = with_condition(n, n, cond), T = with_condition(m, n, cond), x0 = random_vec(n);
        const Vec b = times(n, n, A, x0), c = times(m, n, T, x0);
        Vec x1(n), x2(n), x3(n), x4(n), x5(n);
        absp_dsolve(n, n, 1, A.data(), n, b.data(), n, -1, -1, x1.data(), n, nullptr);
        absp_dminnorm(n, n, 1, A.data(), n, b.data(), n, -1, -1, x2.data(), n, nullptr);
        lapack_solve(n, n, A, b, x3);
        absp_dlstsq(m, n, 1, T.data(), m, c.data(), m, -1, x4.data(), n, nullptr);
        lapack_solve(m, n, T, c, x5);
        std::printf("  %.0e   %8.1e   %8.1e   %8.1e  |  %8.1e   %8.1e\n", cond, relative_error(x1, x0),
                    relative_error(x2, x0), relative_error(x3, x0), relative_error(x4, x0), relative_error(x5, x0));
    }
    return 0;
}
