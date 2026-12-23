// benchmark_abspack.cpp - speed and accuracy of the compiled library (abspack.h) against LAPACK.
//
//   benchmark_abspack [--rounds R] [--csv FILE] [n1 n2 ...]        default: 11 rounds, sizes 500 1000 2000
//
// Speed: random square systems (dsolve, dminnorm against dgesv) and 2n x n least squares (dlstsq
// against dgels).  Median time over the rounds, and ratio to LAPACK with its 95% confidence interval
// (benchmark_timing.hpp).  LAPACK overwrites its input: the time to copy it is not counted.  The number of
// threads is that of the BLAS, for example OPENBLAS_NUM_THREADS=1.  With --csv every single time is also
// written to a file, for scripts/benchmark_summary.py.
// Accuracy: n = 200, singular values between 1 and 1/cond, known solution.
// Without LAPACK its columns are not printed.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>
#include <vector>

#include "abspack.h"
#include "benchmark_timing.hpp"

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

// The LAPACK routine as a method to be timed.  The copies of A and b, which it destroys, are made before the clock starts.
static timing::Method lapack_method(int m, int n, const Vec& A, const Vec& b) {
#ifdef HAVE_LAPACK
    struct Data { Vec A, b, work; std::vector<int> pivots; };
    auto d = std::make_shared<Data>(Data{A, b, Vec(std::size_t(m + n) * 64), std::vector<int>(std::size_t(n))});
    auto prepare = [d, &A, &b] { d->A = A, d->b = b; };
    if (m == n)
        return {"dgesv", [d, n] { const int one = 1; int info; dgesv_(&n, &one, d->A.data(), &n, d->pivots.data(), d->b.data(), &n, &info); }, prepare};
    return {"dgels", [d, m, n] {
        const int one = 1, lwork = int(d->work.size());
        int info;
        dgels_("N", &m, &n, &one, d->A.data(), &m, d->b.data(), &m, d->work.data(), &lwork, &info, 1);
    }, prepare};
#else
    (void)m, (void)n, (void)A, (void)b;
    return {};
#endif
}

// Median time with quartiles and, when there is LAPACK (the last method), the ratio to it.
static void report(int n, const std::vector<timing::Samples>& all) {
    for (const timing::Samples& s : all) {
        const timing::Interval t = timing::spread(s.seconds);
        std::printf("  %5d  %-9s %9.3g  [%.3g, %.3g]", n, s.name.c_str(), t.median, t.low, t.high);
        if (&s != &all.back() && all.back().name.rfind("dge", 0) == 0) {
            const timing::Interval r = timing::ratio(s, all.back());
            std::printf("   %5.2f  [%.2f, %.2f]", r.median, r.low, r.high);
        }
        std::printf("\n");
    }
}

int main(int argc, char** argv) {
    std::vector<int> sizes;
    int rounds = 11;
    std::FILE* csv = nullptr;
    for (int i = 1; i < argc; ++i) {
        const bool more = i + 1 < argc;
        if (more && !std::strcmp(argv[i], "--rounds")) rounds = std::max(1, std::atoi(argv[++i]));
        else if (more && !std::strcmp(argv[i], "--csv")) csv = std::fopen(argv[++i], "w");
        else if (std::atoi(argv[i]) > 0) sizes.push_back(std::atoi(argv[i]));
        else return std::fprintf(stderr, "usage: benchmark_abspack [--rounds R] [--csv FILE] [n1 n2 ...]\n"), 2;
    }
    if (sizes.empty()) sizes = {500, 1000, 2000};
    if (csv) std::fputs(timing::csv_header, csv);
    std::printf("abspack %d, matrix products: %s, %d rounds\n\n", absp_version(), absp_blas(), rounds);

    std::printf("Square n x n systems (dsolve, dminnorm, dgesv) and 2n x n least squares (dlstsq, dgels)\n"
                "      n  method      seconds  [quartiles]          ratio to LAPACK  [95%% interval]\n");
    for (int n : sizes) {
        const int m = 2 * n;
        const Vec A = random_vec(std::size_t(n) * n), b = random_vec(n), T = random_vec(std::size_t(m) * n), c = random_vec(m);
        Vec x(n);
        std::vector<timing::Method> square = {
            {"dsolve", [&] { absp_dsolve(n, n, 1, A.data(), n, b.data(), n, -1, -1, x.data(), n, nullptr); }},
            {"dminnorm", [&] { absp_dminnorm(n, n, 1, A.data(), n, b.data(), n, -1, -1, x.data(), n, nullptr); }}};
        std::vector<timing::Method> tall = {
            {"dlstsq", [&] { absp_dlstsq(m, n, 1, T.data(), m, c.data(), m, -1, x.data(), n, nullptr); }}};
        if (timing::Method f = lapack_method(n, n, A, b); f.run) square.push_back(f);
        if (timing::Method f = lapack_method(m, n, T, c); f.run) tall.push_back(f);
        const auto s = timing::compare(square, rounds), t = timing::compare(tall, rounds);
        report(n, s);
        report(n, t);
        if (csv) timing::write_csv(csv, "random", n, n, s), timing::write_csv(csv, "random", m, n, t);
    }
    if (csv) std::fclose(csv);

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
