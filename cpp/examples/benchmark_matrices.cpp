// benchmark_matrices.cpp - the compiled library (abspack.h) and LAPACK on matrices of public collections.
//
//   python scripts/get_matrices.py matrices                        # downloads them (Harwell-Boeing, SuiteSparse)
//   benchmark_matrices --accuracy out.csv matrices/*.mtx           # errors and ranks
//   benchmark_matrices --time out.csv [--rounds R] matrices/*.mtx  # times
//
// The matrices are sparse, but here they are stored and treated as DENSE: they serve as examples from applications,
// with badly scaled rows and difficult ranks that random matrices do not have.
//
// Accuracy.  Three right-hand sides B = A X with X random, so that a solution is known.  For each method, the worst of the three:
//   backward   ||A x - b|| / (||A||_F ||x|| + ||b||), small when x solves exactly a system close to the given one
//   forward    ||x - x0|| / ||x0||, meaningful only when the rank is n and the solution is unique
//   rank       as judged by the method (LAPACK's LU and QR do not judge it: -1)
//   status     what the method returned: for dgesv > 0 means an exactly zero pivot, for dgesvx n + 1 means singular to working precision
// The rank has no single right answer.  As terms of comparison there are the singular values of A and those of A with its
// rows divided by their norms, both cut at max(m, n) eps times the largest: when the two disagree, the rank depends
// on the units in which the equations are written.  ABS methods compare each row with itself, so they
// should follow the second.  dsolve, dminnorm and dlstsq are run with the default tolerance (1e-11) and with 1e-14.
//
// Time.  dsolve against dgesv for square matrices, dlstsq against dgels for tall ones (benchmark_timing.hpp).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "abspack.h"
#include "absla/sparse.hpp"
#include "benchmark_timing.hpp"

extern "C" {
void dgesv_(const int*, const int*, double*, const int*, int*, double*, const int*, int*);
void dgesvx_(const char*, const char*, const int*, const int*, double*, const int*, double*, const int*, int*, char*,
             double*, double*, double*, const int*, double*, const int*, double*, double*, double*, double*, int*, int*,
             std::size_t, std::size_t, std::size_t);
void dgels_(const char*, const int*, const int*, const int*, double*, const int*, double*, const int*, double*,
            const int*, int*, std::size_t);
void dgelsd_(const int*, const int*, const int*, double*, const int*, double*, const int*, double*, const double*,
             int*, double*, const int*, int*, int*);
void dgesdd_(const char*, const int*, const int*, double*, const int*, double*, double*, const int*, double*,
             const int*, double*, const int*, int*, int*, std::size_t);
}

using Vec = std::vector<double>;
constexpr int nrhs = 3;

struct Dense {                               // stored by columns
    std::string name;
    int m = 0, n = 0, nonzeros = 0;
    Vec a;
};

static Dense read(const std::string& path) {
    const absla::SparseMatrix S = absla::read_matrix_market(path);
    Dense A;
    const std::size_t slash = path.find_last_of("/\\"), start = slash == std::string::npos ? 0 : slash + 1;
    A.name = path.substr(start, path.rfind(".mtx") - start);
    A.m = int(S.rows), A.n = int(S.cols);
    A.a.assign(S.rows * S.cols, 0.0);
    for (std::size_t i = 0; i < S.rows; ++i)
        for (std::size_t q = S.row_ptr[i]; q < S.row_ptr[i + 1]; ++q) {
            A.a[i + S.col[q] * S.rows] += S.val[q];
            A.nonzeros += S.val[q] != 0;
        }
    return A;
}

static double norm(const double* x, std::size_t n) {
    double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += x[i] * x[i];
    return std::sqrt(s);
}

// B = A X, or the residual A X - B when B is given.  Extended precision, so that the measure adds no error of its own.
static Vec times(const Dense& A, const Vec& X, const Vec* B = nullptr) {
    Vec R(std::size_t(A.m) * nrhs);
    std::vector<long double> r(std::size_t(A.m));
    for (int k = 0; k < nrhs; ++k) {
        for (int i = 0; i < A.m; ++i) r[i] = B ? -(long double)(*B)[i + std::size_t(k) * A.m] : 0;
        for (int j = 0; j < A.n; ++j)
            for (int i = 0; i < A.m; ++i) r[i] += (long double)A.a[i + std::size_t(j) * A.m] * X[j + std::size_t(k) * A.n];
        for (int i = 0; i < A.m; ++i) R[i + std::size_t(k) * A.m] = double(r[i]);
    }
    return R;
}

// Numerical rank from the singular values, and the ratio of the largest to the smallest one.
struct Spectrum { int rank; double cond; };
static Spectrum spectrum(int m, int n, Vec a) {
    const int k = std::min(m, n), one = 1, lwork = 64 * (m + n) + 10 * k;
    Vec s(k), work(lwork);
    std::vector<int> iwork(8 * std::size_t(k));
    int info;
    double none;
    dgesdd_("N", &m, &n, a.data(), &m, s.data(), &none, &one, &none, &one, work.data(), &lwork, iwork.data(), &info, 1);
    if (info) return {-1, NAN};
    int rank = 0;
    for (double t : s) rank += t > std::max(m, n) * 2.220446049250313e-16 * s[0];
    return {rank, s[0] / s[k - 1]};
}
static Vec unit_rows(const Dense& A) {
    Vec a = A.a, r(std::size_t(A.m), 0.0);
    for (std::size_t q = 0; q < a.size(); ++q) r[q % A.m] = std::hypot(r[q % A.m], a[q]);
    for (std::size_t q = 0; q < a.size(); ++q)
        if (r[q % A.m] > 0) a[q] /= r[q % A.m];
    return a;
}

// The larger of two errors; NaN (no solution) stays NaN, which std::max would hide.
static double worst(double a, double b) { return std::isnan(a) || a > b ? a : b; }

static void accuracy(const Dense& A, std::FILE* out) {
    const int m = A.m, n = A.n, big = std::max(m, n);
    std::mt19937 generator(1);
    std::normal_distribution<double> normal;
    Vec X0(std::size_t(n) * nrhs), X(std::size_t(n) * nrhs);
    for (double& t : X0) t = normal(generator);
    const Vec B = times(A, X0);
    const double size = norm(A.a.data(), A.a.size());
    const Spectrum s = spectrum(m, n, A.a), u = spectrum(m, n, unit_rows(A));

    auto report = [&](const char* method, int status, absp_int rank) {
        const Vec R = times(A, X, &B);
        double backward = 0, forward = 0;
        for (int k = 0; k < nrhs; ++k) {
            const double *x = &X[std::size_t(k) * n], *x0 = &X0[std::size_t(k) * n];
            double e = 0;
            for (int j = 0; j < n; ++j) e += (x[j] - x0[j]) * (x[j] - x0[j]);
            backward = worst(backward, norm(&R[std::size_t(k) * m], m) / (size * norm(x, n) + norm(&B[std::size_t(k) * m], m)));
            forward = worst(forward, std::sqrt(e) / norm(x0, n));
        }
        std::fprintf(out, "%s,%d,%d,%d,%d,%.3g,%d,%.3g,%s,%d,%d,%.3g,%.3g\n", A.name.c_str(), m, n, A.nonzeros, s.rank, s.cond,
                     u.rank, u.cond, method, status, int(rank), backward, forward);
    };
    for (double tol : {-1.0, 1e-14}) {
        absp_int rank = 0;
        const bool standard = tol < 0;
        int status = absp_dsolve(m, n, nrhs, A.a.data(), m, B.data(), m, tol, -1, X.data(), n, &rank);
        report(standard ? "dsolve" : "dsolve 1e-14", status, rank);
        status = absp_dminnorm(m, n, nrhs, A.a.data(), m, B.data(), m, tol, -1, X.data(), n, &rank);
        report(standard ? "dminnorm" : "dminnorm 1e-14", status, rank);
        status = absp_dlstsq(m, n, nrhs, A.a.data(), m, B.data(), m, tol, X.data(), n, &rank);
        report(standard ? "dlstsq" : "dlstsq 1e-14", status, rank);
    }
    // LAPACK: LU or QR, which suppose a full rank, and the SVD with the cut used above.  LU is run twice: dgesv as most
    // programs do, and the expert driver dgesvx, which rescales rows and columns when needed and refines the solution.
    const int lwork = 64 * (m + n) * 4 + 64 * big;
    Vec work(lwork), C(std::size_t(big) * nrhs);
    auto load = [&] { for (int k = 0; k < nrhs; ++k) for (int i = 0; i < m; ++i) C[i + std::size_t(k) * big] = B[i + std::size_t(k) * m]; };
    auto store = [&] { for (int k = 0; k < nrhs; ++k) for (int j = 0; j < n; ++j) X[j + std::size_t(k) * n] = C[j + std::size_t(k) * big]; };
    int info;
    Vec a = A.a;
    load();
    if (m == n) {
        std::vector<int> pivots(n);
        dgesv_(&n, &nrhs, a.data(), &m, pivots.data(), C.data(), &big, &info);
        if (info > 0) std::fill(C.begin(), C.end(), NAN);
    } else {
        dgels_("N", &m, &n, &nrhs, a.data(), &m, C.data(), &big, work.data(), &lwork, &info, 1);
    }
    store();
    report(m == n ? "dgesv" : "dgels", info, -1);
    if (m == n) {
        a = A.a;
        Vec factors(a.size()), r(n), c(n), b = B, ferr(nrhs), berr(nrhs), w(4 * std::size_t(n));
        std::vector<int> pivots(n), iw(n);
        char scaled = 'N';
        double rcond;
        dgesvx_("E", "N", &n, &nrhs, a.data(), &n, factors.data(), &n, pivots.data(), &scaled, r.data(), c.data(), b.data(), &n,
                X.data(), &n, &rcond, ferr.data(), berr.data(), w.data(), iw.data(), &info, 1, 1, 1);
        if (info > 0 && info <= n) std::fill(X.begin(), X.end(), NAN);      // singular: no solution was computed
        report("dgesvx", info, -1);
    }
    a = A.a;
    load();
    const int k = std::min(m, n);
    const double cut = big * 2.220446049250313e-16;
    Vec sv(k), dwork(std::size_t(12 * k + 50 * k + 8 * k * 16 + k * nrhs + 26 * 26 + lwork));
    std::vector<int> iwork(std::size_t(3 * k * 16 + 11 * k));
    const int ldwork = int(dwork.size());
    int rank = 0;
    dgelsd_(&m, &n, &nrhs, a.data(), &m, C.data(), &big, sv.data(), &cut, &rank, dwork.data(), &ldwork, iwork.data(), &info);
    store();
    report("dgelsd", info, rank);
}

static void speed(const Dense& A, int rounds, std::FILE* out) {
    const int m = A.m, n = A.n, one = 1, lwork = 64 * (m + n);
    if (m < n) return;
    Vec x(n), b(m), a, c, work(lwork);
    std::mt19937 generator(1);
    std::normal_distribution<double> normal;
    for (int j = 0; j < n; ++j) {
        const double t = normal(generator);
        for (int i = 0; i < m; ++i) b[i] += t * A.a[i + std::size_t(j) * m];
    }
    std::vector<int> pivots(n);
    int info;
    std::vector<timing::Method> f;
    if (m == n) {
        f.push_back({"dsolve", [&] { absp_dsolve(n, n, 1, A.a.data(), n, b.data(), n, -1, -1, x.data(), n, nullptr); }});
        f.push_back({"dgesv", [&] { dgesv_(&n, &one, a.data(), &n, pivots.data(), c.data(), &n, &info); }, [&] { a = A.a, c = b; }});
    } else {
        f.push_back({"dlstsq", [&] { absp_dlstsq(m, n, 1, A.a.data(), m, b.data(), m, -1, x.data(), n, nullptr); }});
        f.push_back({"dgels", [&] { dgels_("N", &m, &n, &one, a.data(), &m, c.data(), &m, work.data(), &lwork, &info, 1); }, [&] { a = A.a, c = b; }});
    }
    timing::write_csv(out, A.name, m, n, timing::compare(f, rounds));
}

int main(int argc, char** argv) {
    int rounds = 11;
    std::string mode, target;
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        const std::string s = argv[i];
        if ((s == "--accuracy" || s == "--time") && i + 1 < argc) mode = s, target = argv[++i];
        else if (s == "--rounds" && i + 1 < argc) rounds = std::max(1, std::atoi(argv[++i]));
        else files.push_back(s);
    }
    std::FILE* out = target.empty() ? nullptr : std::fopen(target.c_str(), "w");
    if (!out || files.empty())
        return std::fprintf(stderr, "usage: benchmark_matrices --accuracy|--time OUT.csv [--rounds R] FILE.mtx ...\n"), 2;
    std::fputs(mode == "--time" ? timing::csv_header
                                : "matrix,m,n,nonzeros,rank_svd,cond,rank_unit_rows,cond_unit_rows,method,status,rank,backward,forward\n", out);
    int failed = 0;
    for (const std::string& path : files) {
        try {
            const Dense A = read(path);
            if (mode == "--time") speed(A, rounds, out);
            else accuracy(A, out);
            std::fflush(out);
        } catch (const std::exception& e) {
            std::fprintf(stderr, "%s: %s\n", path.c_str(), e.what());
            ++failed;
        }
    }
    std::fclose(out);
    return failed ? 1 : 0;
}
