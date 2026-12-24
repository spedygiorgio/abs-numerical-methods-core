// test_robustness.cpp - random and degenerate problems, looking for WRONG RESULTS RETURNED AS GOOD ONES.
//
// The other tests check that each method works on the problems it is made for.  This one feeds the library with
// data that are legal but unpleasant: entries near the limits of double precision, zero and repeated rows,
// ranks hidden by rounding errors, sequences of changes that pass through an almost singular matrix.  A
// failure must be reported by a status; what is not allowed is a wrong answer without a warning.
//
// Where the rank matters the matrices have small integer entries, and the reference is EXACT: the rank found
// by the integer methods of the library (absp_ihermite), which know no tolerance.
// What each group found the first time it was run is written in docs/ROBUSTNESS.md.
#include <cmath>
#include <random>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>

#include "abspack.h"
#include "testing.hpp"

using namespace testing;
using absla::Matrix;
using absla::Vector;

namespace {

// Column-major copy, as the C interface wants it.
Vector columns(const Matrix& A) { return absla::transpose(A).data; }
absp_int ld(std::size_t rows) { return absp_int(rows > 0 ? rows : 1); }

// Small random integers.  Not std::uniform_int_distribution: its results depend on the compiler.
struct Dice {
    std::mt19937 g;
    explicit Dice(unsigned seed) : g(seed) {}
    int below(int n) { return int(g() % unsigned(n)); }
    int entry(int w) { return below(10) < 3 ? 0 : below(2 * w + 1) - w; }      // in [-w, w], often 0
    Matrix matrix(std::size_t m, std::size_t n, int w) {
        Matrix A(m, n);
        for (double& t : A.data) t = entry(w);
        return A;
    }
    Vector vector(std::size_t n, int w) { return matrix(1, n, w).data; }
};

std::size_t exact_rank(const Matrix& A) {
    std::vector<int64_t> a;
    for (double t : columns(A)) a.push_back(int64_t(t));
    absp_int rank = -1;
    absp_ihermite(absp_int(A.rows), absp_int(A.cols), a.data(), ld(A.rows), ABSP_REDUCE_NEVER, nullptr, nullptr, &rank, nullptr);
    return std::size_t(rank);
}
Matrix with_column(const Matrix& A, const Vector& b) {
    Matrix M(A.rows, A.cols + 1);
    for (std::size_t i = 0; i < A.rows; ++i) {
        for (std::size_t j = 0; j < A.cols; ++j) M(i, j) = A(i, j);
        M(i, A.cols) = b[i];
    }
    return M;
}
double largest(const Vector& v) {
    double m = 0;
    for (double t : v) m = std::max(m, std::fabs(t));
    return m;
}
Matrix times(Matrix A, double f) {
    for (double& t : A.data) t *= f;
    return A;
}
Vector times(Vector v, double f) {
    for (double& t : v) t *= f;
    return v;
}

struct Answer {
    int status;
    Vector x;
    absp_int rank;
};
enum Kind { Basic, MinNorm, LeastSquares };
const char* const kind_name[] = {"dsolve", "dminnorm", "dlstsq"};
Answer solve(Kind kind, const Matrix& A, const Vector& b, double dep_tol = -1) {
    const absp_int m = absp_int(A.rows), n = absp_int(A.cols);
    const Vector a = columns(A);
    Answer r{0, Vector(A.cols), -1};
    if (kind == Basic) r.status = absp_dsolve(m, n, 1, a.data(), ld(A.rows), b.data(), ld(A.rows), dep_tol, -1, r.x.data(), ld(A.cols), &r.rank);
    if (kind == MinNorm) r.status = absp_dminnorm(m, n, 1, a.data(), ld(A.rows), b.data(), ld(A.rows), dep_tol, -1, r.x.data(), ld(A.cols), &r.rank);
    if (kind == LeastSquares) r.status = absp_dlstsq(m, n, 1, a.data(), ld(A.rows), b.data(), ld(A.rows), dep_tol, r.x.data(), ld(A.cols), &r.rank);
    return r;
}

struct Stream {
    absp_dstream* s = nullptr;
    std::size_t n;
    Stream(int kind, std::size_t n_) : n(n_) { absp_dstream_create(kind, absp_int(n), -1, -1, &s); }
    ~Stream() { absp_dstream_free(s); }
    Stream(const Stream&) = delete;
    Stream& operator=(const Stream&) = delete;
    int add(const Vector& a, double beta, int* added = nullptr) { return absp_dstream_add(s, a.data(), 1, beta, added); }
    Vector x(absp_int* rank = nullptr) const {
        Vector v(n);
        absp_dstream_solution(s, v.data(), rank);
        return v;
    }
};

const double kFactors[] = {1e-300, 1e-200, 1e-165, 1e-100, 1e100, 1e165, 1e200, 1e300};

// ---- 1. the same problem in other units ---------------------------------------------------------------
// Multiplying the equations by a number changes neither the solution nor the rank.
void test_units() {
    Matrix A(3, 3);
    A.data = {2, 1, 0, 1, 3, 1, 0, 1, 4};
    const Vector x{1, 2, 3}, b = absla::matvec(A, x);
    for (double f : kFactors) {
        const Matrix Af = times(A, f);
        const std::string name = "data times " + num(f) + ": ";
        for (Kind kind : {Basic, MinNorm, LeastSquares}) {
            const Answer r = solve(kind, Af, times(b, f)), s = solve(kind, A, times(b, f));
            check(r.status == 0 && r.rank == 3 && max_abs_diff(r.x, x) < 1e-12, name + kind_name[kind]);
            check(s.status == 0 && max_abs_diff(times(s.x, 1 / f), x) < 1e-12, name + kind_name[kind] + ", b only");
        }
        // Only one equation in other units.
        Matrix R = A;
        Vector c = b;
        for (std::size_t j = 0; j < 3; ++j) R(1, j) *= f;
        c[1] *= f;
        for (Kind kind : {Basic, MinNorm}) {
            const Answer r = solve(kind, R, c);
            check(r.status == 0 && r.rank == 3 && max_abs_diff(r.x, x) < 1e-12, name + kind_name[kind] + ", one row only");
        }
        // Two equations that contradict each other.
        Matrix T(2, 2, 1.0);
        for (Kind kind : {Basic, MinNorm})
            check(solve(kind, T, {f, 1.1 * f}).status == ABSP_INCOMPATIBLE, name + kind_name[kind] + ", contradiction");
        for (int kind : {ABSP_STREAM_BASIC, ABSP_STREAM_MINNORM, ABSP_STREAM_EDITABLE}) {
            Stream s(kind, 2);
            bool ok = s.add({2 * f, f}, 4 * f) == 0 && s.add({4 * f, 2 * f}, 8 * f) == 0;
            ok = ok && s.add({4 * f, 2 * f}, 9 * f) == ABSP_INCOMPATIBLE && s.add({f, 3 * f}, 7 * f) == 0;
            absp_int rank = 0;
            const Vector y = s.x(&rank);
            check(ok && rank == 2 && max_abs_diff(y, {1, 2}) < 1e-12, name + "stream of kind " + std::to_string(kind));
        }
        const Vector af = columns(Af), a = columns(A), bf = times(b, f);
        Vector y(3), G(9);
        absp_int rank = -1;
        int status = absp_dstochastic(ABSP_STOCH_MIN_VARIANCE, 3, 3, af.data(), 3, bf.data(), nullptr, 1, nullptr, nullptr, 1,
                                      -1, -1, -1, y.data(), nullptr, 1, nullptr, 1, &rank);
        check(status == 0 && rank == 3 && max_abs_diff(y, x) < 1e-12, name + "dstochastic");
    }
}

// minimise -x1 - 2 x2  with  x1 + x2 + s1 = 4,  x1 + 3 x2 + s2 = 6:  x = (3, 1).
void test_linear_programming_units() {
    const double A[8] = {1, 1, 1, 3, 1, 0, 0, 1}, b[2] = {4, 6}, c[4] = {-1, -2, 0, 0};
    for (double f : {1e-300, 1e-165, 1e-20, 1e-9, 1.0, 1e9, 1e165, 1e300})
        for (int which = 0; which < 3; ++which) {
            Vector Af(A, A + 8), bf(b, b + 2), cf(c, c + 4), x(4);
            if (which == 0) Af = times(Af, f), bf = times(bf, f);
            if (which == 1) bf = times(bf, f);
            if (which == 2) cf = times(cf, f);
            const int status = absp_dlp(2, 4, Af.data(), 2, bf.data(), cf.data(), nullptr, 0, 0, x.data(), nullptr, nullptr, nullptr);
            if (which == 1) x = times(x, 1 / f);
            const char* const what[] = {"constraints", "right-hand side", "costs"};
            check(status == 0 && max_abs_diff(x, {3, 1, 0, 0}) < 1e-6, std::string("dlp, ") + what[which] + " times " + num(f));
        }
}

// The methods of the header-only library may refuse such numbers (rank, compatible, breakdown, converged or
// an exception), but not return a wrong x in silence.
void test_header_methods() {
    using namespace absla;
    Matrix A1(3, 3);
    A1.data = {2, 1, 0, 1, 3, 1, 0, 1, 4};
    const Vector x{1, 2, 3};
    for (double f : {1.0, 1e-300, 1e-200, 1e-160, 1e160, 1e200, 1e300}) {
        const Matrix A = times(A1, f);
        const Vector b = matvec(A, x);
        std::string silent;
        int refused = 0, methods = 0;
        auto run = [&](const std::string& name, const std::function<bool(Vector&)>& method) {
            Vector y;
            bool accepted = false;
            try {
                accepted = method(y);
            } catch (const std::range_error&) {
            }
            ++methods;
            if (!accepted) ++refused;
            else if (!(max_abs_diff(y, x) < 1e-6)) silent += " " + name;
        };
        auto good = [](const auto& r) { return r.compatible && r.rank == 3; };
        run("lx", [&](Vector& y) { auto r = solve_lx(A, b); y = r.x; return good(r) && !r.breakdown; });
        run("blocked", [&](Vector& y) { auto r = solve_implicit_blocked(A, b); y = r.x; return good(r); });
        run("sparse", [&](Vector& y) { auto r = solve_sparse_lx(SparseMatrix::from_dense(A), b); y = r.x; return good(r) && !r.breakdown; });
        run("block_huang", [&](Vector& y) { auto r = solve_block_huang<double>(A, b); y = r.x; return good(r); });
        run("two_step", [&](Vector& y) { auto r = solve_two_step(A, b); y = r.x; return good(r); });
        for (Method method : {Method::ImplicitLU, Method::ImplicitLUColPivot, Method::Huang, Method::ModifiedHuang})
            run("classic", [&](Vector& y) { auto r = absla::solve(A, b, method); y = r.x; return good(r); });
        for (const Parameters& p : {params::implicit_lu(), params::implicit_lu_pivot(), params::huang(), params::abs_cholesky(),
                                    params::hestenes_stiefel(), params::implicit_qr(), params::gmres()}) {
            run(p.name, [&](Vector& y) { auto r = solve_generic(A, b, p); y = r.x; return good(r) && !r.breakdown; });
            run(p.name + "/limited", [&](Vector& y) { auto r = solve_limited_memory(A, b, p); y = r.x; return good(r) && !r.breakdown; });
            run(p.name + "/scaled", [&](Vector& y) { auto r = solve_optimally_conditioned(A, b, p); y = r.x; return good(r) && !r.breakdown; });
        }
        for (const OptimallyStableParameters& p : {params::os_huang(), params::craig()})
            run("optimally_stable", [&](Vector& y) { auto r = solve_optimally_stable(A, b, p); y = r.x; return good(r) && !r.breakdown; });
        for (LsMethod method : {LsMethod::StewartHuang, LsMethod::StewartCholesky, LsMethod::ImplicitQR})
            run("least_squares", [&](Vector& y) { auto r = least_squares_abs(A, b, method); y = r.x; return r.rank == 3; });
        run("least_squares_min_norm", [&](Vector& y) { auto r = least_squares_min_norm(A, b); y = r.x; return r.rank == 3; });
        run("implicit_qr", [&](Vector& y) { auto r = implicit_qr_least_squares(A, b); y = r.x; return r.rank == 3; });
        run("cg", [&](Vector& y) { auto r = cg(A, b); y = r.x; return r.converged; });
        run("gmres", [&](Vector& y) { auto r = gmres(A, b); y = r.x; return r.converged; });
        run("lsqr", [&](Vector& y) { auto r = lsqr(A, b); y = r.x; return r.converged; });
        run("craig", [&](Vector& y) { auto r = craig(A, b); y = r.x; return r.converged; });
        // With f = 1 only the three forms of Hestenes-Stiefel stop before rank 3: they have already converged.
        check(silent.empty() && (f != 1.0 || refused <= 3),
              "header-only methods, data times " + num(f) + ": " + std::to_string(refused) + " of " +
                  std::to_string(methods) + " refuse, wrong in silence:" + (silent.empty() ? " none" : silent));
    }
}

// ---- 2. degenerate integer systems, with the exact rank as reference -------------------------------------
void test_degenerate_systems() {
    Dice dice(1);
    int rank_errors = 0, status_errors = 0, residual_errors = 0, normal_errors = 0, null_errors = 0;
    const int trials = 3000;
    for (int trial = 0; trial < trials; ++trial) {
        const std::size_t m = 1 + std::size_t(dice.below(12)), n = 1 + std::size_t(dice.below(12));
        Matrix A = dice.matrix(m, n, 3);
        if (dice.below(2)) {                                   // low rank
            const std::size_t r = 1 + std::size_t(dice.below(int(std::min(m, n))));
            A = absla::matmul(dice.matrix(m, r, 2), dice.matrix(r, n, 2));
        }
        const bool consistent = dice.below(2) != 0;
        const Vector b = consistent ? absla::matvec(A, dice.vector(n, 3)) : dice.vector(m, 9);
        const std::size_t rank = exact_rank(A);
        const bool solvable = exact_rank(with_column(A, b)) == rank;
        for (Kind kind : {Basic, MinNorm, LeastSquares}) {
            const Answer r = solve(kind, A, b);
            const double size = 1e-9 * (1 + largest(b) + largest(A.data) * largest(r.x));
            Vector e = absla::matvec(A, r.x);
            for (std::size_t i = 0; i < m; ++i) e[i] -= b[i];
            rank_errors += r.rank != absp_int(rank);
            status_errors += r.status != (kind == LeastSquares || solvable ? ABSP_OK : ABSP_INCOMPATIBLE);
            if (solvable) residual_errors += !(largest(e) < size);
            if (kind == LeastSquares) normal_errors += !(largest(absla::matTvec(A, e)) < size * double(m) * (1 + largest(A.data)));
        }
        Vector Z(n * n);
        absp_int found = -1;
        const Vector a = columns(A);
        absp_dnullspace(absp_int(m), absp_int(n), a.data(), absp_int(m), -1, Z.data(), absp_int(n), &found);
        rank_errors += found != absp_int(rank);
        for (std::size_t c = 0; c < n - rank; ++c) {
            const Vector z(Z.begin() + std::ptrdiff_t(c * n), Z.begin() + std::ptrdiff_t((c + 1) * n));
            null_errors += !(largest(absla::matvec(A, z)) < 1e-10 * (1 + largest(z)));
        }
    }
    const std::string name = std::to_string(trials) + " degenerate systems, wrong ";
    check(rank_errors == 0, name + "ranks: " + std::to_string(rank_errors));
    check(status_errors == 0, name + "statuses: " + std::to_string(status_errors));
    check(residual_errors == 0, name + "residuals: " + std::to_string(residual_errors));
    check(normal_errors == 0, name + "least squares: " + std::to_string(normal_errors));
    check(null_errors == 0, name + "null spaces: " + std::to_string(null_errors));
}

// The default tolerance of absp_dsolve and absp_dnullspace must not depend on the units of the unknowns ("A SECOND OPINION"
// in kernels.cpp).  Multiplying rows and columns by powers of 2 is exact, so the rank does not change.
void test_units_of_the_unknowns() {
    auto ranks = [](const Matrix& A, double dep_tol) {        // of the two functions
        const Vector a = columns(A);
        absp_int r = -1;
        absp_dnullspace(absp_int(A.rows), absp_int(A.cols), a.data(), ld(A.rows), dep_tol, nullptr, ld(A.cols), &r);
        return std::pair<absp_int, absp_int>(solve(Basic, A, Vector(A.rows, 1.0), dep_tol).rank, r);
    };
    const std::pair<absp_int, absp_int> one{1, 1}, two{2, 2};
    // The new part of the second row is exact, and 1e-13 of its norm.
    Matrix A(2, 2);
    A(0, 0) = A(1, 0) = 1e13, A(1, 1) = 1;
    check(ranks(A, -1) == two, "units: a large coefficient on another unknown does not hide an equation");
    check(ranks(A, 1e-11) == one, "units: a tolerance given by the caller is applied as it is");
    // Below 1e-15 of its row a coefficient may be the rounding error of the computation that produced the matrix.
    A(0, 0) = A(1, 0) = 1, A(1, 1) = 1e-17;
    check(ranks(A, -1) == one, "units: a column of rounding errors is not a column in small units");
    // Nor can the extreme values of double precision mislead it.
    A(0, 0) = A(1, 0) = 1e300, A(1, 1) = 1e-300;
    check(ranks(A, -1) == one, "units: entries near the limits of double precision");

    Dice dice(77);
    int too_high = 0, too_low = 0;
    const int trials = 4000;
    for (int trial = 0; trial < trials; ++trial) {
        const std::size_t m = 1 + std::size_t(dice.below(20)), n = 1 + std::size_t(dice.below(20));
        const std::size_t r = 1 + std::size_t(dice.below(int(std::min(m, n))));
        Matrix M = absla::matmul(dice.matrix(m, r, 2), dice.matrix(r, n, 2));
        const absp_int rank = absp_int(exact_rank(M));
        for (std::size_t j = 0; j < n; ++j) {
            const int unit = dice.below(41) - 20;
            for (std::size_t i = 0; i < m; ++i) M(i, j) = std::ldexp(M(i, j), unit);
        }
        const auto found = ranks(M, -1);
        too_high += found.first > rank || found.second > rank;
        too_low += found.first < rank || found.second < rank;
    }
    check(too_high == 0 && too_low == 0, "units: " + std::to_string(trials) + " integer systems with unknowns in units from 2^-20 to 2^20, rank too high "
                                             + std::to_string(too_high) + ", too low " + std::to_string(too_low));

    // Graded rows, from 1 to 1e-8, of rank 2n/3: an equation whose new part is noise just above dep_tol was accepted, in
    // about one matrix out of 400.  The certificate examines those equations again when the computation is over.
    std::mt19937 generator(5);
    std::normal_distribution<double> gauss;
    int wrong = 0;
    const int graded = 1500;
    for (int trial = 0; trial < graded; ++trial) {
        const std::size_t size = 90, rank = 60;
        Matrix L(size, rank), R(rank, size);
        for (double& t : L.data) t = gauss(generator);
        for (std::size_t i = 0; i < rank; ++i)
            for (std::size_t j = 0; j < size; ++j) R(i, j) = gauss(generator) * std::pow(10.0, -8.0 * double(i) / double(rank));
        wrong += ranks(absla::matmul(L, R), -1) != std::pair<absp_int, absp_int>(absp_int(rank), absp_int(rank));
    }
    check(wrong == 0, "certificate: " + std::to_string(graded) + " matrices with graded rows, wrong ranks " + std::to_string(wrong));
}

// Random matrices of deficient rank.  In the order given, some equation is almost a combination of the previous
// ones and amplifies the rounding errors of the next: see "the order of the equations" in src/kernels.cpp.
// The tolerance is ten times smaller than the default, so that a few hundred matrices are enough.
void test_hidden_rank() {
    int errors[3] = {0, 0, 0};
    const int trials = 400;
    for (unsigned trial = 0; trial < unsigned(trials); ++trial) {
        const Matrix A = absla::matmul(random_matrix(100, 66, 2 * trial), random_matrix(66, 100, 2 * trial + 1));
        for (Kind kind : {Basic, MinNorm, LeastSquares}) errors[kind] += solve(kind, A, Vector(100), 1e-12).rank != 66;
    }
    for (Kind kind : {Basic, MinNorm, LeastSquares})
        check(errors[kind] == 0, std::to_string(trials) + " matrices 100 x 100 of rank 66, " + kind_name[kind] +
                                     ", wrong ranks: " + std::to_string(errors[kind]));
}

// A starting point far away, and a solution near zero: the rounding errors of the start are no contradiction.
void test_far_start() {
    Matrix A(3, 2);
    A.data = {2, -3, -1, 0, 2, -3};
    const Vector b(3), start{1e6 / 3, -2e6 / 7};
    absla::Options once;
    once.reprojections = 1;
    check(absla::solve_generic(A, b, absla::params::huang(), once, start).compatible, "far start: generic Huang");
    check(absla::solve_limited_memory(A, b, absla::params::huang(), once, start).compatible, "far start: limited memory");
    check(absla::solve_implicit(A, b, {}, start).compatible, "far start: implicit LX");
    check(absla::solve_implicit_blocked(A, b, {}, 24, start).compatible, "far start: blocked implicit LX");
    check(!absla::solve_implicit(A, {0, 0, 1}, {}, start).compatible, "far start: a real contradiction is still found");
    // An equation in small units: its contradiction must not be hidden by the large numbers of another one.
    Matrix S(3, 2);
    S.data = {1, 0, 0, 1e-6, 0, 1e-6};
    check(!absla::solve_generic(S, {1e6, 1e-6, 1.5e-6}, absla::params::huang()).compatible, "contradiction between small equations");
}

// ---- 3. streams whose equations change ---------------------------------------------------------------------
// The equations are integer, so that the reference is exact, whatever happened before.
void test_changing_streams() {
    Dice dice(5);
    int errors = 0, singular = 0, changes = 0;
    for (int trial = 0; trial < 1500; ++trial) {
        const std::size_t n = 1 + std::size_t(dice.below(8));
        Stream s(ABSP_STREAM_EDITABLE, n);
        Matrix A(0, n);
        Vector b;
        auto append = [&](const Vector& a, double beta) {
            Matrix M = A;
            M.data.insert(M.data.end(), a.begin(), a.end());
            ++M.rows;
            const bool is_new = exact_rank(M) == M.rows;
            int added = -1;
            s.add(a, beta, &added);
            if (is_new) A = M, b.push_back(beta);
            return added == int(is_new);
        };
        bool ok = true;
        for (std::size_t i = 0; i < n; ++i) ok = append(dice.vector(n, 3), dice.entry(5)) && ok;
        for (int step = 0; step < 30 && ok; ++step, ++changes) {
            const std::size_t k = A.rows;
            const int what = dice.below(4);
            if (k == 0 || what == 0) {
                ok = append(dice.vector(n, 3), dice.entry(5));
            } else if (what == 1 && k > 1) {
                const std::size_t i = std::size_t(dice.below(int(k)));
                ok = absp_dstream_remove(s.s, absp_int(i)) == 0;
                A.data.erase(A.data.begin() + std::ptrdiff_t(i * n), A.data.begin() + std::ptrdiff_t((i + 1) * n));
                --A.rows;
                b.erase(b.begin() + std::ptrdiff_t(i));
            } else {
                // Replace row i, with a multiple of row j in one case out of three, or change all the rows.
                const std::size_t i = std::size_t(dice.below(int(k))), j = std::size_t(dice.below(int(k)));
                Vector u = absla::unit(k, i), v = dice.vector(n, 3);
                const int kind = dice.below(3);
                if (kind == 0) u = dice.vector(k, 2);
                if (kind == 1) v = times(Vector(A.row(j), A.row(j) + n), dice.entry(2));
                if (kind != 0)
                    for (std::size_t c = 0; c < n; ++c) v[c] -= A(i, c);
                Matrix M = A;
                for (std::size_t r = 0; r < k; ++r)
                    for (std::size_t c = 0; c < n; ++c) M(r, c) += u[r] * v[c];
                if (largest(M.data) > 1e6) break;                     // keep the integers small
                const std::size_t rank = exact_rank(M);
                const bool solvable = exact_rank(with_column(M, b)) == rank;
                absp_int removed = -2;
                const int status = absp_dstream_rank_one(s.s, u.data(), v.data(), &removed);
                singular += rank < k;
                if (rank == k) {
                    ok = status == 0 && removed == -1;
                    A = M;
                } else if (!solvable) {
                    ok = status == ABSP_INCOMPATIBLE;
                } else {
                    ok = status == 0 && removed >= 0;
                    if (!ok) break;
                    A = M;
                    A.data.erase(A.data.begin() + std::ptrdiff_t(removed) * std::ptrdiff_t(n),
                                 A.data.begin() + std::ptrdiff_t(removed + 1) * std::ptrdiff_t(n));
                    --A.rows;
                    b.erase(b.begin() + std::ptrdiff_t(removed));
                    ok = exact_rank(A) == A.rows;
                }
            }
            absp_int rank = -1;
            const Vector x = s.x(&rank);
            Vector e = absla::matvec(A, x);
            for (std::size_t i = 0; i < e.size(); ++i) e[i] -= b[i];
            ok = ok && rank == absp_int(A.rows) && largest(e) < 1e-8 * (1 + largest(b) + largest(A.data) * largest(x));
        }
        errors += !ok;
    }
    check(errors == 0, std::to_string(changes) + " changes of streams, " + std::to_string(singular) +
                           " to a singular matrix, wrong sequences: " + std::to_string(errors));
}

// The case that the random sequences meet seldom: through a matrix with condition number about 1e9 and back.
void test_stream_after_ill_conditioning() {
    const std::size_t n = 4;
    const Matrix A = well_conditioned(n, 3);
    Stream s(ABSP_STREAM_EDITABLE, n);
    for (std::size_t i = 0; i < n; ++i) s.add(Vector(A.row(i), A.row(i) + n), double(i));
    Vector almost(n), back(n), equal(n);
    for (std::size_t c = 0; c < n; ++c) {
        const double target = A(1, c) + 1e-6 * (c == 2);     // row 3 becomes almost equal to row 1
        almost[c] = target - A(3, c);
        back[c] = -almost[c];
        equal[c] = A(1, c) - A(3, c);
    }
    const Vector u = absla::unit(n, 3);
    absp_int removed = -2;
    bool ok = absp_dstream_rank_one(s.s, u.data(), almost.data(), &removed) == 0 && removed == -1;
    ok = ok && absp_dstream_rank_one(s.s, u.data(), back.data(), &removed) == 0 && removed == -1;
    const double error = max_abs_diff(absla::matvec(A, s.x()), {0, 1, 2, 3});
    check(ok && error < 1e-13, "stream: accurate again after an ill-conditioned matrix " + num(error));
    check(absp_dstream_rank_one(s.s, u.data(), equal.data(), nullptr) == ABSP_INCOMPATIBLE, "stream: then two equal rows are recognised");
}

// Z'GZ is exactly zero here, but what is computed is a number of the order of 1e-16.
void test_singular_reduced_matrix() {
    Matrix G(3, 3), C(2, 3);
    G.data = {-6, -4, -1, -4, -2, -3, -1, -3, 2};
    C.data = {0, 0, -3, -3, -1, -2};
    const Vector g{0, 0, 0}, c{0, 2}, cg = columns(G), cc = columns(C);
    Vector p(3), l(2);
    check(absp_dkkt(3, 2, cg.data(), 3, g.data(), cc.data(), 2, c.data(), -1, -1, p.data(), l.data(), nullptr) == ABSP_SINGULAR,
          "dkkt: singular on the null space, hidden by rounding");
    const absla::KktResult r = absla::solve_kkt_null_space(G, g, C, c);
    check(!r.message.empty() && largest(r.p) < 1e6, "solve_kkt_null_space: the same matrix");
}

// The equations fix the last unknown to 0, but the computed null space moves it by 1e-16.
void test_unknown_fixed_by_the_equations() {
    Matrix A(4, 5), C(12, 5);
    A.data = {1, -2, 1, 3, 3, 0, -1, 0, 1, 0, -3, 0, 0, 0, -2, 2, -1, -2, -1, 0};
    C.data = {2, 3, 0, 0, -1, 2, -2, 0, -1, 2, -2, 2, 0, -1, 1, -1, -3, 2, 0, 0, -3, -2, 0, 1, -1, 3, 0, 0, 0, 2,
              0, -2, -2, 3, 0, 2, 0, 0, 1, -3, -1, 2, 0, 1, -2, -1, 2, 0, -1, -2, 0, 0, 0, 0, 2, 0, 0, 0, 0, -2};
    const Vector b{7, 2, -9, 8}, d{0, 10, -10, 3, -3, 9, 4, 6, -7, -5, 0, 0}, a = columns(A), c = columns(C);
    Vector x(5), y(4), z(12);
    double violation = 1;
    const int status = absp_dfeasible(5, 4, 12, a.data(), 4, b.data(), c.data(), 12, d.data(), -1, -1, 0, x.data(), y.data(), z.data(), &violation);
    check(status == 0 && max_abs_diff(x, {3, -2, 0, 0, 0}) < 1e-9, "dfeasible: an unknown fixed by the equations");
    // Same null space, and a matrix G that sees only the fixed unknown: Z'GZ = 0.
    Matrix G(5, 5);
    G(4, 4) = 1;
    Vector p(5);
    check(absp_dkkt(5, 4, G.data.data(), 5, Vector(5).data(), a.data(), 4, b.data(), -1, -1, p.data(), nullptr, nullptr) == ABSP_SINGULAR,
          "dkkt: G vanishes on the null space");
}

// Only the first right-hand side is random, and it does not enter the redundant equation (the last one).
void test_certain_equation_among_random_ones() {
    Matrix A(3, 5), S(3, 3);
    A.data = {6, 2, -4, 0, -2, -3, 0, 0, 0, 0, -2, 0, 0, 0, 0};
    S(0, 0) = 152;
    const Vector b{4, -3, -2}, x1{-2, 0, 3, 0, 0}, a = columns(A), s = columns(S);
    Vector x(5);
    absp_int rank = 0;
    const int status = absp_dstochastic(ABSP_STOCH_MIN_VARIANCE, 3, 5, a.data(), 3, b.data(), s.data(), 3, x1.data(), nullptr, 5,
                                        -1, -1, -1, x.data(), nullptr, 5, nullptr, 5, &rank);
    check(status == 0 && rank == 2, "dstochastic: redundant equation with a certain right-hand side");
}

// These calls ended with ABSP_INTERNAL, which is reserved for defects of the library.
void test_no_internal_error() {
    // absp_dlp: with b = 1e200 and entries of A down to 1e-300 the bounds become zero when they are scaled.
    {
        const double A[15] = {1, 3, 0, 3, 0, -2, -3, 2, 1e-150, -2, -3, -1e-300, 1e-200, -1, -2};
        const double inf = std::numeric_limits<double>::infinity();
        const double b[3] = {1e200, -2, 0}, c[5] = {2, 1e300, 1e-300, 1e-150, 1}, u[5] = {inf, 3, inf, 1, 1};
        Vector x(5);
        const int status = absp_dlp(3, 5, A, 3, b, c, u, 0, 0, x.data(), nullptr, nullptr, nullptr);
        check(status == ABSP_NOT_CONVERGED && std::isnan(x[0]), "dlp: a bound that vanishes when it is scaled");
        bool refused = false;
        try {
            absla::StandardLp lp;
            lp.A = Matrix(1, 1, 1.0), lp.b = {1}, lp.c = {1}, lp.u = {0};
            absla::solve_lp(lp);
        } catch (const std::invalid_argument&) {
            refused = true;
        }
        check(refused, "  a bound equal to zero is still refused");
    }
    auto stochastic = [](int kind, const Matrix& A, const Vector& b, const Matrix& S, const Matrix& C, double tol, Vector& x,
                         absp_int& rank, double* x_cov = nullptr) {
        const absp_int m = absp_int(A.rows), n = absp_int(A.cols);
        const Vector a = columns(A), s = columns(S), c = columns(C);
        x.assign(A.cols, 0.0);
        return absp_dstochastic(kind, m, n, a.data(), m, b.data(), S.rows ? s.data() : nullptr, m, nullptr,
                                C.rows ? c.data() : nullptr, n, tol, -1, -1, x.data(), x_cov, n, nullptr, n, &rank);
    };
    Vector x, y;
    absp_int rank = 0, expected = 0;
    // Small integers, redundant equations and dep_tol = 0: the rounding errors of a redundant equation were divided by.
    // The answer must be that of the default tolerance.
    std::mt19937 g(77);
    std::uniform_int_distribution<int> entry(-3, 3), size(1, 8);
    bool same = true;
    int redundant = 0;
    for (int trial = 0; trial < 4000; ++trial) {
        const std::size_t m = size(g), n = size(g);
        Matrix A(m, n), F(n, n);
        for (double& v : A.data) v = entry(g);
        for (std::size_t j = 0; j < n && m > 1; ++j) A(m - 1, j) = 2 * A(0, j) - (m > 2 ? A(1, j) : 0);
        for (double& v : F.data) v = entry(g);
        Vector w(n);
        for (double& v : w) v = entry(g);
        const int kind = trial % 2 ? ABSP_STOCH_CONDITIONAL : ABSP_STOCH_MIN_VARIANCE;
        const Matrix C = kind ? absla::matmul(F, absla::transpose(F)) : Matrix();
        const Vector b = absla::matvec(A, w);
        const int usual = stochastic(kind, A, b, Matrix(), C, -1, x, expected), zero = stochastic(kind, A, b, Matrix(), C, 0, y, rank);
        same = same && usual == zero && rank == expected && (usual != ABSP_OK || max_abs_diff(x, y) < 1e-6);
        same = same && (kind || usual == ABSP_OK);
        redundant += expected < absp_int(m);
    }
    check(same && redundant > 1000, "dstochastic: small integers and dep_tol = 0");
    // A row whose norm overflows, although its entries do not.
    {
        const int status = stochastic(ABSP_STOCH_MIN_VARIANCE, Matrix(1, 2, 1.7e308), {3.4e10}, Matrix(), Matrix(), -1, x, rank);
        check(status == ABSP_OK && rank == 1 && std::fabs(x[0] * 1e298 - 1) < 1e-9 && x[0] == x[1], "dstochastic: a row of infinite norm");
    }
    // Independent equations  a_i x_i + e_i = a_i:  the solution is (1, 1) with covariance  S_ij / (a_i a_j).
    auto two = [&](double a1, double a2, double s11, double s21, double s12, double s22, Vector& X) {
        Matrix A(2, 2), S(2, 2);
        A(0, 0) = a1, A(1, 1) = a2, S(0, 0) = s11, S(1, 0) = s21, S(0, 1) = s12, S(1, 1) = s22;
        X.assign(4, 0.0);
        return stochastic(ABSP_STOCH_MIN_VARIANCE, A, {a1, a2}, S, Matrix(), -1, x, rank, X.data()) == ABSP_OK && rank == 2 &&
               max_abs_diff(x, {1, 1}) < 1e-12;
    };
    Vector X;
    // A small asymmetry, accepted, that grows when the second equation is scaled.
    check(two(1, 1e-8, 1, 5e-9, 5e-9 + 1e-13, 1e-16, X) && std::fabs(X[1] - 0.5) < 1e-4 && X[1] == X[2],
          "dstochastic: asymmetry within the tolerance");
    // S_21 times one factor overflows, times both it does not.
    check(two(1e-200, 1e200, 1e-300, 1e150, 1e150, 1e300, X) && std::fabs(X[1] * 1e-150 - 1) < 1e-12 && X[1] == X[2],
          "dstochastic: equations in very different units");
    // A variance of 1e600 does not fit in a double: it is infinite, but the mean and the other variance are right.
    check(two(1e-150, 1e-150, 1e300, 1e300, 1e300, 1e300, X) && std::isinf(X[0]) && std::isinf(X[1]), "dstochastic: infinite variances");
}

// ---- 4. constraints: every answer is checked by its own certificate -----------------------------------------
// All the right-hand sides and the linear term are multiplied by `unit`.  The solution is multiplied by the same
// number, and the answer (feasible or not) must not change.
void test_constraints(double unit, unsigned seed, int trials) {
    Dice dice(seed);
    int wrong_points = 0, wrong_proofs = 0, wrong_optima = 0, disagreements = 0, undecided = 0, infeasible = 0;
    for (int trial = 0; trial < trials; ++trial) {
        const std::size_t n = 1 + std::size_t(dice.below(7)), m = std::size_t(dice.below(3)), k = std::size_t(dice.below(14));
        Matrix A = dice.matrix(m, n, 3), C = dice.matrix(k, n, 3);
        Vector b = dice.vector(m, 3), d = dice.vector(k, 3);
        if (dice.below(3)) {                                      // feasible, often with many active constraints
            const Vector x0 = dice.vector(n, 3);
            b = absla::matvec(A, x0), d = absla::matvec(C, x0);
            for (double& t : d) t += dice.below(2) * dice.below(3);
        }
        for (double& t : b) t *= unit;
        for (double& t : d) t *= unit;
        const Vector a = columns(A), c = columns(C);
        const absp_int N = absp_int(n), M = absp_int(m), K = absp_int(k);
        auto violation = [&](const Vector& x) {
            const Vector Ax = absla::matvec(A, x), Cx = absla::matvec(C, x);
            double v = 0;
            for (std::size_t i = 0; i < m; ++i) v = std::max(v, std::fabs(Ax[i] - b[i]));
            for (std::size_t i = 0; i < k; ++i) v = std::max(v, Cx[i] - d[i]);
            return v / (unit + largest(x));
        };
        // A'y + C'z
        auto combination = [&](const Vector& y, const Vector& z) {
            Vector g = absla::matTvec(A, y);
            const Vector h = absla::matTvec(C, z);
            for (std::size_t j = 0; j < n; ++j) g[j] += h[j];
            return g;
        };
        Vector x(n), y(m), z(k);
        const int feasible = absp_dfeasible(N, M, K, a.data(), ld(m), b.data(), c.data(), ld(k), d.data(), -1, -1, 0, x.data(),
                                            y.data(), z.data(), nullptr);
        if (feasible == ABSP_OK) {
            wrong_points += !(violation(x) < 1e-8);
        } else if (feasible == ABSP_INCOMPATIBLE) {
            ++infeasible;
            bool proof = std::fabs(absla::dot(b, y) + absla::dot(d, z) + 1) < 1e-8;
            for (double t : z) proof = proof && t >= 0;
            wrong_proofs += !(proof && largest(combination(y, z)) < 1e-8 * (1 / unit + largest(y) + largest(z)));
        } else {
            ++undecided;
        }
        const Matrix F = dice.matrix(n, n, 2);
        Matrix G = absla::matmul(F, absla::transpose(F));
        for (std::size_t j = 0; j < n; ++j) G(j, j) += trial % 2 ? 1.0 : 0.01;
        Vector g = dice.vector(n, 5);
        for (double& t : g) t *= unit;
        const int optimal = absp_dqp(N, M, K, G.data.data(), N, g.data(), a.data(), ld(m), b.data(), c.data(), ld(k), d.data(), -1,
                                     -1, 0, x.data(), y.data(), z.data(), nullptr);
        disagreements += optimal != feasible;
        if (optimal != ABSP_OK) continue;
        Vector r = combination(y, z);
        const Vector Gx = absla::matvec(G, x), Cx = absla::matvec(C, x);
        const double size = unit + largest(Gx) + largest(y) + largest(z);
        for (std::size_t j = 0; j < n; ++j) r[j] += Gx[j] - g[j];
        bool ok = violation(x) < 1e-8 && largest(r) < 1e-7 * size;
        for (std::size_t i = 0; i < k; ++i) ok = ok && z[i] >= 0 && std::fabs(z[i] * (Cx[i] - d[i])) < 1e-7 * size * (unit + largest(x));
        wrong_optima += !ok;
    }
    char text[32];
    std::snprintf(text, sizeof text, "unit %g: ", unit);
    const std::string name = text + std::to_string(trials) + " sets of constraints (" + std::to_string(infeasible) + " infeasible), ";
    check(wrong_points == 0, name + "wrong points: " + std::to_string(wrong_points));
    check(wrong_proofs == 0, name + "wrong proofs of infeasibility: " + std::to_string(wrong_proofs));
    check(undecided == 0, name + "undecided: " + std::to_string(undecided));
    check(disagreements == 0, name + "dqp and dfeasible disagree: " + std::to_string(disagreements));
    check(wrong_optima == 0, name + "wrong optima: " + std::to_string(wrong_optima));
}

// The two problems of issue #40, which 2.1.0 answered wrongly with a success from about s = 1e-10 down.
void test_very_small_constraints() {
    for (double s : {1.0, 1e-6, 1e-10, 1e-12, 1e-20, 1e-100, 1e100}) {
        char unit[32];
        std::snprintf(unit, sizeof unit, " (s = %g)", s);
        const Vector c{1, -1}, d{-s, -s};                         // x <= -s and x >= s
        Vector x(1), z(2);
        check(absp_dfeasible(1, 0, 2, nullptr, 1, nullptr, c.data(), 2, d.data(), -1, -1, 0, x.data(), nullptr, z.data(),
                             nullptr) == ABSP_INCOMPATIBLE && std::fabs(absla::dot(d, z) + 1) < 1e-12,
              std::string("dfeasible: impossible constraints") + unit);
        const Vector G{1, 0, 0, 1}, g{2 * s, s}, row{1, 1};        // the point nearest to (2s, s) with x + y <= s
        Vector p(2);
        check(absp_dqp(2, 0, 1, G.data(), 2, g.data(), nullptr, 1, nullptr, row.data(), 1, &s, -1, -1, 0, p.data(), nullptr,
                       nullptr, nullptr) == ABSP_OK && std::fabs(p[0] - s) < 1e-14 * s && std::fabs(p[1]) < 1e-14 * s,
              std::string("dqp: nearest point") + unit);
    }
}

// ---- 5. linear programs: optimum, no feasible point, no minimum ----------------------------------------------
// Small random programs, often infeasible or unbounded.  Each of the three answers is checked by its own proof.
void test_linear_programs(double unit, unsigned seed, int trials) {
    Dice dice(seed);
    int optimal = 0, infeasible = 0, unbounded = 0, undecided = 0, wrong = 0;
    for (int trial = 0; trial < trials; ++trial) {
        const std::size_t n = 2 + std::size_t(dice.below(8)), m = 1 + std::size_t(dice.below(int(n)));
        const Matrix A = dice.matrix(m, n, 3);
        Vector b = dice.vector(m, 4), c = dice.vector(n, 4), u(n, std::numeric_limits<double>::infinity());
        if (dice.below(3)) {                                      // feasible: b = A x0 with x0 >= 0
            Vector x0 = dice.vector(n, 3);
            for (double& t : x0) t = std::fabs(t);
            b = absla::matvec(A, x0);
        }
        for (double& t : u)
            if (dice.below(4) == 0) t = 3 + dice.below(3);
        for (double& t : b) t *= unit;
        for (double& t : u) t *= unit;
        // A program with b = 0 and no upper bounds contains no number that gives the size of x.
        bool sized = largest(b) > 0;
        for (double t : u) sized = sized || std::isfinite(t);
        const double size = sized ? unit : 1.0;
        const Vector a = columns(A);
        Vector x(n), y(m);
        double value = 0;
        const int status = absp_dlp(absp_int(m), absp_int(n), a.data(), absp_int(m), b.data(), c.data(), u.data(), 0, 0, x.data(),
                                    y.data(), &value, nullptr);
        const Vector g = absla::matTvec(A, y), Ax = absla::matvec(A, x);
        bool ok = true;
        if (status == ABSP_OK) {                                  // feasible, and no gap with the dual objective
            ++optimal;
            double dual = absla::dot(b, y);
            for (std::size_t i = 0; i < m; ++i) ok = ok && std::fabs(Ax[i] - b[i]) < 1e-5 * (size + largest(x));
            for (std::size_t j = 0; j < n; ++j) {
                ok = ok && x[j] >= 0 && x[j] <= u[j] * (1 + 1e-6);
                if (std::isfinite(u[j])) dual -= u[j] * std::max(g[j] - c[j], 0.0);
                else ok = ok && g[j] - c[j] < 1e-5 * (1 + largest(y));
            }
            ok = ok && std::fabs(dual - value) < 1e-4 * (size + std::fabs(value) + largest(x));
        } else if (status == ABSP_INCOMPATIBLE) {
            ++infeasible;
            double proof = absla::dot(b, y);
            for (std::size_t j = 0; j < n; ++j) {
                if (std::isfinite(u[j])) proof -= u[j] * std::max(g[j], 0.0);
                else ok = ok && g[j] < 1e-9 * largest(y);
            }
            ok = ok && std::fabs(proof - 1) < 1e-8;
        } else if (status == ABSP_UNBOUNDED) {
            ++unbounded;
            for (std::size_t j = 0; j < n; ++j) ok = ok && x[j] >= 0 && (x[j] == 0 || !std::isfinite(u[j]));
            ok = ok && largest(Ax) < 1e-9 * largest(x) && std::fabs(absla::dot(c, x) + 1) < 1e-9;
            // and the constraints have a solution
            Matrix C(2 * n, n);
            Vector d(2 * n), p(n);
            for (std::size_t j = 0; j < n; ++j) {
                C(j, j) = -1, C(n + j, j) = std::isfinite(u[j]) ? 1 : 0;
                if (std::isfinite(u[j])) d[n + j] = u[j];
            }
            const Vector cc = columns(C);
            ok = ok && absp_dfeasible(absp_int(n), absp_int(m), absp_int(2 * n), a.data(), absp_int(m), b.data(), cc.data(),
                                      absp_int(2 * n), d.data(), -1, -1, 0, p.data(), nullptr, nullptr, nullptr) == ABSP_OK;
        } else {
            ++undecided;
        }
        wrong += !ok;
    }
    char text[160];
    std::snprintf(text, sizeof text, "unit %g: %d linear programs (%d optimal, %d infeasible, %d unbounded), ", unit, trials, optimal,
                  infeasible, unbounded);
    check(wrong == 0, std::string(text) + "wrong answers: " + std::to_string(wrong));
    check(undecided == 0, std::string(text) + "undecided: " + std::to_string(undecided));
}

// Constraints that all pass through the origin, so x = 0 always satisfies them, and G with condition number about
// 1e8.  The unconstrained minimum is far away; its rounding errors must not make the constraints look impossible.
void test_ill_conditioned_objective() {
    Dice dice(3);
    std::normal_distribution<double> normal;
    int not_solved = 0, wrong = 0;
    for (int trial = 0; trial < 500; ++trial) {
        const std::size_t n = 2 + std::size_t(dice.below(8)), k = n + std::size_t(dice.below(int(3 * n)));
        Matrix F(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) F(i, j) = normal(dice.g) * std::pow(1e-4, double(j) / double(n - 1));
        const Matrix G = absla::matmul(F, absla::transpose(F)), C = dice.matrix(k, n, 3);
        Vector g(n), x(n);
        for (double& t : g) t = normal(dice.g);
        const absp_int N = absp_int(n), K = absp_int(k);
        const Vector c = columns(C), d(k);
        const int status = absp_dqp(N, 0, K, G.data.data(), N, g.data(), nullptr, 1, nullptr, c.data(), K, d.data(), -1, -1, 0,
                                    x.data(), nullptr, nullptr, nullptr);
        not_solved += status != ABSP_OK;
        const Vector Cx = absla::matvec(C, x);
        for (double t : Cx) wrong += status == ABSP_OK && t > 1e-8 * (1 + largest(x));
    }
    check(not_solved == 0, "dqp, ill-conditioned G: solvable problems refused: " + std::to_string(not_solved) + " of 500");
    check(wrong == 0, "dqp, ill-conditioned G: violated constraints: " + std::to_string(wrong));
}

// The sixth inequality depends on the equations, and the rounding errors it left in the workspace were added to the
// next row, which is zero.  The system is impossible because of the zero row; the answer was "not converged".
void test_zero_row_after_a_dependent_one() {
    Matrix A(2, 3), C(8, 3);
    A.data = {-1, 1, 1, 3, -1, 2};
    C.data = {-3, -3, -1, 1, 1, 0, 0, 0, 0, -1, -1, 2, 3, -2, 0, 3, -1, 2, 0, 0, 0, 0, 0, -1};
    const Vector a = columns(A), c = columns(C), b{-3, 0}, d{-2, 0, 0, -1, 0, 2, -2, -1};
    Vector x(3), z(8);
    const int status = absp_dfeasible(3, 2, 8, a.data(), 2, b.data(), c.data(), 8, d.data(), -1, -1, 0, x.data(), nullptr,
                                      z.data(), nullptr);
    check(status == ABSP_INCOMPATIBLE, "dfeasible: zero row after a dependent one");
}

// A x = b, x >= 0 has the solution below.  The equations fix x_3 = 0, but the test for this compared one rounding error
// with another; the answer was "impossible", with a proof made of numbers of the order of 1e15.
void test_false_proof() {
    Matrix A(4, 6);
    A.data = {-0.68658904796903919, 1.4564753151219703, 1, 0, 0, -1.189207115002721,
              0.97098354341464699, 0.6865890479690393, 0, 1, -1.0000000000000002, -0.84089641525371472,
              1.4564753151219703, 0, 0, 0, 0, 0,
              0, 0, 0, 0, -0.59171024792863769, 0};
    const Vector b{0, 0, 0, -1}, none(6), a = columns(A), c = times(columns(Matrix::identity(6)), -1);
    Vector x(6);
    const int status = absp_dfeasible(6, 4, 6, a.data(), 4, b.data(), c.data(), 6, none.data(), -1, -1, 0, x.data(), nullptr,
                                      nullptr, nullptr);
    const Vector Ax = absla::matvec(A, x);
    check(status == ABSP_OK && max_abs_diff(Ax, b) < 1e-12 && *std::min_element(x.begin(), x.end()) > -1e-9,
          "dfeasible: solvable system declared impossible (status " + std::to_string(status) + ")");
}

// atan(x) = 0 from x = 5: Newton's steps grow without limit unless they are halved.  With one unknown every
// nonlinear ABS method is Newton's.
void test_step_halving() {
    absla::NonlinearSystem s;
    s.n = 1;
    s.f = [](std::size_t, const Vector& x) { return std::atan(x[0]); };
    s.grad = [](std::size_t, const Vector& x, double* g) { g[0] = 1 / (1 + x[0] * x[0]); };
    absla::NonlinearOptions plain, halved;
    halved.line_search = true;
    using absla::NonlinearMethod;
    for (NonlinearMethod m : {NonlinearMethod::Huang, NonlinearMethod::ImplicitLU, NonlinearMethod::Newton}) {
        const auto r = absla::solve_nonlinear(s, {5}, m, halved);
        check(!absla::solve_nonlinear(s, {5}, m, plain).converged && r.converged && r.stats.halvings > 0,
              std::string("step halving: ") + absla::to_string(m));
    }
    absla::MultistepOptions one_sweep;
    one_sweep.extra_steps = 0;          // a second sweep with the slope of the first goes the wrong way here
    const auto r = absla::solve_multistep(s, {5}, one_sweep, halved);
    check(r.converged && r.stats.halvings > 0, "step halving: multistep method");
}

// Sizes whose product does not fit in 64 bits must not become a small allocation.
void test_sizes() {
    bool refused = false;
    try {
        const Matrix A(std::numeric_limits<std::size_t>::max() / 2 + 2, 2);
    } catch (const std::length_error&) {
        refused = true;
    }
    check(refused, "matrix whose size overflows is refused");
}

}  // namespace

int main() {
    test_units();
    test_linear_programming_units();
    test_header_methods();
    test_degenerate_systems();
    test_hidden_rank();
    test_units_of_the_unknowns();
    test_far_start();
    test_changing_streams();
    test_stream_after_ill_conditioning();
    test_singular_reduced_matrix();
    test_unknown_fixed_by_the_equations();
    test_certain_equation_among_random_ones();
    test_no_internal_error();
    test_constraints(1, 9, 2000);
    test_constraints(1e-12, 10, 2000);
    test_constraints(1e-100, 11, 1000);
    test_constraints(1e100, 12, 1000);
    test_very_small_constraints();
    test_ill_conditioned_objective();
    test_zero_row_after_a_dependent_one();
    test_linear_programs(1, 21, 2000);
    test_linear_programs(1e-12, 22, 1000);
    test_linear_programs(1e100, 23, 1000);
    test_false_proof();
    test_step_halving();
    test_sizes();
    // Implicit LX with column pivoting: the new part of row 2 is just above the tolerance as a whole, but each of its
    // entries is below.  It is a new equation, not a breakdown.
    {
        absla::Matrix A(3, 400);
        A(0, 0) = A(1, 0) = A(2, 1) = 1.0;
        for (std::size_t j = 1; j < 400; ++j) A(1, j) = 8e-13;
        absla::ImplicitOptions o;
        o.dep_tol = 1e-11;
        const auto r = absla::solve_implicit(A, {1.0, 1.0, 5.0}, o);
        check(r.compatible && r.rank == 3 && std::fabs(r.x[1] - 5.0) < 1e-12, "implicit LX: a small new part spread over many columns is not a breakdown");
    }
    return finish();
}
