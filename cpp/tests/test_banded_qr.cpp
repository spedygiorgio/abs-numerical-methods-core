// test_banded_qr.cpp - least squares and minimum norm solutions of band and staircase systems (banded_qr.hpp).
//
// The checks use the properties that define the solution, and the dense Householder QR of testing.hpp:
//   least squares:   A^T (A x - b) = 0;    minimum norm:   A x = b;    both: x is a combination of the rows of A.
#include "testing.hpp"
using namespace absla;
using namespace testing;

namespace {

// Kinds: band, staircase with several rows for each column (or the transposed), any pattern.
SparseMatrix random_staircase(std::size_t m, std::size_t n, std::mt19937& g, bool integer) {
    std::uniform_real_distribution<double> d(-1, 1);
    const std::size_t width = 1 + g() % 7, kind = g() % 4;
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    for (std::size_t i = 0; i < m; ++i) {
        const std::size_t first = kind == 3 ? g() % n : i * n / m;           // 3: the rows in any order
        for (std::size_t j = first; j < std::min(n, first + width); ++j) {
            const double v = integer ? std::round(1.4 * d(g)) : d(g);
            if (kind == 2 && j == first && g() % 3 == 0) continue;           // holes
            t.emplace_back(i, j, v);
        }
        if (kind == 3 && g() % 8 == 0) t.emplace_back(i, g() % n, integer ? 1.0 : d(g));   // far from the others, perhaps repeated
    }
    return SparseMatrix::from_triplets(m, n, t);
}
double largest(const Vector& a) {
    double s = 0;
    for (double t : a) s = std::max(s, std::fabs(t));
    return s;
}
// The part of x orthogonal to the rows of A, with the dense algorithm of Huang with reprojection.
double outside(const Matrix& A, const Vector& x) {
    Matrix N = A;
    const Vector near = huang_min_norm(N, matvec(A, x)).x;                   // projection of x on the space of the rows
    return max_abs_diff(near, x);
}

void random_problems(bool integer) {
    std::mt19937 g(integer ? 11 : 7);
    double worst_ls = 0, worst_mn = 0, worst_out = 0, worst_res = 0;
    std::size_t deficient = 0, wrong_rank = 0, wrong_verdict = 0, incompatible = 0, runs = 4000;
    for (std::size_t run = 0; run < runs; ++run) {
        const std::size_t m = 1 + g() % 40, n = 1 + g() % 40;
        const SparseMatrix S = random_staircase(m, n, g, integer);
        const Matrix A = S.to_dense();
        const Vector b = random_vector(m, (unsigned)run), x0 = random_vector(n, (unsigned)run + 1), c = matvec(A, x0);
        const ImplicitResult full = solve_implicit(A, c);
        deficient += full.rank < std::min(m, n);
        // ---- least squares
        const BandedQrResult ls = least_squares_banded(S, b);
        Vector r = matvec(A, ls.x);
        for (std::size_t i = 0; i < m; ++i) r[i] -= b[i];
        const double size = 1 + largest(ls.x);
        // ---- minimum norm
        const BandedQrResult mn = minimum_norm_banded(S, c);
        const Vector e = matvec(A, mn.x);
        wrong_verdict += !mn.compatible;
        wrong_rank += mn.rank != full.rank || ls.rank != full.rank;
        if (!integer && full.rank < std::min(m, n)) continue;                // of real numbers: only almost singular
        worst_ls = std::max(worst_ls, largest(matTvec(A, r)) / size);
        worst_res = std::max(worst_res, std::fabs(norm(r) - ls.residual_norm) / size);
        worst_mn = std::max(worst_mn, max_abs_diff(e, c));
        if (integer) worst_out = std::max({worst_out, outside(A, ls.x) / size, outside(A, mn.x)});
        if (integer && full.rank < m) {
            const bool holds = ls.residual_norm < 1e-9;
            ++incompatible;
            wrong_verdict += minimum_norm_banded(S, b).compatible != holds;
        }
    }
    const std::string kind = integer ? "integer matrices: " : "real matrices: ";
    std::printf("      %zu systems, %zu of deficient rank, %zu with redundant equations\n", runs, deficient, incompatible);
    // Triangular bands of random real numbers are often almost singular without a small pivot: there the rank is a matter of tolerance.
    if (integer) check(wrong_rank == 0, kind + "rank of the dense method (" + std::to_string(wrong_rank) + " differ)");
    // A pivot below dep_tol = 1e-11 is put to zero: the errors can be of that size.
    check(worst_ls < 1e-11, kind + "least squares, A^T (A x - b) at most " + num(worst_ls));
    check(worst_res < 1e-10, kind + "norm of the residual, error at most " + num(worst_res));
    check(worst_mn < 1e-10, kind + "minimum norm, A x - b at most " + num(worst_mn));
    check(wrong_verdict == 0, kind + "compatible or not (" + std::to_string(wrong_verdict) + " wrong)");
    if (integer) check(worst_out < 1e-8, kind + "x in the space of the rows, distance at most " + num(worst_out));
}

// Real numbers, with proportional rows and columns, more rows than columns and the contrary.  Here the first rows, or columns, are often
// ill-conditioned, and the rounding errors of a dependent one look like something new (see THE RANK in banded_qr.hpp).  If x is the least
// squares solution of minimum norm, it is also the solution of minimum norm of  A y = A x : the two methods must agree.
void test_dependent() {
    std::mt19937 g(17);
    std::uniform_real_distribution<double> d(-1.4, 1.4);
    std::size_t wrong = 0, runs = 0;
    for (; runs < 3000; ++runs) {
        const std::size_t shapes[][2] = {{60, 25}, {25, 60}, {200, 30}, {30, 200}};
        const std::size_t m = shapes[runs % 4][0], n = shapes[runs % 4][1], width = 6;
        Matrix A(m, n);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = i * n / m; j < std::min(n, i * n / m + width); ++j) A(i, j) = d(g);
        if (runs % 8 >= 4) {
            for (std::size_t j = 3; j < n; j += 7)
                for (std::size_t i = 0, t = g(); i < m; ++i) A(i, j) = A(i, j - 1) * (1.0 + double(t % 7) / 9);
            for (std::size_t i = 3; i < m; i += 7)
                for (std::size_t j = 0, t = g(); j < n; ++j) A(i, j) = A(i - 1, j) * (1.0 + double(t % 7) / 9);
        }
        const SparseMatrix S = SparseMatrix::from_dense(A);
        const BandedQrResult ls = least_squares_banded(S, random_vector(m, (unsigned)runs)), mn = minimum_norm_banded(S, matvec(A, ls.x));
        wrong += ls.rank != mn.rank || max_abs_diff(ls.x, mn.x) > 1e-6 * (1 + largest(ls.x));
    }
    check(wrong <= 2, "proportional rows and columns: the two methods agree (" + std::to_string(wrong) + " of " + std::to_string(runs) + " do not)");
}

// Smoothing of 20,000 points by a piecewise linear function with 2,000 nodes: the exact function is recovered.
void test_spline() {
    const std::size_t m = 20000, n = 2000;
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    Vector x0 = random_vector(n, 5), b(m);
    for (std::size_t i = 0; i < m; ++i) {
        const double s = double(i) / double(m - 1) * double(n - 1);
        const std::size_t j = std::min<std::size_t>(std::size_t(s), n - 2);
        t.emplace_back(i, j, 1 - (s - double(j))), t.emplace_back(i, j + 1, s - double(j));
        b[i] = (1 - (s - double(j))) * x0[j] + (s - double(j)) * x0[j + 1];
    }
    const BandedQrResult r = least_squares_banded(SparseMatrix::from_triplets(m, n, t), b);
    check(r.rank == n && max_abs_diff(r.x, x0) < 1e-13 && r.residual_norm < 1e-12, "piecewise linear fit, error " + num(max_abs_diff(r.x, x0)));
}

// A matrix with cond(A) = 1e7: the error must be of the order of cond(A) eps, not of its square (1e-2).
void test_ill_conditioned() {
    const std::size_t n = 200;
    std::mt19937 g(3);
    std::uniform_real_distribution<double> d(-1, 1);
    std::vector<std::tuple<std::size_t, std::size_t, double>> t, u;
    for (std::size_t i = 0; i < n; ++i) {
        // Pairs of almost equal rows.
        for (std::size_t j = 0; j < 4; ++j) {
            const double v = d(g);
            t.emplace_back(2 * i, 4 * i + j, v), t.emplace_back(2 * i + 1, 4 * i + j, v + 1e-7 * d(g));
        }
    }
    const SparseMatrix A = SparseMatrix::from_triplets(2 * n, 4 * n, t), T = detail::transpose(A);
    const Vector y = random_vector(2 * n, 1), x = matvec(T, y);               // in the space of the rows
    const BandedQrResult mn = minimum_norm_banded(A, matvec(A, x)), ls = least_squares_banded(T, matvec(T, y));
    check(mn.rank == 2 * n && max_abs_diff(mn.x, x) < 1e-7, "cond 1e7: minimum norm, error " + num(max_abs_diff(mn.x, x)));
    check(ls.rank == 2 * n && max_abs_diff(ls.x, y) < 1e-7, "cond 1e7: least squares, error " + num(max_abs_diff(ls.x, y)));
}

void test_special() {
    SparseMatrix zero;
    zero.rows = 3, zero.cols = 2, zero.row_ptr = {0, 0, 0, 0};
    const BandedQrResult r = least_squares_banded(zero, {3, 0, 4});
    check(r.rank == 0 && r.x == Vector(2, 0.0) && std::fabs(r.residual_norm - 5) < 1e-15, "zero matrix, least squares");
    check(!minimum_norm_banded(zero, {3, 0, 4}).compatible && minimum_norm_banded(zero, {0, 0, 0}).compatible, "zero matrix, minimum norm");
    SparseMatrix empty;
    check(least_squares_banded(empty, {}).x.empty() && minimum_norm_banded(empty, {}).x.empty(), "empty matrix");
    bool refused = false;
    try { least_squares_banded(zero, {1}); } catch (const std::invalid_argument&) { refused = true; }
    SparseMatrix bad = SparseMatrix::from_triplets(1, 1, {{0, 0, NAN}});
    try { least_squares_banded(bad, {1}); refused = false; } catch (const std::invalid_argument&) {}
    check(refused, "wrong size and NaN refused");
    // Columns of very different size have the same rank and an exact solution.
    const SparseMatrix units = SparseMatrix::from_triplets(3, 2, {{0, 0, 1e-200}, {1, 0, 1e-200}, {1, 1, 1e150}, {2, 1, 1e150}});
    const BandedQrResult s = least_squares_banded(units, {1, 2, 1});
    check(s.rank == 2 && std::fabs(s.x[0] * 1e-200 - 1) < 1e-14 && std::fabs(s.x[1] * 1e150 - 1) < 1e-14, "columns of very different size");
}

}  // namespace

int main() {
    random_problems(false);
    random_problems(true);
    test_dependent();
    test_spline();
    test_ill_conditioned();
    test_special();
    return finish();
}
