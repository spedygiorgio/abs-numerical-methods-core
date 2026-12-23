// test_banded.cpp - banded and tridiagonal systems (banded.hpp), checked against the dense implicit LX.
#include "testing.hpp"
using namespace absla;
using namespace testing;

namespace {

BandMatrix random_band(std::size_t m, std::size_t n, std::size_t kl, std::size_t ku, std::mt19937& g, bool integer = false) {
    std::uniform_real_distribution<double> d(-1, 1);
    BandMatrix A(m, n, kl, ku);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = A.first(i); j < A.last(i); ++j) A(i, j) = integer ? std::round(1.4 * d(g)) : d(g);
    return A;
}
Matrix dense(const BandMatrix& A) {
    Matrix D(A.rows, A.cols);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = A.first(i); j < A.last(i); ++j) D(i, j) = A(i, j);
    return D;
}
double distance(const Vector& a, const Vector& b) {
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s = std::max(s, std::fabs(a[i] - b[i]));
    return s;
}
double largest(const Vector& a) { return distance(a, Vector(a.size(), 0.0)); }

// Square matrices of all the shapes: the solution is the known one within the accuracy of the dense LU with pivots.
void test_square() {
    std::mt19937 g(1);
    double worst = 0, residual = 0;
    std::size_t wrong = 0, runs = 0;
    for (; runs < 2000; ++runs) {
        const std::size_t n = 1 + g() % 40, kl = g() % 7, ku = g() % 7;
        BandMatrix A = random_band(n, n, kl, ku, g);
        for (std::size_t i = 0; i < n; ++i)
            if (kl == 0 || ku == 0 || n == 1) A(i, i) += A(i, i) > 0 ? 1 : -1;   // triangular: a small diagonal would be ill-conditioned
        const Vector x = random_vector(n, (unsigned)runs), b = matvec(A, x);
        const BandedResult r = solve_banded(A, b);
        const ImplicitResult full = solve_implicit(dense(A), b);
        wrong += r.rank != n || full.rank != n || !r.compatible;
        if (r.rank < n) continue;
        residual = std::max(residual, distance(matvec(A, r.x), b) / largest(r.x));
        worst = std::max(worst, distance(r.x, x) / (1e-15 + distance(full.x, x)));
    }
    check(wrong == 0, std::to_string(runs) + " random band matrices: full rank");
    check(residual < 1e-12, "largest residual " + num(residual));
    check(worst < 1e4, "error against the dense implicit LX: at most " + num(worst) + " times");
}

// Any shape, small integers: many redundant equations.  Rank and compatibility as in the dense method.
void test_dependent() {
    std::mt19937 g(2);
    std::size_t rank = 0, compatible = 0, wrong = 0, deficient = 0, runs = 0;
    for (; runs < 6000; ++runs) {
        const std::size_t m = 1 + g() % 30, n = 1 + g() % 30, kl = g() % 5, ku = g() % 5;
        const BandMatrix A = random_band(m, n, kl, ku, g, true);
        Vector b = matvec(A, random_vector(n, (unsigned)runs));
        const bool spoiled = g() % 2;
        if (spoiled) b[g() % m] += 1;
        ImplicitOptions o;
        o.dep_tol = 1e-11;
        const ImplicitResult full = solve_implicit(dense(A), b, o);
        const BandedResult r = solve_banded(A, b);
        compatible += r.compatible != full.compatible;
        if (!full.compatible) continue;
        deficient += full.rank < std::min(m, n);
        rank += r.rank != full.rank || r.dependent_rows != full.dependent_rows;
        wrong += distance(matvec(A, r.x), b) > 1e-9 * (1 + largest(r.x));
    }
    check(deficient > 1000, std::to_string(deficient) + " compatible systems of deficient rank out of " + std::to_string(runs));
    check(rank == 0, "same rank and same redundant equations as the dense method");
    check(compatible == 0, "same answer about compatibility");
    check(wrong == 0, "the solutions satisfy all the equations");
}

void test_tridiagonal() {
    std::mt19937 g(3);
    double worst = 0, residual = 0;
    std::size_t rank = 0, singular = 0;
    for (int run = 0; run < 6000; ++run) {
        const std::size_t n = 1 + g() % 30;
        const BandMatrix A = random_band(n, n, 1, 1, g, run % 2);
        Vector l(n - 1), d(n), u(n - 1);
        for (std::size_t i = 0; i < n; ++i) {
            d[i] = A(i, i);
            if (i + 1 < n) l[i] = A(i + 1, i), u[i] = A(i, i + 1);
        }
        const Vector b = matvec(A, random_vector(n, (unsigned)run));
        const BandedResult t = solve_tridiagonal(l, d, u, b), r = solve_banded(A, b);
        rank += t.rank != r.rank || !t.compatible;
        singular += t.rank < n;
        residual = std::max(residual, distance(matvec(A, t.x), b) / (1 + largest(t.x)));
        if (t.rank == n) worst = std::max(worst, distance(matvec(A, t.x), b) / (1e-15 + distance(matvec(A, r.x), b)));
    }
    check(rank == 0 && singular > 500, "tridiagonal: same rank as solve_banded, " + std::to_string(singular) + " singular matrices");
    check(residual < 1e-9, "tridiagonal: largest residual " + num(residual));
    // A zero diagonal: impossible without pivots.
    const Vector x = {1, 2, 3, 4};
    const BandedResult z = solve_tridiagonal({1, 1, 1}, {0, 0, 0, 0}, {1, 1, 1}, {2, 4, 6, 3});
    check(z.rank == 4 && distance(z.x, x) == 0.0, "tridiagonal with a zero diagonal");
}

void test_large_and_wrong_input() {
    const std::size_t n = 200000;                            // the dense window: 11 x 6 numbers
    BandMatrix A(n, n, 5, 5);
    std::mt19937 g(4);
    A = random_band(n, n, 5, 5, g);
    for (std::size_t i = 0; i < n; ++i) A(i, i) += 6;
    const Vector x = random_vector(n, 5);
    const BandedResult r = solve_banded(A, matvec(A, x));
    check(r.rank == n && distance(r.x, x) < 1e-14, "n = 200000, band 5 + 5, error " + num(distance(r.x, x)));
    int refused = 0;
    try { solve_banded(A, Vector(3)); } catch (const std::invalid_argument&) { ++refused; }
    A(7, 7) = std::nan("");
    try { solve_banded(A, x); } catch (const std::invalid_argument&) { ++refused; }
    try { solve_tridiagonal({1}, {1, std::nan("")}, {1}, {1, 1}); } catch (const std::invalid_argument&) { ++refused; }
    try { solve_tridiagonal({}, {1, 1}, {1}, {1, 1}); } catch (const std::invalid_argument&) { ++refused; }
    check(refused == 4, "wrong sizes and NaN refused");
    check(solve_banded(BandMatrix(0, 0, 1, 1), {}).rank == 0 && solve_tridiagonal({}, {}, {}, {}).rank == 0, "empty systems");
    const BandedResult below = solve_banded(BandMatrix(5, 2, 1, 1), {0, 0, 0, 0, 1});
    check(!below.compatible && below.dependent_rows.back() == 4, "0 = 1 below the last column");
}

}  // namespace

int main() {
    test_square();
    test_dependent();
    test_tridiagonal();
    test_large_and_wrong_input();
    return finish();
}
