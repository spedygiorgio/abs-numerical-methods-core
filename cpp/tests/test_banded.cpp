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

// ---- bordered band matrices ------------------------------------------------------------------------------------------
BorderedBandMatrix random_bordered(std::size_t m, std::size_t n, std::size_t kl, std::size_t ku, std::size_t q, std::size_t p,
                                   std::mt19937& g, bool integer) {
    std::uniform_real_distribution<double> d(-1, 1);
    const auto value = [&] { return integer ? std::round(1.2 * d(g)) : d(g); };
    BorderedBandMatrix A(m, n, kl, ku, q, p);
    A.band = random_band(m - q, n - p, kl, ku, g, integer);
    for (double& t : A.last_cols.data) t = value();
    for (double& t : A.last_rows.data) t = value();
    return A;
}
Matrix dense(const BorderedBandMatrix& A) {
    Matrix D(A.rows(), A.cols());
    for (std::size_t i = 0; i < A.band.rows; ++i) {
        for (std::size_t j = A.band.first(i); j < A.band.last(i); ++j) D(i, j) = A.band(i, j);
        for (std::size_t e = 0; e < A.last_cols.cols; ++e) D(i, A.band.cols + e) = A.last_cols(i, e);
    }
    for (std::size_t t = 0; t < A.last_rows.rows; ++t)
        for (std::size_t j = 0; j < D.cols; ++j) D(A.band.rows + t, j) = A.last_rows(t, j);
    return D;
}

// Any shape and rank, with small integers and with real numbers: rank, redundant equations and compatibility as in the
// dense method; and the version that asks for the rows gives exactly the same numbers.
void test_bordered() {
    std::mt19937 g(7);
    std::size_t rank = 0, compatible = 0, wrong = 0, deficient = 0, different = 0, runs = 0, full_rank = 0;
    double worst = 0;
    for (; runs < 20000; ++runs) {
        const std::size_t m = 1 + g() % 25, n = 1 + g() % 25, kl = g() % 5, ku = g() % 5;
        const std::size_t q = std::min<std::size_t>(m, g() % 4), p = std::min<std::size_t>(n, g() % 4);
        const bool integer = runs % 4 != 0;
        const BorderedBandMatrix A = random_bordered(m, n, kl, ku, q, p, g, integer);
        const Matrix D = dense(A);
        Vector b = matvec(A, random_vector(n, (unsigned)runs));
        if (distance(b, matvec(D, random_vector(n, (unsigned)runs))) > 1e-13) ++wrong;
        if (g() % 2) b[g() % m] += 1;
        ImplicitOptions o;
        o.dep_tol = 1e-11;
        const ImplicitResult full = solve_implicit(D, b, o);
        const BandedResult r = solve_bordered(A, b);
        const BandShape shape{m, n, kl, ku, q, p};
        // garbage in the places that must be ignored
        const BandedResult s = solve_banded_rows(shape, [&](std::size_t i, double* a) {
            for (std::size_t j = 0; j < n; ++j) a[j] = D(i, j) != 0.0 || i >= m - q || j >= n - p || A.band.inside(i, j) ? D(i, j) : 1e99;
        }, b);
        different += s.x != r.x || s.rank != r.rank || s.compatible != r.compatible || s.dependent_rows != r.dependent_rows;
        compatible += r.compatible != full.compatible;
        if (!full.compatible) continue;
        deficient += full.rank < std::min(m, n);
        rank += r.rank != full.rank || r.dependent_rows != full.dependent_rows;
        // The residual of the dense method: an ill-conditioned matrix with more rows than columns can have a larger one.
        wrong += distance(matvec(A, r.x), b) > 1e-9 * (1 + largest(r.x)) + 2 * distance(matvec(D, full.x), b);
        if (!integer && m == n && r.rank == n) {
            ++full_rank;
            worst = std::max(worst, distance(matvec(D, r.x), b) / (1e-13 * (1 + largest(r.x))));
        }
    }
    check(deficient > 1000, "bordered: " + std::to_string(deficient) + " compatible systems of deficient rank out of " + std::to_string(runs));
    check(rank == 0, "bordered: same rank and same redundant equations as the dense method, differences " + std::to_string(rank));
    check(compatible == 0, "bordered: same answer about compatibility, differences " + std::to_string(compatible));
    check(wrong == 0, "bordered: the solutions satisfy all the equations");
    check(different == 0, "bordered: with the rows one at a time the same result, bit by bit");
    check(full_rank > 50 && worst < 100, "bordered: " + std::to_string(full_rank) + " square regular systems, largest residual " + num(1e-13 * worst));
}

// Periodic tridiagonal matrices: 1 beside the diagonal and in the two corners.  With a zero diagonal and n = 4k+2 the band part,
// of odd order n-1, is SINGULAR and the whole matrix is not: the border must give the pivot.
void test_periodic() {
    const auto periodic = [](std::size_t n, double diagonal) {
        BorderedBandMatrix A(n, n, 1, 1, 1, 1);
        for (std::size_t i = 0; i + 1 < n; ++i) {
            A.band(i, i) = diagonal;
            if (i > 0) A.band(i, i - 1) = 1;
            if (i + 2 < n) A.band(i, i + 1) = 1;
        }
        A.last_cols(0, 0) = A.last_cols(n - 2, 0) = A.last_rows(0, 0) = A.last_rows(0, n - 2) = 1;
        A.last_rows(0, n - 1) = diagonal;
        return A;
    };
    for (std::size_t n : {std::size_t(1002), std::size_t(100002)}) {
        const BorderedBandMatrix A = periodic(n, 0.0);
        const Vector x = random_vector(n, 3);
        const BandedResult r = solve_bordered(A, matvec(A, x)), alone = solve_banded(A.band, Vector(n - 1, 0.0));
        check(alone.rank == n - 2 && r.rank == n && distance(r.x, x) < 1e-9,
              "periodic, n = " + std::to_string(n) + ", singular band part, error " + num(distance(r.x, x)));
    }
    const BorderedBandMatrix S = periodic(1000, -2.0);       // the constants are in the null space
    const Vector x = random_vector(1000, 4);
    Vector b = matvec(S, x);
    const BandedResult r = solve_bordered(S, b);
    check(r.rank == 999 && r.compatible && distance(matvec(S, r.x), b) < 1e-9, "periodic second differences: rank n-1, compatible");
    b[10] += 1;
    check(!solve_bordered(S, b).compatible, "the same with a sum of b different from 0: incompatible");
}

// Full below the diagonal: rows one at a time, against the dense method.  kl and ku larger than the matrix are allowed.
void test_full_below() {
    double worst = 0;
    std::size_t rank = 0;
    for (std::size_t ku : {0, 1, 3, 200, 1000000}) {
        const std::size_t n = 150;
        std::mt19937 g(unsigned(ku) + 1);
        std::uniform_real_distribution<double> d(-1, 1);
        Matrix D(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n && j <= i + ku; ++j) D(i, j) = d(g) / (ku < 2 ? 10.0 * (i == j ? 0.1 : double(n) / 10) : 1.0);
        const Vector x = random_vector(n, 9), b = matvec(D, x);
        const BandedResult r = solve_banded_rows({n, n, SIZE_MAX, ku, 0, 0}, [&](std::size_t i, double* a) { std::copy_n(D.row(i), n, a); }, b);
        rank += r.rank != n;
        worst = std::max(worst, distance(r.x, x) / (1e-15 + distance(solve_implicit(D, b).x, x)));
    }
    check(rank == 0 && worst < 1e3, "full below the diagonal: error at most " + num(worst) + " times that of the dense method");
}

void test_bordered_input() {
    int refused = 0;
    std::mt19937 g(11);
    BorderedBandMatrix A = random_bordered(20, 20, 2, 1, 2, 2, g, false);
    const Vector b(20, 1.0);
    const auto refuse = [&](auto&& f) { try { f(); } catch (const std::invalid_argument&) { ++refused; } };
    refuse([&] { solve_bordered(A, Vector(3)); });
    refuse([&] { solve_banded_rows({4, 4, 1, 1, 5, 0}, [](std::size_t, double*) {}, Vector(4)); });
    refuse([&] { solve_banded_rows({4, 4, 1, 1, 0, 5}, [](std::size_t, double*) {}, Vector(4)); });
    refuse([&] { BorderedBandMatrix(4, 4, 1, 1, 5, 0); });
    refuse([&] { BorderedBandMatrix(4, 4, 1, 1, 0, 5); });
    const double nan = std::nan("");
    { auto B = A; B.last_rows(1, 3) = nan; refuse([&] { solve_bordered(B, b); }); }
    { auto B = A; B.last_cols(1, 1) = nan; refuse([&] { solve_bordered(B, b); }); }
    { auto B = A; B.last_rows = Matrix(2, 7); refuse([&] { solve_bordered(B, b); }); }
    { auto B = A; B.last_cols = Matrix(3, 2); refuse([&] { solve_bordered(B, b); }); }
    check(refused == 9, "bordered: wrong sizes and NaN refused");
    // Extreme shapes: only border, no rows, no columns.
    const BandedResult only = solve_bordered(random_bordered(3, 3, 1, 1, 3, 3, g, false), {1, 2, 3});
    const BandedResult columns = solve_bordered(random_bordered(3, 3, 1, 1, 0, 3, g, false), {1, 2, 3});
    const auto nothing = [](std::size_t, double*) {};
    check(only.rank == 3 && columns.rank == 3 && solve_banded_rows({0, 5, 1, 1, 0, 2}, nothing, {}).x.size() == 5 &&
              solve_banded_rows({4, 0, 1, 1, 2, 0}, nothing, Vector(4)).rank == 0 &&
              !solve_banded_rows({4, 0, 1, 1, 2, 0}, nothing, {0, 0, 0, 1}).compatible,
          "bordered: only border, no rows, no columns");
}

}  // namespace

int main() {
    test_square();
    test_dependent();
    test_tridiagonal();
    test_large_and_wrong_input();
    test_bordered();
    test_periodic();
    test_full_below();
    test_bordered_input();
    return finish();
}
