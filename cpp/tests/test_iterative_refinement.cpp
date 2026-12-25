// test_iterative_refinement.cpp - solutions accurate to the last digits (iterative_refinement.hpp).
//
// The exact solutions are known without a more precise arithmetic, because all the data are INTEGERS small
// enough to be exact in a double: the matrix is the Hilbert matrix multiplied by the least common multiple of
// its denominators, and x is chosen first.  cond(A) = 1.5e7 for n = 6, 1.5e10 for n = 8, 1.6e13 for n = 10.
//   square              A x = b
//   least squares       (A; A) x ~ (b + s; b - s)      the residual (s; -s) is orthogonal to the columns
//   minimum norm        (A  A) (x; x) = 2 b            the shortest solution has two equal halves
#include "testing.hpp"
using namespace absla;
using namespace testing;

static Matrix integer_hilbert(std::size_t n) {
    long long lcm = 1;
    for (long long d = 2; d < 2 * (long long)n; ++d) {
        long long a = lcm, b = d;
        while (b) { const long long t = a % b; a = b, b = t; }
        lcm = lcm / a * d;
    }
    Matrix A(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) A(i, j) = static_cast<double>(lcm / (long long)(i + j + 1));
    return A;
}
static Matrix integers(std::size_t m, std::size_t n, unsigned seed, int size) {
    std::mt19937 g(seed);
    std::uniform_int_distribution<int> d(-size, size);
    Matrix A(m, n);
    for (double& t : A.data) t = d(g);
    return A;
}
static double rel(const Vector& x, const Vector& y) {
    if (x.size() != y.size()) return 1.0;
    Vector d = x;
    for (std::size_t i = 0; i < d.size(); ++i) d[i] -= y[i];
    return norm(d) / norm(y);
}

int main() {
    for (std::size_t n : {4, 6, 8, 10}) {
        const Matrix A = integer_hilbert(n);
        const Vector x = integers(n, 1, 7, 9).data, b = matvec(A, x), s = integers(n, 1, 8, 1000).data;
        const std::string size = "Hilbert " + std::to_string(n) + ": ";
        const RefinedResult r = solve_refined(A, b);
        check(r.converged && r.rank == n && rel(r.x, x) < 1e-15,
              size + "square, error " + num(rel(r.x, x)) + ", without refinement " + num(rel(solve_lx(A, b).x, x)));
        if (n == 4 || n == 10)
            check(r.factors == (n == 4 ? FactorPrecision::Single : FactorPrecision::Double),
                  size + (n == 4 ? "factors in float are enough" : "factors in double are needed"));

        Matrix T(2 * n, n), W(n, 2 * n);
        Vector bt(2 * n), xx(2 * n), b2 = b;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) T(i, j) = T(n + i, j) = W(i, j) = W(i, n + j) = A(i, j);
            bt[i] = b[i] + s[i], bt[n + i] = b[i] - s[i], xx[i] = xx[n + i] = x[i], b2[i] *= 2;
        }
        const RefinedResult t = least_squares_refined(T, bt), w = least_squares_refined(W, b2);
        check(t.converged && rel(t.x, x) < 1e-15,
              size + "least squares, error " + num(rel(t.x, x)) + ", without " + num(rel(least_squares_min_norm(T, bt, auto_tol).x, x)));
        check(w.converged && rel(w.x, xx) < 1e-15,
              size + "minimum norm, error " + num(rel(w.x, xx)) + ", without " + num(rel(least_squares_min_norm(W, b2, auto_tol).x, xx)));
        // The first correction estimates the error of the solution before refinement.
        check(!r.corrections.empty() && r.corrections.back() <= 1e-14, size + "last correction negligible");
    }
    // Well-conditioned matrices: the factors in float are enough, and `fallback = false` changes nothing.
    {
        const Matrix A = integers(60, 60, 3, 99);
        const Vector x = integers(60, 1, 4, 9).data, b = matvec(A, x);
        RefinedOptions o;
        o.fallback = false;
        const RefinedResult r = solve_refined(A, b, o);
        check(r.converged && r.factors == FactorPrecision::Single && rel(r.x, x) < 1e-15, "random 60x60: factors in float, error " + num(rel(r.x, x)));
        o.factors = FactorPrecision::Double;
        const RefinedResult d = solve_refined(A, b, o);
        check(d.converged && d.iterations < r.iterations && rel(d.x, x) < 1e-15, "the same with factors in double, fewer steps");
        o.factors = FactorPrecision::Single;
        check(!solve_refined(integer_hilbert(10), Vector(10, 1.0), o).converged, "cond 1e13 without fallback: no convergence, and it says so");
    }
    // Rows of very different size, and numbers that do not fit in a float.
    {
        Matrix A = integers(20, 20, 5, 99);
        const Vector x = integers(20, 1, 6, 9).data;
        for (std::size_t i = 0; i < 20; ++i)
            for (std::size_t j = 0; j < 20; ++j) A(i, j) = std::ldexp(A(i, j), 60 * ((int)i % 7) - 180);
        const RefinedResult r = solve_refined(A, matvec(A, x));
        check(r.converged && rel(r.x, x) < 1e-15, "rows scaled from 2^-180 to 2^180: error " + num(rel(r.x, x)));
        Matrix T = integers(30, 10, 9, 99);
        Vector y = integers(10, 1, 10, 9).data, b = matvec(T, y);
        for (double& t : T.data) t = std::ldexp(t, 400);
        const RefinedResult l = least_squares_refined(T, b);
        for (double& t : y) t = std::ldexp(t, -400);
        check(l.converged && rel(l.x, y) < 1e-15, "least squares with entries of the order of 1e122");
    }
    // Redundant, incompatible, singular.
    {
        Matrix A = integers(12, 15, 11, 9);
        for (std::size_t j = 0; j < 15; ++j) A(5, j) = A(1, j) - A(3, j);
        Vector b = matvec(A, integers(15, 1, 12, 9).data);
        const RefinedResult r = solve_refined(A, b);
        check(r.compatible && r.converged && r.rank == 11 && r.dependent_rows == std::vector<std::size_t>{5}, "redundant equation found");
        check(residual_norm(A, r.x, b) < 1e-13 * norm(b), "and the system is solved");
        b[5] += 1;
        check(!solve_refined(A, b).compatible, "incompatible system detected");
        const RefinedResult l = least_squares_refined(A, b);
        check(!l.converged && l.rank == 11 && rel(l.x, least_squares_min_norm(A, b).x) < 1e-14, "deficient rank: least_squares_min_norm, not refined");
        const RefinedResult zero = solve_refined(integers(5, 5, 13, 9), Vector(5, 0.0));
        check(zero.converged && norm(zero.x) == 0.0, "b = 0 gives x = 0");
        bool refused = false;
        b[0] = std::nan("");
        try { solve_refined(A, b); } catch (const std::invalid_argument&) { refused = true; }
        check(refused, "NaN refused");
    }
    // GMRES with the factors in float (between float and double).
    {
        const Matrix A = integer_hilbert(8);                     // cond 1.5e10: float alone is not enough
        const Vector x = integers(8, 1, 7, 9).data, b = matvec(A, x);
        RefinedOptions o;
        o.fallback = false;
        check(!solve_refined(A, b, o).converged, "Hilbert 8, factors in float alone: no convergence");
        o.gmres_iterations = 100;
        const RefinedResult r = solve_refined(A, b, o);
        check(r.converged && r.gmres && r.factors == FactorPrecision::Single && r.rank == 8 && rel(r.x, x) < 1e-15,
              "the same with GMRES: error " + num(rel(r.x, x)) + ", iterations " + std::to_string(r.gmres_iterations));
        o.gmres_iterations = 2;
        const RefinedResult s = solve_refined(A, b, o);
        check(!s.converged && s.gmres_iterations == 2, "too few iterations allowed: no convergence, and it says so");
        o.fallback = true;
        const RefinedResult d = solve_refined(A, b, o);
        check(d.converged && !d.gmres && d.gmres_iterations == 2 && d.factors == FactorPrecision::Double && rel(d.x, x) < 1e-15,
              "then factors in double");
        o.gmres_iterations = 100;
        check(solve_refined(integer_hilbert(10), Vector(10, 1.0), o).factors == FactorPrecision::Double,
              "cond 1.6e13 is too close to singular for GMRES: factors in double");
        o.dep_tol = 1e-6;                                        // a tolerance of the user decides the rank, with or without GMRES
        const RefinedResult u = solve_refined(A, b, o);
        check(!u.gmres && u.rank < 8, "the dependence tolerance of the user is respected");
    }
    // By default GMRES is tried for n >= 200.  A = D + u e^T with integer entries and one nearly dependent row.
    {
        const std::size_t n = 200;
        Matrix A = integers(n, n, 21, 9);
        for (std::size_t j = 0; j < n; ++j) A(5, j) = 16777216.0 * (A(1, j) + A(2, j)) + (j == 0);
        const Vector x = integers(n, 1, 22, 9).data, b = matvec(A, x);
        const RefinedResult r = solve_refined(A, b);
        check(r.converged && r.gmres && r.rank == n && rel(r.x, x) < 1e-15, "n = 200, an equation dependent in float: GMRES, " +
              std::to_string(r.gmres_iterations) + " iterations");
        for (std::size_t j = 0; j < n; ++j) A(5, j) = A(1, j) + A(2, j);
        const RefinedResult s = solve_refined(A, matvec(A, x));
        check(!s.gmres && s.rank == n - 1 && s.compatible && s.dependent_rows == std::vector<std::size_t>{5}, "the same, singular: found with factors in double");
    }
    // Singular matrices A = B C with small integers.  Rounding errors could make A look
    // regular (about 5 cases out of 100, with factors in double too), and a compatible system then converged with a wrong rank.
    {
        std::mt19937 g(1);
        std::size_t wrong = 0, runs = 0;
        for (; runs < 4000; ++runs) {
            const std::size_t n = 25 + g() % 35, r = n - 1;
            const Matrix B = integers(n, r, (unsigned)g(), 4), C = integers(r, n, (unsigned)g(), 4);
            Matrix A(n, n);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j)
                    for (std::size_t k = 0; k < r; ++k) A(i, j) += B(i, k) * C(k, j);
            RefinedOptions o;
            o.gmres_iterations = runs % 2 ? 0 : 50;
            wrong += solve_refined(A, matvec(A, integers(n, 1, (unsigned)g(), 9).data), o).rank != r;
        }
        check(wrong == 0, "rank n-1 found in " + std::to_string(runs - wrong) + " singular matrices out of " + std::to_string(runs));
        // Of rank 8, but the first random vector used by the check is almost in its range: a second one is needed.
        const double entries[9][9] = {
            {4, 19, -9, -25, -31, -8, 13, -1, 2},
            {4, -21, 3, -16, 7, -14, -7, -13, -20},
            {-7, -4, 7, -29, -11, -15, -7, 5, 1},
            {-7, 20, -21, 8, -17, 15, 5, 2, -4},
            {-21, 17, -27, -4, -42, 17, 6, 7, 18},
            {7, 15, -30, -15, -8, -22, -6, 20, 24},
            {-11, 32, -26, -10, -61, 25, 29, -11, -11},
            {-1, -17, 20, -9, 7, -4, 3, -14, -26},
            {6, 13, 3, 6, 26, -5, -32, 3, 7},
        };
        Matrix A(9, 9);
        for (std::size_t i = 0; i < 9; ++i) std::copy(entries[i], entries[i] + 9, A.row(i));
        RefinedOptions o;
        o.gmres_iterations = 50;
        check(solve_refined(A, matvec(A, Vector(9, 1.0)), o).rank == 8, "rank 8 found although one random vector is not enough");
    }
    // The last row and column are 2^-100 times the others, so the last unknown disappears from the norm of the scaled x, but it is
    // the largest of the solution.  Looking only at the scaled x, the iteration stopped while that unknown was still wrong.
    // The solution is (1, ..., 1, (1 - n(n+1)/2) / 3) apart from terms of the order of 2^-100.
    for (std::size_t n : {5, 7, 8, 9}) {
        const double tiny = std::ldexp(1.0, -100);
        const Matrix H = integer_hilbert(n);
        Matrix A(n + 1, n + 1);
        Vector b(n + 1, tiny), x(n + 1, 1.0);
        for (std::size_t i = 0; i < n; ++i) {
            b[i] = 0;
            for (std::size_t j = 0; j < n; ++j) A(i, j) = H(i, j), b[i] += H(i, j);
            A(i, n) = A(n, i) = tiny * static_cast<double>(i + 1);
        }
        A(n, n) = 3 * tiny;
        x[n] = (1.0 - static_cast<double>(n * (n + 1) / 2)) / 3.0;
        const RefinedResult r = least_squares_refined(A, b);
        check((n > 5 && !r.converged) || rel(r.x, x) < 1e-14, "row and column of 1e-30, n = " + std::to_string(n) + ": " +
              (r.converged ? "error " + num(rel(r.x, x)) : "not converged, and it says so"));
    }
    // The same matrix for many sizes of the last row and column.  Every answer must be right: the residuals of this example are exact.
    // The compiled library, before the unknowns were kept in two parts, gave wrong answers here and called them right.
    {
        const std::size_t n = 7;
        const Matrix H = integer_hilbert(n);
        std::size_t right = 0, wrong = 0, total = 0;
        for (int e = 60; e <= 480; e += 4, ++total) {
            const double tiny = std::ldexp(1.0, -e);
            Matrix A(n + 1, n + 1);
            Vector b(n + 1, 0.0), x(n + 1, 1.0);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) = H(i, j), b[i] += H(i, j);
            for (std::size_t i = 0; i < n; ++i) A(i, n) = A(n, i) = tiny * static_cast<double>(i + 1);
            A(n, n) = 3 * tiny, b[n] = tiny, x[n] = -9;
            const RefinedResult r = least_squares_refined(A, b);
            if (r.converged) ++(rel(r.x, x) < 1e-14 ? right : wrong);
        }
        check(wrong == 0 && right == total, "row and column from 2^-60 to 2^-480: " + std::to_string(right) + " right, " +
              std::to_string(wrong) + " wrong, of " + std::to_string(total));
    }
    // A solution that is not made of integers.  The data are a triangle, so substitution gives each unknown exactly up to
    // rounding.  The last ones are too small for any precision used here: then the iteration must say that it failed.
    {
        std::size_t wrong = 0, right = 0;
        for (int e = 0; e <= 300; e += 10) {
            const double tiny = std::ldexp(1.0, -e);
            Matrix A(4, 4);
            const double t[4][4] = {{0.7, 0.31, -0.23, 0.9}, {0, 1.1, 0.37, -0.53}, {0, 0, 0.83, 0.41}, {0, 0, 0, 1.3}};
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j) A(i, j) = t[i][j] * (j == 3 ? tiny : 1.0);
            const Vector b{0.6, -0.17, 0.29, 0.77 * tiny};
            Vector x(4);
            for (std::size_t i = 4; i-- > 0;) {
                x[i] = b[i];
                for (std::size_t j = i + 1; j < 4; ++j) x[i] -= A(i, j) * x[j];
                x[i] /= A(i, i);
            }
            const RefinedResult r = least_squares_refined(A, b);
            if (r.converged) ++(rel(r.x, x) < 1e-13 ? right : wrong);
        }
        check(wrong == 0 && right > 0, "small unknown, solution not made of integers: " + std::to_string(right) + " right, " +
              std::to_string(wrong) + " wrong");
    }
    // The sum in twice the working precision: 1e16 + 1 - 1e16 = 1.
    {
        detail::TwofoldSum s;
        s.add(1e16), s.add(1.0), s.add_product(-1e8, 1e8);
        check(s.result() == 1.0, "TwofoldSum keeps the digits that a sum loses");
        detail::MeasuredSum t;                             // three levels: 1e32, 1e16 and 1 are held together
        t.add(1e32), t.add(1e16), t.add(1.0), t.add(-1e32), t.add(-1e16);
        check(t.result() == 1.0 && t.bound() < 1e-15, "MeasuredSum keeps one level more");
    }
    return finish();
}
