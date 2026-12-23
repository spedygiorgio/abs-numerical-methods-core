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
    // The sum in twice the working precision: 1e16 + 1 - 1e16 = 1.
    {
        detail::TwofoldSum s;
        s.add(1e16), s.add(1.0), s.add_product(-1e8, 1e8);
        check(s.result() == 1.0, "TwofoldSum keeps the digits that a sum loses");
    }
    return finish();
}
