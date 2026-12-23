// Tests of smith.hpp: the Smith normal form by the scaled extended integer ABS algorithm of
// Golpar-Raboky and Mahdavi-Amiri (J. Optim. Theory Appl. 152, 2012), and the quadratic equation
// x^T B y = b.
//
// Everything is exact.  The answers are checked against criteria that do not use the ABS code:
//   * the k-th elementary divisor is d_k / d_{k-1}, with d_k the gcd of all the k x k minors;
//   * V and U are unimodular: determinant +1 or -1 by cofactors;
//   * V^T A U = S is checked by multiplying again.
#include <algorithm>
#include <functional>

#include "testing.hpp"
using namespace absla;
using testing::check;

using IM = IntegerMatrix;
using IV = IntegerVector;

static int uniform(std::mt19937& g, int lo, int hi) {  // same numbers on every compiler
    return lo + int(g() % unsigned(hi - lo + 1));
}
static IM random_integers(std::size_t m, std::size_t n, int size, std::mt19937& g) {
    IM A(m, n);
    for (BigInt& t : A.data) t = BigInt(uniform(g, -size, size));
    return A;
}
// Determinant by cofactors: slow, simple and independent of the code under test.
static BigInt determinant(const IM& A) {
    if (A.rows == 0) return BigInt(1);
    BigInt d;
    for (std::size_t j = 0; j < A.cols; ++j) {
        if (A(0, j).is_zero()) continue;
        IM M(A.rows - 1, A.cols - 1);
        for (std::size_t i = 1; i < A.rows; ++i)
            for (std::size_t k = 0, c = 0; k < A.cols; ++k)
                if (k != j) M(i - 1, c++) = A(i, k);
        const BigInt t = A(0, j) * determinant(M);
        d = j % 2 ? d - t : d + t;
    }
    return d;
}
static void combinations(std::size_t n, std::size_t k, const std::function<void(const std::vector<std::size_t>&)>& f) {
    std::vector<std::size_t> c;
    const std::function<void(std::size_t)> go = [&](std::size_t from) {
        if (c.size() == k) return f(c);
        for (std::size_t i = from; i < n; ++i) {
            c.push_back(i);
            go(i + 1);
            c.pop_back();
        }
    };
    go(0);
}
static BigInt gcd_of_minors(const IM& A, std::size_t k) {
    BigInt g;
    combinations(A.rows, k, [&](const std::vector<std::size_t>& r) {
        combinations(A.cols, k, [&](const std::vector<std::size_t>& c) {
            IM M(k, k);
            for (std::size_t i = 0; i < k; ++i)
                for (std::size_t j = 0; j < k; ++j) M(i, j) = A(r[i], c[j]);
            g = gcd(g, determinant(M));
        });
    });
    return g;
}
// Elementary divisors from the minors (classical theorem, Newman 1972).
static std::vector<BigInt> divisors_by_minors(const IM& A) {
    std::vector<BigInt> s;
    BigInt previous(1);
    for (std::size_t k = 1; k <= std::min(A.rows, A.cols); ++k) {
        const BigInt d = gcd_of_minors(A, k);
        if (d.is_zero()) break;
        s.push_back(d / previous);
        previous = d;
    }
    return s;
}
static bool unimodular(const IM& M) { return abs(determinant(M)) == BigInt(1); }
static bool is_smith(const IM& A, const SmithForm& f) {
    if (!(multiply(multiply(transpose(f.V), A), f.U) == f.S)) return false;
    for (std::size_t i = 0; i < f.S.rows; ++i)
        for (std::size_t j = 0; j < f.S.cols; ++j)
            if (i != j && !f.S(i, j).is_zero()) return false;
    for (std::size_t i = 0; i < f.rank; ++i) {
        if (f.diagonal[i] <= BigInt(0) || f.S(i, i) != f.diagonal[i]) return false;
        if (i > 0 && !(f.diagonal[i] % f.diagonal[i - 1]).is_zero()) return false;
    }
    return true;
}

// Example 7.1 of the paper: a 3 x 6 matrix whose elementary divisors are all 1.
static void test_paper_example() {
    const IM A({{BigInt(120), BigInt(-279), BigInt(645), BigInt(156), BigInt(-861), BigInt(2)},
                {BigInt(344), BigInt(938), BigInt(-111), BigInt(434), BigInt(595), BigInt(819)},
                {BigInt(-50), BigInt(883), BigInt(968), BigInt(847), BigInt(302), BigInt(934)}});
    for (Reduction red : {Reduction::None, Reduction::EveryStep}) {
        SmithOptions o;
        o.reduction = red;
        const SmithForm f = smith_normal_form(A, o);
        check(f.rank == 3 && is_smith(A, f), "paper example 7.1: Smith form");
        check(f.diagonal == divisors_by_minors(A), "paper example 7.1: divisors agree with the minors");
        check(unimodular(f.V) && unimodular(f.U), "paper example 7.1: V and U unimodular");
    }
}

// Small matrices with known divisors.
static void test_known() {
    // diag(2, 4, 12) hidden by unimodular changes is still diag(2, 4, 12).
    const IM D({{BigInt(2), BigInt(0), BigInt(0)}, {BigInt(0), BigInt(6), BigInt(0)}, {BigInt(0), BigInt(0), BigInt(4)}});
    const SmithForm f = smith_normal_form(D);
    check(f.diagonal == std::vector<BigInt>{BigInt(2), BigInt(2), BigInt(12)}, "diag(2,6,4) -> (2,2,12)");
    // The zero matrix and a 1 x 1 matrix.
    const SmithForm z = smith_normal_form(IM(3, 2));
    check(z.rank == 0 && unimodular(z.V) && unimodular(z.U), "zero matrix: rank 0");
    const SmithForm one = smith_normal_form(IM({{BigInt(-7)}}));
    check(one.rank == 1 && one.diagonal[0] == BigInt(7) && is_smith(IM({{BigInt(-7)}}), one), "1 x 1 matrix");
    // Rank-deficient: rows 2 = 2 * row 1.
    const IM A({{BigInt(2), BigInt(4), BigInt(6)}, {BigInt(4), BigInt(8), BigInt(12)}});
    const SmithForm r = smith_normal_form(A);
    check(r.rank == 1 && r.diagonal[0] == BigInt(2) && is_smith(A, r), "dependent rows: rank 1, divisor 2");
}

// Random matrices of every shape, full rank and rank-deficient, against the minors.
static void test_random() {
    std::mt19937 g(55);
    int wrong = 0, failures_conjecture = 0, steps = 0, cases = 0;
    for (int trial = 0; trial < 1500; ++trial) {
        const std::size_t m = 1 + std::size_t(uniform(g, 0, 4)), n = 1 + std::size_t(uniform(g, 0, 4));
        IM A = random_integers(m, n, trial % 3 == 0 ? 3 : 20, g);
        if (trial % 4 == 1 && m > 1) {  // lower the rank: A = B C with an inner dimension 1 .. min - 1
            const std::size_t k = 1 + std::size_t(uniform(g, 0, int(std::min(m, n)) - 1));
            A = multiply(random_integers(m, k, 4, g), random_integers(k, n, 4, g));
        }
        if (trial % 5 == 2)  // common factors make the divisors larger than 1
            for (BigInt& t : A.data) t *= BigInt(uniform(g, 2, 6));
        SmithOptions o;
        o.reduction = trial % 2 ? Reduction::None : Reduction::EveryStep;
        const SmithForm f = smith_normal_form(A, o);
        ++cases;
        steps += int(f.rank);
        failures_conjecture += int(f.conjecture_failures);
        if (!is_smith(A, f) || f.diagonal != divisors_by_minors(A) || !unimodular(f.V) || !unimodular(f.U)) ++wrong;
    }
    check(wrong == 0, "random matrices: Smith form, divisors and unimodular V, U (" + std::to_string(cases) +
                          " cases, wrong " + std::to_string(wrong) + ")");
    std::printf("  conjecture of Algorithm 5 failed in %d of %d steps (fallback used)\n", failures_conjecture, steps);
}

// The quadratic equation x^T B y = b.
static void test_quadratic() {
    std::mt19937 g(7);
    int wrong = 0, conjecture = 0;
    for (int trial = 0; trial < 2000; ++trial) {
        const std::size_t m = 1 + std::size_t(uniform(g, 0, 5)), n = 1 + std::size_t(uniform(g, 0, 5));
        IM B = random_integers(m, n, 30, g);
        const BigInt factor(uniform(g, 1, 6));
        for (BigInt& t : B.data) t *= factor;
        const BigInt b(uniform(g, -40, 40));
        const QuadraticDiophantineResult r = solve_quadratic_diophantine(B, b);
        BigInt gB;
        for (const BigInt& t : B.data) gB = gcd(gB, t);
        const bool expected = gB.is_zero() ? b.is_zero() : (b % gB).is_zero();
        if (r.solvable != expected) ++wrong;
        else if (r.solvable && dot(r.x, multiply(B, r.y)) != b) ++wrong;
        conjecture += r.conjecture_held ? 0 : 1;
    }
    check(wrong == 0, "quadratic equation x^T B y = b: solvable iff gcd(B) | b, and the solution is right");
    std::printf("  quadratic equation: conjecture failed in %d of 2000 cases\n", conjecture);
}

// The safe first stage when a column of B is parallel to the current d = B y.  Then gcd(d + k b) can never be
// gcd(d, b) (d = 4c, b = 6c): the first version searched for k forever.  The 3 x 3 matrix is the case found
// while checking the Smith form; the random ones are rank-one matrices and matrices with repeated columns.
static void test_parallel_columns() {
    const IM B({{BigInt(0), BigInt(0), BigInt(6)}, {BigInt(-6), BigInt(-10), BigInt(-2)}, {BigInt(3), BigInt(5), BigInt(2)}});
    const QuadraticDiophantineResult r = solve_quadratic_diophantine(B, BigInt(1));
    check(r.solvable && dot(r.x, multiply(B, r.y)) == BigInt(1), "parallel column: B = [0 0 6; -6 -10 -2; 3 5 2] ends, x^T B y = 1");
    const IV y = detail::quadratic_first_stage_columns(B);
    check(detail::gcd_of(multiply(B, y)) == BigInt(1), "parallel column: gcd(B y) = gcd(B) in the safe first stage");

    std::mt19937 g(11);
    int wrong = 0;
    for (int trial = 0; trial < 3000; ++trial) {
        const std::size_t m = 1 + std::size_t(uniform(g, 0, 4)), n = 1 + std::size_t(uniform(g, 0, 4));
        IM P(m, n);
        if (trial % 2 == 0) {  // rank one: c r^T, so every column is parallel to every other
            IV c(m), row(n);
            for (BigInt& t : c) t = BigInt(uniform(g, -6, 6));
            for (BigInt& t : row) t = BigInt(uniform(g, -12, 12));
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < n; ++j) P(i, j) = c[i] * row[j];
        } else {  // random columns, each one possibly a multiple of an earlier column
            P = random_integers(m, n, 8, g);
            for (std::size_t j = 1; j < n; ++j)
                if (uniform(g, 0, 1)) {
                    const std::size_t from = std::size_t(uniform(g, 0, int(j) - 1));
                    const BigInt f(uniform(g, -5, 5));
                    for (std::size_t i = 0; i < m; ++i) P(i, j) = f * P(i, from);
                }
        }
        const BigInt gP = detail::gcd_of(P.data);
        if (detail::gcd_of(multiply(P, detail::quadratic_first_stage_columns(P))) != gP) ++wrong;
        if (!gP.is_zero()) {
            const QuadraticDiophantineResult q = solve_quadratic_diophantine(P, gP);
            if (!q.solvable || dot(q.x, multiply(P, q.y)) != gP) ++wrong;
        }
        const SmithForm f = smith_normal_form(P);
        if (!is_smith(P, f) || f.diagonal != divisors_by_minors(P)) ++wrong;
    }
    check(wrong == 0, "parallel columns: 3000 rank-one and repeated-column matrices, safe first stage, quadratic equation and Smith form");
}

int main() {
    test_paper_example();
    test_known();
    test_random();
    test_quadratic();
    test_parallel_columns();
    return testing::finish();
}
