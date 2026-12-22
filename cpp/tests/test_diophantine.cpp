// Tests of the integer ABS methods: bigint.hpp, lattice_reduction.hpp, diophantine.hpp, interlocking.hpp.
//
// Everything is exact, so the checks are equalities, without tolerances.  The answers are verified
// with criteria that do not use the ABS code: substitution, minors, exhaustive search.
#include <algorithm>
#include <functional>

#include "testing.hpp"
using namespace absla;
using testing::check;

using IM = IntegerMatrix;
using IV = IntegerVector;

static BigInt big(const char* s) { return BigInt(std::string(s)); }
static bool zero(const IM& A) {
    return std::all_of(A.data.begin(), A.data.end(), [](const BigInt& t) { return t.is_zero(); });
}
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
// Every choice of k elements out of n.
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
// Greatest common divisor of all the k x k minors (0 if they all vanish).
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
static std::size_t rank_by_minors(const IM& A) {
    std::size_t r = std::min(A.rows, A.cols);
    while (r > 0 && gcd_of_minors(A, r).is_zero()) --r;
    return r;
}
// Classical criterion: k independent integer vectors are a basis of ALL the integer vectors of the
// space they span if and only if the gcd of their k x k minors is 1.
static bool is_null_space_basis(const IM& A, const IM& N, std::size_t rank) {
    return N.rows == A.cols - rank && zero(multiply(A, transpose(N))) &&
           (N.rows == 0 || gcd_of_minors(N, N.rows) == BigInt(1));
}

static void test_bigint() {
    const BigInt two64 = big("18446744073709551616"), min64 = big("-9223372036854775808");
    check(min64.fits_int64() && !(-min64).fits_int64() && -(-min64) == min64, "BigInt: border of 64 bits");
    check(min64 / BigInt(-1) == big("9223372036854775808") && min64 * BigInt(-1) == -min64 &&
              min64 - min64 == BigInt(0) && BigInt(0) - min64 == -min64,
          "BigInt: the most negative 64-bit number");
    check(two64.bits() == 65 && (two64 - BigInt(1)).bits() == 64 && BigInt(0).bits() == 0, "BigInt: bits");
    BigInt f(1);
    for (int k = 2; k <= 30; ++k) f *= BigInt(k);
    check(f.to_string() == "265252859812191058636308480000000", "BigInt: 30!");
    check(floor_div(BigInt(-7), BigInt(2)) == BigInt(-4) && BigInt(-7) / BigInt(2) == BigInt(-3) &&
              round_div(BigInt(-7), BigInt(4)) == BigInt(-2) && round_div(BigInt(5), BigInt(2)) == BigInt(3),
          "BigInt: the three roundings of a quotient");
    std::mt19937 g(1);
    const auto random_big = [&] {
        BigInt v;
        for (int k = uniform(g, 1, 9); k > 0; --k) {  // extreme limbs are the difficult cases of the division
            const int kind = uniform(g, 0, 3);
            const long long limb = kind == 0 ? 0 : kind == 1 ? 4294967295LL : (long long)g();
            v = v * BigInt(4294967296LL) + BigInt(limb);
        }
        return g() % 2 ? -v : v;
    };
    bool ok = true;
    for (int t = 0; t < 20000; ++t) {
        const BigInt a = random_big(), b = random_big(), c = random_big();
        ok = ok && (a + b) * (a - b) == a * a - b * b && (a + b) + c == a + (b + c) && BigInt(a.to_string()) == a;
        ok = ok && (a < b) == ((a - b).sign() < 0);
        if (b.is_zero()) continue;
        const BigInt q = a / b, r = a % b;
        ok = ok && q * b + r == a && abs(r) < abs(b) && (r.is_zero() || r.sign() == a.sign());
        ok = ok && (a * b) / b == a && (a % gcd(a, b)).is_zero();
    }
    check(ok, "BigInt: 20000 random identities");
    int thrown = 0;
    try { BigInt("12a"); } catch (const std::invalid_argument&) { ++thrown; }
    try { BigInt("-"); } catch (const std::invalid_argument&) { ++thrown; }
    try { BigInt(1) / BigInt(0); } catch (const std::domain_error&) { ++thrown; }
    check(thrown == 3, "BigInt: errors are reported");
}

static void test_single_equation() {
    // 6 x + 10 y + 15 z = 1: every pair of coefficients has a common factor, the three have not.
    for (GcdRule rule : {GcdRule::Rosser, GcdRule::Blankinship}) {
        const IV s{BigInt(6), BigInt(-10), BigInt(15), BigInt(0)};
        const GcdCombination g = gcd_combination(s, rule);
        check(g.gcd == BigInt(1) && dot(g.z, s) == BigInt(1), "gcd(6,-10,15,0) = 1 as a combination");
    }
    check(gcd_combination(IV(3)).gcd.is_zero(), "gcd of a zero vector");
    const DiophantineResult none = solve_diophantine(IM({{6, 10}}), {BigInt(3)});
    check(none.status == DiophantineStatus::NoIntegerSolution && none.x.empty(), "6x + 10y = 3 has no integer solution");
    const DiophantineResult some = solve_diophantine(IM({{6, 10}}), {BigInt(4)});
    check(some.status == DiophantineStatus::Solved && BigInt(6) * some.x[0] + BigInt(10) * some.x[1] == BigInt(4),
          "6x + 10y = 4 solved");
}

// [NM01], section 5: Egervary's claim that any n-m independent rows of H are a basis is false.
static void test_counterexample() {
    const IV a{BigInt(1), BigInt(1), BigInt(1)}, z{BigInt(2), BigInt(2), BigInt(-3)};
    IM H = IM::identity(3);
    update_integer_abaffian(H, a, z);
    check(transpose(H) == IM({{-1, -2, -2}, {-2, -1, -2}, {3, 3, 4}}), "NM01 example 1: same Abaffian as the paper");
    for (std::size_t skip = 0; skip < 3; ++skip) {
        std::vector<IV> two;
        for (std::size_t k = 0; k < 3; ++k)
            if (k != skip) two.push_back(H.row(k));
        check(gcd_of_minors(IM(two), 2) > BigInt(1), "NM01 example 1: two rows of H are not a basis");
    }
    check(gcd_of_minors(H, 2) == BigInt(1), "NM01 example 1: the three rows together generate everything");
    check(is_null_space_basis(IM({{1, 1, 1}}), solve_diophantine(IM({{1, 1, 1}}), {BigInt(0)}).null_space, 1),
          "NM01 example 1: the compact form gives a basis");
    bool thrown = false;
    try { update_integer_abaffian(H, z, z); } catch (const std::invalid_argument&) { thrown = true; }
    check(thrown, "a parameter w that does not give the gcd is refused");
}

// Random small systems, many of them with dependent rows or without solutions.
static void test_random_systems() {
    std::mt19937 g(7);
    int solved = 0, no_integer = 0, inconsistent = 0;
    bool status_ok = true, solution_ok = true, basis_ok = true, abaffian_ok = true, hermite_ok = true;
    for (int t = 0; t < 600; ++t) {
        const std::size_t m = std::size_t(uniform(g, 1, 4)), n = std::size_t(uniform(g, 1, 5));
        IM A = random_integers(m, n, 6, g);
        if (m > 1 && t % 3 == 0)  // the last row is a combination of the others
            for (std::size_t j = 0; j < n; ++j) A(m - 1, j) = A(0, j) * BigInt(2) - A(m - 2, j);
        IV b = multiply(A, random_integers(n, 1, 5, g).data);
        if (t % 2) b[std::size_t(uniform(g, 0, int(m) - 1))] += BigInt(uniform(g, 1, 4));

        // Solvability from the minors, a classical criterion recalled in [NM01], section 7: with
        // r = rank(A), rank [A b] = r and the gcds of the r x r minors of A and [A b] are equal.
        IM Ab(m, n + 1);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) Ab(i, j) = A(i, j);
            Ab(i, n) = b[i];
        }
        const std::size_t r = rank_by_minors(A);
        const bool consistent = rank_by_minors(Ab) == r;
        const bool solvable = consistent && (r == 0 || gcd_of_minors(A, r) == gcd_of_minors(Ab, r));

        IM first_L;
        for (Reduction red : {Reduction::None, Reduction::Final, Reduction::EveryStep})
            for (GcdRule rule : {GcdRule::Rosser, GcdRule::Blankinship}) {
                const DiophantineResult s = solve_diophantine(A, b, {rule, red});
                status_ok = status_ok && (s.status == DiophantineStatus::Solved) == solvable;
                // A system may lack integer solutions for an equation met before the contradictory one.
                if (consistent) status_ok = status_ok && s.status != DiophantineStatus::Inconsistent;
                if (solvable) {
                    solution_ok = solution_ok && multiply(A, s.x) == b && s.rank == r && s.redundant.size() == m - r;
                    basis_ok = basis_ok && is_null_space_basis(A, s.null_space, r);
                }
                // Hermite form: A U = [L 0], |det U| = 1, reduced shape, same L for all the options.
                const HermiteForm f = hermite_normal_form(A, {rule, red});
                hermite_ok = hermite_ok && f.rank == r && abs(determinant(f.U)) == BigInt(1);
                const IM AU = multiply(A, f.U);
                for (std::size_t i = 0; i < m; ++i)
                    for (std::size_t j = 0; j < n; ++j)
                        hermite_ok = hermite_ok && AU(i, j) == (j < r ? f.L(i, j) : BigInt(0));
                for (std::size_t j = 0; j < r; ++j) {
                    const std::size_t row = f.pivot_rows[j];
                    hermite_ok = hermite_ok && f.L(row, j).sign() > 0;
                    for (std::size_t i = 0; i < row; ++i) hermite_ok = hermite_ok && f.L(i, j).is_zero();
                    for (std::size_t c = 0; c < j; ++c)
                        hermite_ok = hermite_ok && f.L(row, c).sign() >= 0 && f.L(row, c) < f.L(row, j);
                }
                if (first_L.data.empty()) first_L = f.L;
                hermite_ok = hermite_ok && f.L == first_L;
            }
        // The full Abaffian of the paper: same answer, and its rows generate the same integer vectors
        // as the basis (two sets of generators are equivalent iff they have the same Hermite form).
        const DiophantineResult full = solve_diophantine_abaffian(A, b);
        const DiophantineResult compact = solve_diophantine(A, b, {GcdRule::Rosser, Reduction::None});
        abaffian_ok = abaffian_ok && full.status == compact.status && full.failed_equation == compact.failed_equation;
        if (solvable) {
            abaffian_ok = abaffian_ok && multiply(A, full.x) == b;
            abaffian_ok = abaffian_ok && hermite_normal_form(transpose(full.null_space)).L ==
                                             hermite_normal_form(transpose(compact.null_space)).L;
        }
        ++(solvable ? solved : consistent ? no_integer : inconsistent);
    }
    std::printf("      %d solvable, %d with real solutions only, %d inconsistent\n", solved, no_integer, inconsistent);
    check(solved > 100 && no_integer > 50 && inconsistent > 50, "random systems: every case is represented");
    check(status_ok, "random systems: solvability agrees with the criterion of the minors");
    check(solution_ok, "random systems: A x = b, rank and redundant rows");
    check(basis_ok, "random systems: the null-space rows are an integer basis");
    check(abaffian_ok, "random systems: the full Abaffian of NM01 generates the same solutions");
    check(hermite_ok, "random systems: Hermite form, unique for all the options");
}

// Every solution in a box must be reached with integer coefficients.
static void test_all_solutions() {
    const IM A({{1, -1, 2, 1}, {1, 2, -1, 4}});
    const IV b{BigInt(1), BigInt(4)};
    const DiophantineResult s = solve_diophantine(A, b);
    int found = 0;
    bool ok = s.status == DiophantineStatus::Solved;
    for (int k = 0; k < 13 * 13 * 13 * 13; ++k) {
        const IV y{BigInt(k % 13 - 6), BigInt(k / 13 % 13 - 6), BigInt(k / 169 % 13 - 6), BigInt(k / 2197 - 6)};
        if (multiply(A, y) != b) continue;
        ++found;
        IV difference = y;
        subtract_multiple(difference, BigInt(1), s.x);
        // y = x + N^T q with q integer: solved as a Diophantine system in q.
        ok = ok && solve_diophantine(transpose(s.null_space), difference).status == DiophantineStatus::Solved;
    }
    check(ok && found > 20, "all the " + std::to_string(found) + " solutions in a box are generated");
}

static void test_large_numbers() {
    // Hilbert-like integer matrix: extremely ill-conditioned, hopeless in double precision.
    const std::size_t n = 12;
    BigInt common(1);
    for (int k = 2; k <= 23; ++k) common = common * BigInt(k) / gcd(common, BigInt(k));
    IM A(n, n);
    IV x(n);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = BigInt((long long)(i * i)) - BigInt(50);
        for (std::size_t j = 0; j < n; ++j) A(i, j) = common / BigInt((long long)(i + j + 1));
    }
    for (Reduction red : {Reduction::None, Reduction::EveryStep}) {
        const DiophantineResult s = solve_diophantine(A, multiply(A, x), {GcdRule::Rosser, red});
        check(s.status == DiophantineStatus::Solved && s.x == x && s.null_space.rows == 0,
              "scaled Hilbert matrix 12 x 12 solved exactly, entries up to " + std::to_string(s.largest_bits) + " bits");
    }
    // Underdetermined system with 100-digit solution entries.
    std::mt19937 g(3);
    const IM B = random_integers(6, 15, 99, g);
    IV y(15);
    for (BigInt& t : y) t = BigInt(std::string(1, char('1' + g() % 9)) + std::string(99, '7'));
    const DiophantineResult s = solve_diophantine(B, multiply(B, y));
    check(s.status == DiophantineStatus::Solved && multiply(B, s.x) == multiply(B, y), "100-digit data");
}

static void test_reduction() {
    // The two-dimensional lattice generated by (1, 1000), (0, 7) contains (1, -1): 1000 = 143 * 7 - 1.
    std::vector<IV> basis{{BigInt(1), BigInt(1000)}, {BigInt(0), BigInt(7)}};
    lll_reduce(basis);
    check(max_bits(basis[0]) <= 1 && abs(determinant(IM(basis))) == BigInt(7), "LLL: short vector, same lattice");
    bool thrown = false;
    std::vector<IV> dependent{{BigInt(1), BigInt(2)}, {BigInt(2), BigInt(4)}};
    try { lll_reduce(dependent); } catch (const std::invalid_argument&) { thrown = true; }
    check(thrown, "LLL: dependent vectors are refused");
    // Reduction at every step must keep the numbers smaller than the pure method.
    std::mt19937 g(5);
    const IM A = random_integers(10, 20, 9, g);
    const IV b = multiply(A, IV(20, BigInt(1)));
    const DiophantineResult pure = solve_diophantine(A, b, {GcdRule::Rosser, Reduction::None});
    const DiophantineResult reduced = solve_diophantine(A, b);
    check(reduced.largest_bits < pure.largest_bits && max_bits(reduced.null_space.data) < max_bits(pure.null_space.data),
          "reduction: largest entry " + std::to_string(pure.largest_bits) + " bits without, " +
              std::to_string(reduced.largest_bits) + " with");
    check(multiply(A, pure.x) == b && multiply(A, reduced.x) == b, "reduction: both solutions are exact");
}

// ---- generalized ABS (GRM21) ----

// Zero pattern of the quadrant and octant matrices, i and j from 0.
static bool may_be_nonzero(char shape, std::size_t i, std::size_t j, std::size_t n) {
    const std::size_t r = std::min(i, n - 1 - i), c = std::min(j, n - 1 - j);  // distances from the border
    const std::size_t half = (n - 1) / 2;
    switch (shape) {
        case 'W': return c <= r;
        case 'Z': return r <= c;
        case 'S': return r + c <= half;
        default: return r + c >= half;  // 'O'
    }
}
template <class M, class F>
static bool has_shape(const M& A, char shape, F negligible) {
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j)
            if (!may_be_nonzero(shape, i, j, A.rows) && !negligible(A(i, j))) return false;
    return true;
}
static double distance(const Matrix& A, const std::vector<double>& printed) {
    double d = 0;
    for (std::size_t k = 0; k < printed.size(); ++k) d = std::max(d, std::fabs(A.data[k] - printed[k]));
    return d;
}

static void test_interlocking() {
    const auto tiny = [](double t) { return std::fabs(t) < 1e-10; };
    const auto null = [](const BigInt& t) { return t.is_zero(); };
    for (std::size_t n : {5u, 8u}) {
        const Matrix A = testing::well_conditioned(n, 11);
        const auto wz = wz_factorization(A), zw = zw_factorization(A);
        check(wz.completed && has_shape(wz.C, 'W', tiny) && has_shape(wz.P, 'Z', tiny), "WZ: shapes, n = " + std::to_string(n));
        check(zw.completed && has_shape(zw.C, 'Z', tiny) && has_shape(zw.P, 'W', tiny), "ZW: shapes, n = " + std::to_string(n));
        if (n % 2) continue;
        const auto oct = octant_factorization(A);
        check(oct.completed && has_shape(oct.C, 'S', tiny) && has_shape(oct.P, 'O', tiny), "octant: shapes");
    }

    // GRM21, Example 1: Pascal matrix, ZW factorization.  The paper prints one decimal, sometimes truncated,
    // and P(1,1) = -1, which contradicts its own C(1,1) = 0.2: it must be +1, and we compare with +1.
    Matrix pascal(6, 6, 1.0);
    for (std::size_t i = 1; i < 6; ++i)
        for (std::size_t j = 1; j < 6; ++j) pascal(i, j) = pascal(i - 1, j) + pascal(i, j - 1);
    const auto e1 = zw_factorization(pascal);
    check(distance(e1.P, {1, 0, 0, 0, 0, 0, -2, 1, 0, 0, 0, 3, 2, -1, 1, 0, 2.5, -8, -1, 0.3, 0, 1, -3, 9,
                          0.2, 0, 0, 0, 1, -4.8, 0, 0, 0, 0, 0, 1}) < 0.1 &&
              distance(e1.C, {0.2, 0.3, 1, 1, 0.5, 0.2, 0, 0.2, 3, 4, 0.5, 0, 0, 0, 6, 10, 0, 0, 0, 0, 10, 20, 0, 0,
                              0, 0.5, 15, 35, 2.5, 0, 0.2, 1.8, 21, 56, 10.5, 1.2}) < 0.1,
          "GRM21 example 1 (with the sign of P(1,1) corrected)");

    // GRM21, Example 2.
    Matrix A2(6, 6);
    A2.data = {13.8966, 15.3103, 14.1873, 2.3800,  15.0253, 10.9443, 6.3420, 15.9040, 15.0937, 9.9673,  5.1019,  2.7725,
               19.0044, 3.7375,  5.5205,  19.1949, 10.1191, 2.9859,  0.6889, 9.7953,  13.5941, 6.8077,  13.9815, 5.1502,
               8.7749,  8.9117,  13.1020, 11.7054, 17.8181, 16.8143, 7.6312, 12.9263, 3.2522,  4.4762,  19.1858, 5.0856};
    const auto e2 = octant_factorization(A2);
    const double dP = distance(e2.P, {0, 0, 1, 0, 0, 0, 0, 1, -3.3515, -11.9955, 0, 0, 1, -0.7279, 4.0998, 13.5268, -0.8931, 0,
                                      0, 0.0146, -0.8436, 1.3279, -0.2703, 1, 0, 0, -1.2767, -5.7630, 1, 0, 0, 0, 0, 1, 0, 0});
    const double dC = distance(e2.C, {14.1873, 5.0185, -0.4413, -64.2317, 1.7108, 2.3800, 15.0937, 5.0633, 0, 0, -11.0731, 9.9673,
                                      5.5205, 0, 0, 0, 0, 19.1949, 13.5941, 0, 0, 0, 0, 6.8077, 13.1020, -0.4537, 0, 0, 2.9522, 11.7054,
                                      3.2522, 10.6245, -50.6286, -210.6023, 15.0712, 4.4762});
    // The data are printed with four decimals and the last columns amplify that rounding.
    check(dP < 1e-3 && dC < 1e-3, "GRM21 example 2: differences " + testing::num(dP) + " (P), " + testing::num(dC) + " (C)");

    // The octant form is the ZW form with permuted columns: k <-> n/2 - 1 - k in each half.
    const auto zw = zw_factorization(A2);
    bool same = true;
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t j = 0; j < 6; ++j) same = same && zw.P(i, j) == e2.P(i, j < 3 ? 2 - j : 8 - j);
    check(same, "octant = ZW with permuted columns");

    // Exact integer factorization: A = L1 L2 with nested unimodular blocks.
    const IM unimodular({{1, 2, 0, 0}, {3, 7, 1, 0}, {2, 5, 2, 1}, {0, 1, 1, 2}});
    const auto lu = generalized_abs(unimodular, {{0}, {1}, {2}, {3}}, {{0}, {1}, {2}, {3}}, {{0}, {1}, {2}, {3}});
    check(lu.completed && multiply(unimodular, lu.P) == lu.C && lu.C(0, 1).is_zero() && lu.C(2, 3).is_zero(),
          "integer LU, exact");
    const IM M({{2, 1, 0, 1}, {4, 1, 0, 9}, {5, 3, 1, -7}, {1, 1, 0, 1}});
    const auto iwz = wz_factorization(M);  // corner block (2 1; 1 1), determinant 1
    check(iwz.completed && has_shape(iwz.C, 'W', null) && has_shape(iwz.P, 'Z', null) && multiply(M, iwz.P) == iwz.C,
          "integer WZ, exact");

    // Remark 1 of GRM21 asks only for unimodular DIAGONAL blocks.  Here they are 1, -1, 1, but the second
    // pivot is -2 and the third direction would be (-1/2, 1/2, 1): no integer factorization of this kind.
    const IM R({{1, 1, 0}, {1, -1, 1}, {0, 0, 1}});
    const IndexBlocks natural{{0}, {1}, {2}};
    const auto failed = generalized_abs(R, natural, natural, natural);
    check(!failed.completed && failed.failed_block == 1, "GRM21 remark 1: diagonal blocks are not enough");
    Matrix Rd(3, 3);
    for (std::size_t k = 0; k < 9; ++k) Rd.data[k] = R.data[k].to_double();
    const auto real = generalized_abs(Rd, natural, natural, natural);
    check(real.completed && real.P(0, 2) == -0.5 && real.P(1, 2) == 0.5, "GRM21 remark 1: the real P is not integer");
    int thrown = 0;
    try { generalized_abs(R, natural, {{0}, {0}, {1}}, natural); } catch (const std::invalid_argument&) { ++thrown; }
    try { octant_factorization(R); } catch (const std::invalid_argument&) { ++thrown; }
    check(thrown == 2, "wrong index blocks are refused");
}

int main() {
    test_bigint();
    test_single_equation();
    test_counterexample();
    test_random_systems();
    test_all_solutions();
    test_large_numbers();
    test_reduction();
    test_interlocking();
    return testing::finish();
}
