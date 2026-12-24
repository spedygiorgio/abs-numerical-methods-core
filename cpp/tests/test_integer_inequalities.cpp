// test_integer_inequalities.cpp - all the integer solutions of A x <= b and integer LP for m <= n (Esmaeili, Mahdavi-Amiri,
// Spedicato 2001).  Everything is exact, so every check is an equality; the references are enumerations.
#include <map>
#include <set>

#include "absla/integer_inequalities.hpp"
#include "testing.hpp"

using namespace absla;
using namespace testing;

namespace {

std::mt19937 rng(2001);
long long pick(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng); }
IntegerMatrix random_integers(std::size_t m, std::size_t n, int size) {
    IntegerMatrix A(m, n);
    for (BigInt& t : A.data) t = BigInt(pick(-size, size));
    return A;
}
IntegerVector random_integers(std::size_t n, int size) {
    IntegerVector v(n);
    for (BigInt& t : v) t = BigInt(pick(-size, size));
    return v;
}
bool satisfies(const IntegerMatrix& A, const IntegerVector& x, const IntegerVector& b) {
    const IntegerVector y = multiply(A, x);
    for (std::size_t i = 0; i < y.size(); ++i)
        if (y[i] > b[i]) return false;
    return true;
}
std::string text(const IntegerVector& v) {
    std::string s;
    for (const BigInt& t : v) s += t.to_string() + " ";
    return s;
}

// Matrices with an interesting delta: random ones, some with a row multiplied.
IntegerMatrix test_matrix(std::size_t m, std::size_t n) {
    IntegerMatrix A = random_integers(m, n, 3);
    if (m && pick(0, 2) == 0) {
        const std::size_t i = std::size_t(pick(0, int(m) - 1));
        for (std::size_t j = 0; j < n; ++j) A(i, j) *= BigInt(pick(2, 4));
    }
    return A;
}

// Theorem 3.2: every solution in a box is  xbar - M eta + N^T q  with one xbar of the cell and one eta; and nothing else is.
void test_formula() {
    bool diagonal = true, feasible = true, inside = true, count = true, once = true, all = true, paper_count = true;
    int tried = 0, larger = 0;
    for (int trial = 0; trial < 400; ++trial) {
        const std::size_t n = std::size_t(pick(1, 3)), m = std::size_t(pick(1, int(n)));
        const IntegerMatrix A = test_matrix(m, n);
        const IntegerVector b = random_integers(m, 9);
        const IntegerPolyhedron s = solve_integer_inequalities(A, b);
        if (!s.full_rank) continue;
        ++tried;
        const IntegerMatrix D = multiply(A, s.M);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j) diagonal = diagonal && D(i, j) == (i == j ? s.period[i] : BigInt(0));
        feasible = feasible && satisfies(A, s.point, b);
        // The cell, indexed by the value of A x: points with the same value differ by the null space.
        std::map<std::string, int> cell;
        s.for_each_cell_point([&](const IntegerVector& x) {
            const IntegerVector y = multiply(A, x);
            for (std::size_t i = 0; i < m; ++i) inside = inside && y[i] <= b[i] && b[i] - y[i] < s.period[i];
            ++cell[text(y)];
            return true;
        });
        count = count && BigInt(int(cell.size())) == s.cell_points;
        for (const auto& c : cell) once = once && c.second == 1;
        // All the integer points of a box.
        const int R = n == 3 ? 5 : 12;
        IntegerVector x(n, BigInt(-R));
        for (;;) {
            if (satisfies(A, x, b)) {
                IntegerVector y = multiply(A, x);
                for (std::size_t i = 0; i < m; ++i) y[i] += s.period[i] * floor_div(b[i] - y[i], s.period[i]);
                all = all && cell.count(text(y)) == 1;
            }
            std::size_t k = 0;
            while (k < n && x[k] == BigInt(R)) x[k++] = BigInt(-R);
            if (k == n) break;
            x[k] += BigInt(1);
        }
        // With the periods of the paper the cell has delta^(m-1) points, and not delta^m.
        const IntegerPolyhedron p = solve_integer_inequalities(A, b, {}, false);
        BigInt expected(1);
        for (std::size_t i = 1; i < m; ++i) expected *= p.delta;
        paper_count = paper_count && p.cell_points == expected && s.cell_points <= p.cell_points;
        larger += s.cell_points < p.cell_points;
        if (expected < BigInt(3000)) {
            BigInt k(0);
            p.for_each_cell_point([&](const IntegerVector& z) {
                inside = inside && satisfies(A, z, b);
                k += BigInt(1);
                return true;
            });
            paper_count = paper_count && k == expected;
        }
    }
    check(tried > 300 && diagonal, "A M = diag(period), " + std::to_string(tried) + " random systems");
    check(feasible, "the point given satisfies A x <= b");
    check(inside, "the points of the cell satisfy A x <= b, with slacks below the periods");
    check(count && once, "their number is prod(period) / delta, each once");
    check(all, "every solution in a box comes from a point of the cell");
    check(paper_count, "with the periods of the paper the cell has delta^(m-1) points");
    check(larger > 50, "the smallest periods give a smaller cell in " + std::to_string(larger) + " cases");
}

// The matrix M of the paper: delta A_W^{-T} from the recurrence of Remark 3.1, with the full Abaffian and w_i = z_i.  Ours can
// differ by vectors of the null space only.
void test_paper_recurrence() {
    bool determinant = true, integer = true, same = true;
    for (int trial = 0; trial < 60; ++trial) {
        const std::size_t n = std::size_t(pick(2, 5)), m = std::size_t(pick(1, int(n)));
        const IntegerMatrix A = test_matrix(m, n);
        const IntegerPolyhedron s = solve_integer_inequalities(A, IntegerVector(m), {}, false);
        if (!s.full_rank) continue;
        IntegerMatrix H = IntegerMatrix::identity(n);
        BigInt delta(1);
        // The columns of A_W^{-T}, multiplied by the product of the delta_i met so far.
        std::vector<IntegerVector> R;
        for (std::size_t i = 0; i < m; ++i) {
            const IntegerVector a = A.row(i);
            const GcdCombination g = gcd_combination(multiply(H, a));
            const IntegerVector p = multiply(transpose(H), g.z);
            for (IntegerVector& v : R) {                 // (I - p a^T / g) v, times g
                const BigInt f = dot(a, v);
                for (std::size_t j = 0; j < n; ++j) v[j] = v[j] * g.gcd - f * p[j];
            }
            IntegerVector last = p;
            for (BigInt& t : last) t *= delta;
            R.push_back(last);
            delta *= g.gcd;
            update_integer_abaffian(H, a, g.z);
        }
        determinant = determinant && delta == s.delta;
        for (std::size_t j = 0; j < m; ++j) {
            IntegerVector difference(n);
            for (std::size_t i = 0; i < n; ++i) difference[i] = R[j][i] - s.M(i, j);
            for (const BigInt& t : multiply(A, difference)) same = same && t.is_zero();
            integer = integer && dot(A.row(j), R[j]) == s.delta;
        }
    }
    check(determinant, "the product of the gcds of the ABS steps is the determinant of the Hermite form");
    check(integer && same, "M = delta A_W^{-T} of the paper, up to the null space");
}

// The integer LP against the enumeration of the cell, by the group and by the search.
void test_lp() {
    int optimal = 0, unbounded = 0, gap = 0;
    bool right = true, rays = true, multipliers = true, bounds = true, search = true;
    for (int trial = 0; trial < 1500; ++trial) {
        const std::size_t n = std::size_t(pick(1, 5)), m = std::size_t(pick(1, int(n)));
        const IntegerMatrix A = test_matrix(m, n);
        const IntegerVector b = random_integers(m, 30);
        // Mostly bounded problems: c is a combination of the rows with nonnegative coefficients, sometimes fractional.
        IntegerVector c = random_integers(n, 4);
        if (pick(0, 5) != 0) {
            c.assign(n, BigInt(0));
            BigInt g(0);
            for (std::size_t i = 0; i < m; ++i) {
                const BigInt u(pick(0, 4));
                for (std::size_t j = 0; j < n; ++j) c[j] += u * A(i, j);
            }
            for (const BigInt& t : c) g = gcd(g, t);
            if (!g.is_zero())
                for (BigInt& t : c) t /= g;
        }
        const IntegerPolyhedron s = solve_integer_inequalities(A, b);
        const IntegerLpResult r = solve_integer_lp(c, A, b);
        if (!s.full_rank) {
            right = right && r.status == IntegerLpStatus::RankDeficient;
            continue;
        }
        right = right && satisfies(A, r.x, b) && dot(c, r.x) == r.value;
        if (r.status == IntegerLpStatus::Unbounded) {
            ++unbounded;
            rays = rays && satisfies(A, r.ray, IntegerVector(m)) && dot(c, r.ray) > BigInt(0);
            continue;
        }
        IntegerVector scaled(n);
        for (std::size_t j = 0; j < n; ++j) scaled[j] = c[j] * r.denominator;
        multipliers = multipliers && multiply(transpose(A), r.multipliers) == scaled;
        for (const BigInt& u : r.multipliers) multipliers = multipliers && u.sign() >= 0;
        bounds = bounds && r.value <= r.bound;
        gap += r.value < r.bound;
        IntegerLpOptions o, whole;
        o.max_group = 0;
        const IntegerLpResult q = solve_integer_lp(c, A, b, o);
        whole.search_first = false;                       // r may come from either method
        const IntegerLpResult t = solve_integer_lp(c, A, b, whole);
        search = search && t.status == IntegerLpStatus::Optimal && t.value == r.value && satisfies(A, t.x, b) && t.by_group;
        search = search && q.status == IntegerLpStatus::Optimal && q.value == r.value && satisfies(A, q.x, b) &&
                 !q.by_group;
        if (s.cell_points > BigInt(20000)) continue;
        ++optimal;
        BigInt best = dot(c, s.point);
        s.for_each_cell_point([&](const IntegerVector& x) {
            best = std::max(best, dot(c, x));
            return true;
        });
        right = right && r.status == IntegerLpStatus::Optimal && r.value == best;
    }
    check(right && optimal > 800, "integer LP: the best point of the cell, " + std::to_string(optimal) + " problems");
    check(multipliers && bounds, "  multipliers u >= 0 with c = A^T u, value <= u^T b");
    check(gap > 200, "  the optimum is below the rounded real one in " + std::to_string(gap) + " cases");
    check(rays && unbounded > 50, "  unbounded: a direction that proves it, " + std::to_string(unbounded) + " problems");
    check(search, "  the search finds the same optimum as the group");
}

// Costs that do not fit in 64 bits, long steps, a large delta and the limit of the search.
void test_lp_large() {
    const BigInt big("123456789012345678901234567890");
    IntegerMatrix A({{BigInt(2), BigInt(1)}, {BigInt(0), BigInt(3)}});
    const IntegerVector b{BigInt(7), BigInt(8)};
    // u = (big, 1):  c = (2 big, big + 3)
    IntegerLpOptions table;
    table.search_first = false;
    const IntegerLpResult r = solve_integer_lp({big * BigInt(2), big + BigInt(3)}, A, b, table);
    // The slacks (t1, t2) are such that 8 - t2 = 3 x2 and 7 - t1 - x2 is even: t1 = 0 needs x2 = 1, t2 = 5.
    check(r.status == IntegerLpStatus::Optimal && r.by_group && r.x == IntegerVector({BigInt(3), BigInt(1)}), "costs of 97 bits");

    bool same = true;
    int problems = 0;
    for (int trial = 0; trial < 6; ++trial) {
        const std::size_t n = 5;
        const IntegerMatrix B = random_integers(n, n, 6);
        IntegerVector c(n), d = random_integers(n, 100);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) c[j] += BigInt(int(i) + 1) * B(i, j);
        IntegerLpOptions o;
        o.search_first = false;
        const IntegerLpResult g = solve_integer_lp(c, B, d, o);
        if (g.status != IntegerLpStatus::Optimal || !g.by_group) continue;
        o.max_group = 0;
        const IntegerLpResult q = solve_integer_lp(c, B, d, o);
        same = same && q.value == g.value;
        ++problems;
    }
    check(same && problems >= 4, "delta of some thousands: group and search agree");

    IntegerLpOptions o;
    o.max_group = 0;
    o.max_nodes = 3;
    const IntegerMatrix B = random_integers(8, 8, 9);
    IntegerVector c(8);
    for (std::size_t i = 0; i < 8; ++i)
        for (std::size_t j = 0; j < 8; ++j) c[j] += B(i, j);
    const IntegerVector d = random_integers(8, 100);
    const IntegerLpResult q = solve_integer_lp(c, B, d, o);
    check(q.status == IntegerLpStatus::StepLimit && satisfies(B, q.x, d) && dot(c, q.x) == q.value && q.value <= q.bound,
          "limit on the steps: a feasible point and a bound");
}

void test_special() {
    // One inequality: 6 x + 10 y <= 7 is 3 x + 5 y <= 3.
    const IntegerMatrix A({{BigInt(6), BigInt(10)}});
    const IntegerPolyhedron s = solve_integer_inequalities(A, {BigInt(7)});
    check(s.delta == BigInt(2) && s.cell_points == BigInt(1) && dot(A.row(0), s.point) == BigInt(6), "6 x + 10 y <= 7");
    const IntegerLpResult r = solve_integer_lp({BigInt(3), BigInt(5)}, A, {BigInt(7)});
    check(r.status == IntegerLpStatus::Optimal && r.value == BigInt(3) && r.bound == BigInt(3), "  max 3 x + 5 y = 3");
    // m = n and u > 0: one optimal point only (Theorem 3.3 (c) says infinitely many).
    const IntegerMatrix I = IntegerMatrix::identity(2);
    check(solve_integer_lp({BigInt(1), BigInt(1)}, I, {BigInt(4), BigInt(-5)}).x == IntegerVector({BigInt(4), BigInt(-5)}), "bounds only");
    // No inequality, no objective, no unknowns.
    check(solve_integer_lp(IntegerVector(3), IntegerMatrix(0, 3), {}).status == IntegerLpStatus::Optimal &&
              solve_integer_lp({BigInt(0), BigInt(2)}, IntegerMatrix(0, 2), {}).status == IntegerLpStatus::Unbounded &&
              solve_integer_lp({}, IntegerMatrix(0, 0), {}).status == IntegerLpStatus::Optimal, "no inequalities");
    int points = 0;
    solve_integer_inequalities(IntegerMatrix(0, 2), {}).for_each_cell_point([&](const IntegerVector&) { return ++points, true; });
    check(points == 1, "  one point in the cell");
    check(solve_integer_lp({BigInt(0), BigInt(0)}, A, {BigInt(7)}).status == IntegerLpStatus::Optimal, "objective zero");
    const IntegerMatrix D({{BigInt(1), BigInt(2)}, {BigInt(2), BigInt(4)}}), T({{BigInt(1)}, {BigInt(2)}});
    check(!solve_integer_inequalities(D, IntegerVector(2)).full_rank && !solve_integer_inequalities(T, IntegerVector(2)).full_rank,
          "dependent rows, more rows than unknowns: refused");
    // Section 2.2.
    const IntegerMatrix E({{BigInt(3), BigInt(-5), BigInt(7)}});
    check(solve_integer_lp_equalities({BigInt(6), BigInt(-10), BigInt(14)}, E, {BigInt(4)}).value == BigInt(8), "equations: c = 2 a");
    const IntegerLpResult e = solve_integer_lp_equalities({BigInt(1), BigInt(0), BigInt(0)}, E, {BigInt(4)});
    check(e.status == IntegerLpStatus::Unbounded && dot(E.row(0), e.ray).is_zero() && e.ray[0] > BigInt(0), "  unbounded");
    check(solve_integer_lp_equalities({BigInt(1), BigInt(1)}, A, {BigInt(7)}).status == IntegerLpStatus::NoSolution, "  no solution");
}

}  // namespace

int main() {
    test_special();
    test_formula();
    test_paper_recurrence();
    test_lp();
    test_lp_large();
    return finish();
}
