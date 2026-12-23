// test_simplex.cpp - simplex method on the Abaffian of implicit LX (simplex_lx.hpp).  Yardsticks: enumeration of all the bases on small
// problems, the interior point method of linear_programming.hpp on larger ones, and proofs checked on the data.
#include "testing.hpp"
using namespace absla;
using namespace testing;

namespace {

const double inf = std::numeric_limits<double>::infinity();

Matrix matrix(std::initializer_list<std::initializer_list<double>> rows) {
    Matrix A(rows.size(), rows.begin()->size());
    std::size_t k = 0;
    for (const auto& row : rows) for (double t : row) A.data[k++] = t;
    return A;
}
// The minimum over all the vertices: every choice of rank basic variables, the others at one of their bounds.  +inf if there is none.
// The problems given to it are bounded.
double by_enumeration(const StandardLp& lp) {
    const std::size_t m = lp.A.rows, n = lp.A.cols;
    double best = inf;
    std::vector<int> state(n, 0);                                         // 0 at zero, 1 at u, 2 basic
    for (;;) {
        std::size_t basic = 0;
        bool usable = true;
        for (std::size_t j = 0; j < n; ++j) basic += state[j] == 2, usable = usable && !(state[j] == 1 && !std::isfinite(lp.u[j]));
        if (usable && basic == m) {
            Matrix B(m, m);
            Vector v = lp.b;
            std::vector<std::size_t> which;
            for (std::size_t j = 0; j < n; ++j) {
                if (state[j] == 2) which.push_back(j);
                if (state[j] == 1) for (std::size_t i = 0; i < m; ++i) v[i] -= lp.A(i, j) * lp.u[j];
            }
            for (std::size_t i = 0; i < m; ++i) for (std::size_t l = 0; l < m; ++l) B(i, l) = lp.A(i, which[l]);
            const Vector xb = ref::lu_solve(B, v);
            double value = 0;
            bool good = true;
            for (std::size_t l = 0; l < m; ++l) {
                good = good && std::isfinite(xb[l]) && xb[l] > -1e-9 && xb[l] < lp.u[which[l]] + 1e-9;
                value += lp.c[which[l]] * xb[l];
            }
            for (std::size_t j = 0; j < n; ++j) if (state[j] == 1) value += lp.c[j] * lp.u[j];
            if (good) best = std::min(best, value);
        }
        std::size_t j = 0;
        while (j < n && state[j] == 2) state[j++] = 0;
        if (j == n) return best;
        ++state[j];
    }
}
StandardLp random_lp(std::size_t m, std::size_t n, unsigned seed, bool integers) {
    StandardLp lp;
    std::mt19937 g(seed);
    std::uniform_int_distribution<int> small(-3, 3);
    std::uniform_real_distribution<double> d(-1, 1);
    const auto draw = [&] { return integers ? double(small(g)) : d(g); };
    lp.A = Matrix(m, n);
    lp.c.resize(n), lp.u.resize(n);
    for (double& t : lp.A.data) t = draw();
    for (double& t : lp.c) t = draw();
    Vector x(n);
    for (std::size_t j = 0; j < n; ++j) lp.u[j] = 1 + std::fabs(draw()), x[j] = g() % 3 == 0 ? 1.0 : 0.0;
    lp.b = matvec(lp.A, x);
    if (g() % 4 == 0) for (double& t : lp.b) t += 3 * draw();                    // often without solution
    return lp;
}
// Check an answer on the data alone.
bool proved(const StandardLp& lp, const SimplexResult& r, double tol = 1e-7) {
    const std::size_t m = lp.A.rows, n = lp.A.cols;
    const auto u = [&](std::size_t j) { return lp.u.empty() ? inf : lp.u[j]; };
    if (r.status == LpStatus::Stalled) return false;
    if (r.status != LpStatus::Unbounded) {
        const Vector g = matTvec(lp.A, r.y);
        double value = dot(lp.b, r.y), size = 1, scale = 1;
        for (double t : r.y) scale = std::max(scale, std::fabs(t));
        const bool optimal = r.status == LpStatus::Optimal;
        for (std::size_t j = 0; j < n; ++j) {
            const double red = (optimal ? lp.c[j] : 0.0) - g[j];
            if (red >= 0) continue;
            if (std::isfinite(u(j))) value += u(j) * red;
            else if (red < -tol * scale) return false;
        }
        if (!optimal) return std::fabs(value - 1) < tol * scale;
        size += std::fabs(r.objective);
        if (std::fabs(value + lp.offset - r.objective) > tol * size) return false;
    }
    double xs = 1;
    for (double t : r.x) xs = std::max(xs, std::fabs(t));
    const Vector Ax = matvec(lp.A, r.x);
    for (std::size_t i = 0; i < m; ++i) if (std::fabs(Ax[i] - lp.b[i]) > tol * xs) return false;
    for (std::size_t j = 0; j < n; ++j) if (r.x[j] < 0 || r.x[j] > u(j)) return false;
    if (r.status == LpStatus::Unbounded) {
        double rs = 1;
        for (double t : r.ray) rs = std::max(rs, std::fabs(t));
        const Vector d = matvec(lp.A, r.ray);
        for (double t : d) if (std::fabs(t) > tol * rs) return false;
        for (std::size_t j = 0; j < n; ++j) if (r.ray[j] < 0 || (r.ray[j] > 0 && std::isfinite(u(j)))) return false;
        return std::fabs(dot(lp.c, r.ray) + 1) < tol;
    }
    return true;
}
const SimplexPricing prices[] = {SimplexPricing::Dantzig, SimplexPricing::SteepestEdge};

}  // namespace

int main() {
    // ---- against the enumeration of all the vertices ------------------------------------------------------------------------
    for (SimplexPricing p : prices)
        for (bool integers : {false, true}) {
            int wrong = 0, infeasible = 0, unproved = 0;
            for (unsigned seed = 0; seed < 300; ++seed) {
                const StandardLp lp = random_lp(3, 7, seed, integers);
                if (solve_implicit(lp.A, lp.b).rank < 3) continue;                        // the enumeration needs full rank
                SimplexOptions o;
                o.pricing = p;
                const SimplexResult r = solve_simplex(lp, o);
                const double best = by_enumeration(lp);
                infeasible += best == inf;
                wrong += best == inf ? r.status != LpStatus::Infeasible
                                     : r.status != LpStatus::Optimal || std::fabs(r.objective - best) > 1e-8 * (1 + std::fabs(best));
                unproved += !proved(lp, r);
            }
            check(wrong == 0 && unproved == 0 && infeasible > 20,
                  std::string(p == SimplexPricing::Dantzig ? "Dantzig" : "steepest edge") + (integers ? ", small integers" : ", real data") +
                      ": 300 problems, wrong " + std::to_string(wrong) + ", not proved " + std::to_string(unproved) + ", infeasible " + std::to_string(infeasible));
        }
    // ---- H after many updates (21) = H of the ABS engine with z = w = e_k, k in the final basis --------------------------------
    {
        StandardLp lp = random_lp(8, 20, 5, false);
        lp.b = matvec(lp.A, Vector(20, 0.6));                                       // compatible
        SimplexOptions o;
        o.scale = false;
        SimplexLx s(lp, o);
        const SimplexResult r = s.solve();
        // Any order of the basis gives the same H: take the one of implicit LX with pivots.
        Matrix B(8, 8);
        Parameters prm;
        std::vector<std::size_t> left = r.basis;
        prm.on_start = [&] { left = r.basis; };
        prm.z = [&](const State& st) {
            std::size_t best = 0;
            for (std::size_t l = 1; l < left.size(); ++l) if (std::fabs(st.s[left[l]]) > std::fabs(st.s[left[best]])) best = l;
            const std::size_t k = left[best];
            left.erase(left.begin() + std::ptrdiff_t(best));
            return unit(20, k);
        };
        const GenericResult g = solve_generic(lp.A, lp.b, prm);
        const Matrix H = s.abaffian();
        double worst = 0;
        for (std::size_t q = 0; q < H.data.size(); ++q) worst = std::max(worst, std::fabs(H.data[q] - g.H.data[q]));
        check(r.iterations >= 4 && worst < 1e-10, "Abaffian after " + std::to_string(r.iterations) + " updates = ABS engine: " + num(worst));
        const Vector rc = matvec(H, lp.c), z = matTvec(lp.A, r.y);
        worst = 0;
        for (std::size_t j = 0; j < 20; ++j) worst = std::max(worst, std::fabs(rc[j] - (lp.c[j] - z[j])));
        check(worst < 1e-10, "H c = reduced costs: " + num(worst));
    }
    // ---- against the interior point method, larger problems ---------------------------------------------------------------------
    for (SimplexPricing p : prices)
        for (unsigned seed = 0; seed < 4; ++seed) {
            StandardLp lp = random_lp(40, 100, 100 + 4 * seed, false);
            Vector x(100);
            std::mt19937 g(seed);
            for (std::size_t j = 0; j < 100; ++j) x[j] = g() % 2 ? 0.5 : 0.0;
            lp.b = matvec(lp.A, x);                                              // compatible
            if (seed % 2) for (std::size_t j = 0; j < 100; ++j) lp.u[j] = j % 3 ? lp.u[j] : inf;
            SimplexOptions o;
            o.pricing = p;
            const SimplexResult r = solve_simplex(lp, o);
            const LpResult ip = solve_lp(lp);
            check(proved(lp, r) && (ip.status == LpStatus::Optimal ? r.status == LpStatus::Optimal && std::fabs(r.objective - ip.objective) < 1e-6 * (1 + std::fabs(ip.objective))
                                                                    : r.status == ip.status),
                  "40 x 100: " + num(r.objective) + ", interior point " + num(ip.objective) + ", iterations " + std::to_string(r.iterations));
        }
    // ---- degenerate problems --------------------------------------------------------------------------------------------------------
    {
        // Beale (1955): the simplex method with the largest coefficient rule cycles, with period 6.
        StandardLp lp;
        lp.A = matrix({{0.25, -60, -0.04, 9, 1, 0, 0}, {0.5, -90, -0.02, 3, 0, 1, 0}, {0, 0, 1, 0, 0, 0, 1}});
        lp.b = {0, 0, 1};
        lp.c = {-0.75, 150, -0.02, 6, 0, 0, 0};
        for (SimplexPricing p : prices)
            for (bool scale : {false, true}) {
                SimplexOptions o;
                o.pricing = p, o.scale = scale;
                SimplexLx s(lp, o);
                s.set_basis({4, 5, 6});
                const SimplexResult r = s.solve();
                check(proved(lp, r) && std::fabs(r.objective + 0.05) < 1e-12, "Beale's cycling example, iterations " + std::to_string(r.iterations));
            }
        // Assignment problems: 2 n - 1 independent equations out of 2 n, very degenerate.  Known optimum: a permutation of zeros.
        for (std::size_t k : {4, 8, 12}) {
            StandardLp a;
            a.A = Matrix(2 * k, k * k);
            a.b.assign(2 * k, 1.0), a.c.resize(k * k);
            std::mt19937 g{unsigned(k)};
            for (std::size_t i = 0; i < k; ++i)
                for (std::size_t j = 0; j < k; ++j) {
                    a.A(i, i * k + j) = a.A(k + j, i * k + j) = 1;
                    a.c[i * k + j] = j == (3 * i + 1) % k && k % 3 ? 0 : 1 + double(g() % 5);
                }
            const SimplexResult r = solve_simplex(a);
            bool vertex = true;
            for (double t : r.x) vertex = vertex && (std::fabs(t) < 1e-12 || std::fabs(t - 1) < 1e-12);
            check(proved(a, r) && vertex && r.basis.size() == 2 * k - 1 && (k % 3 == 0 || std::fabs(r.objective) < 1e-12),
                  "assignment " + std::to_string(k) + ": " + num(r.objective));
        }
    }
    // ---- no solution --------------------------------------------------------------------------------------------------------------------
    {
        StandardLp lp;
        lp.A = matrix({{1, 1, 0}, {2, 2, 0}});
        lp.b = {1, 3}, lp.c = {1, 1, 1};
        SimplexResult r = solve_simplex(lp);
        check(r.status == LpStatus::Infeasible && proved(lp, r), "equations that contradict each other: proof");
        lp.A = matrix({{1, 1, 0}, {0, 1, 1}});
        lp.b = {-1, 3};
        r = solve_simplex(lp);
        check(r.status == LpStatus::Infeasible && proved(lp, r), "no nonnegative solution: proof");
        lp.b = {5, 3}, lp.u = {1, 2, 9};
        r = solve_simplex(lp);
        check(r.status == LpStatus::Infeasible && proved(lp, r), "upper bounds too small: proof");
        lp.A = matrix({{1, -1, 0}, {0, 1, -1}});
        lp.b = {1, 1}, lp.c = {-1, 0, 0}, lp.u.clear();
        r = solve_simplex(lp);
        check(r.status == LpStatus::Unbounded && proved(lp, r), "unbounded: feasible point and ray");
        lp.A = matrix({{1, -1, 0, 1}, {0, 1, -1, 0}}), lp.c = {-1e-12, 0, 0, 1};
        r = solve_simplex(lp);
        check(r.status == LpStatus::Unbounded && proved(lp, r), "unbounded with a slope of 1e-12");
    }
    // ---- sequences of problems ---------------------------------------------------------------------------------------------------------
    {
        StandardLp lp = random_lp(30, 80, 9, false);
        Vector x(80, 0.4);
        lp.b = matvec(lp.A, x);
        SimplexLx s(lp);
        const int first = s.solve().iterations;
        int warm = 0, cold = 0, wrong = 0;
        std::size_t dual = 0;
        std::mt19937 g(1);
        std::uniform_real_distribution<double> d(-1, 1);
        for (int k = 0; k < 30; ++k) {
            if (k % 3 == 0) {
                for (double& t : lp.c) t += 0.05 * d(g);
                s.set_costs(lp.c);
            } else if (k % 3 == 1) {
                for (double& t : x) t = std::max(0.0, t + 0.05 * d(g));
                lp.b = matvec(lp.A, x);
                s.set_rhs(lp.b);
            } else {
                for (double& t : lp.u) t *= 1 + 0.05 * d(g);
                s.set_bounds(lp.u);
            }
            const SimplexResult r = s.solve(), again = solve_simplex(lp);
            warm += r.iterations, cold += again.iterations, dual += r.dual;
            wrong += !proved(lp, r) || r.status != again.status || std::fabs(r.objective - again.objective) > 1e-8 * (1 + std::fabs(r.objective));
        }
        check(wrong == 0 && dual > 0, "30 changes of c, b, u: same optimum as from the start, dual iterations " + std::to_string(dual));
        check(warm * 3 < cold, "iterations: first " + std::to_string(first) + ", then " + std::to_string(warm) + " instead of " + std::to_string(cold));
        // A redundant equation that a new b makes contradictory.
        StandardLp two;
        two.A = matrix({{1, 1, 0}, {2, 2, 0}}), two.b = {1, 2}, two.c = {1, 2, 1};
        SimplexLx t(two);
        const bool before = t.solve().status == LpStatus::Optimal;
        two.b = {1, 3};
        t.set_rhs(two.b);
        const SimplexResult r = t.solve();
        t.set_rhs({3, 6});
        check(before && r.status == LpStatus::Infeasible && proved(two, r) && t.solve().objective == 3, "a redundant equation becomes contradictory, and back");
    }
    // ---- units: the answer does not depend on them ----------------------------------------------------------------------------------------
    for (double f : {1e-12, 1e-6, 1e6, 1e12}) {
        StandardLp lp = random_lp(10, 25, 16, false);
        lp.b = matvec(lp.A, Vector(25, 0.5));
        const double one = solve_simplex(lp).objective;
        StandardLp scaled = lp;
        for (double& t : scaled.b) t *= f;
        for (double& t : scaled.u) t *= f;
        for (double& t : scaled.c) t *= f;
        const SimplexResult r = solve_simplex(scaled);
        check(r.status == LpStatus::Optimal && std::fabs(r.objective / (f * f) - one) < 1e-9 * (1 + std::fabs(one)), "data multiplied by " + num(f));
    }
    // ---- options ------------------------------------------------------------------------------------------------------------------------------
    {
        const StandardLp lp = random_lp(20, 50, 21, false);
        SimplexOptions o;
        o.max_iter = 2;
        check(solve_simplex(lp, o).status == LpStatus::Stalled, "iteration limit: reported");
        o.max_iter = 0, o.refactor = 3;
        const SimplexResult r = solve_simplex(lp, o);
        check(r.status == solve_simplex(lp).status && proved(lp, r) && r.factorisations > 3, "T computed again every 3 iterations: same answer");
        StandardLp bad = lp;
        bad.u[0] = -1;
        int refused = 0;
        try { solve_simplex(bad); } catch (const std::invalid_argument&) { ++refused; }
        bad = lp, bad.c.pop_back();
        try { solve_simplex(bad); } catch (const std::invalid_argument&) { ++refused; }
        check(refused == 2, "wrong data are refused");
    }
    return finish();
}
