// test_qp.cpp - quadratic programming with Xia's algorithm (quadratic_programming.hpp).
// Small problems are compared with the exhaustive search over all possible active sets.
#include "testing.hpp"
using namespace absla;
using namespace testing;

static double objective(const Matrix& G, const Vector& g, const Vector& x) {
    return 0.5 * dot(x, matvec(G, x)) + dot(g, x);
}
// Largest violation of the Kuhn-Tucker conditions (sufficient for optimality, G being positive definite).
static double kkt_error(const Matrix& G, const Vector& g, const LinearConstraints& c, const QpResult& r) {
    const Vector Gx = matvec(G, r.x), Al = matTvec(c.A, r.lambda);
    double e = 0;
    for (std::size_t j = 0; j < g.size(); ++j) e = std::max(e, std::fabs(Gx[j] + g[j] - Al[j]));
    for (std::size_t i = 0; i < c.A.rows; ++i) {
        const double s = dot(c.A.row(i), r.x.data(), g.size()) - c.b[i];
        e = std::max(e, i < c.equalities ? std::fabs(s) : std::max(-s, std::max(-r.lambda[i], std::fabs(s * r.lambda[i]))));
    }
    return e;
}
// Minimum over every subset of inequalities taken as equations; +inf if no subset is feasible.
static double exhaustive(const Matrix& G, const Vector& g, const LinearConstraints& c) {
    const std::size_t n = g.size(), m = c.A.rows, mi = m - c.equalities;
    double best = INFINITY;
    for (unsigned set = 0; set < (1u << mi); ++set) {
        std::vector<std::size_t> rows;
        for (std::size_t i = 0; i < m; ++i)
            if (i < c.equalities || (set >> (i - c.equalities) & 1u)) rows.push_back(i);
        const std::size_t k = rows.size();
        if (k > n) continue;
        Matrix K(n + k, n + k);
        Vector rhs(n + k);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) K(i, j) = G(i, j);
            for (std::size_t j = 0; j < k; ++j) K(i, n + j) = K(n + j, i) = c.A(rows[j], i);
            rhs[i] = -g[i];
        }
        for (std::size_t j = 0; j < k; ++j) rhs[n + j] = c.b[rows[j]];
        Vector x = ref::lu_solve(K, rhs);
        x.resize(n);
        bool feasible = true;
        for (std::size_t i = 0; i < m && feasible; ++i) {
            const double s = dot(c.A.row(i), x.data(), n) - c.b[i];
            feasible = i < c.equalities ? std::fabs(s) < 1e-7 : s > -1e-7;   // false for NaN too
        }
        if (feasible) best = std::min(best, objective(G, g, x));
    }
    return best;
}

int main() {
    // ---- random small problems against the exhaustive search --------------------------------------
    int solved = 0, infeasible = 0, wrong = 0;
    double worst = 0;
    std::size_t removals = 0;
    for (unsigned seed = 0; seed < 300; ++seed) {
        const std::size_t n = 4, m = 9;
        LinearConstraints c{random_matrix(m, n, 1000 + seed), random_vector(m, 2000 + seed), seed % 3};
        const Matrix G = spd_matrix(n, 3000 + seed);
        Vector g = random_vector(n, 4000 + seed);
        for (double& v : g) v *= 5;
        const QpResult r = solve_qp(G, g, c);
        const double best = exhaustive(G, g, c);
        removals += r.removals;
        if (r.status == QpResult::Status::Infeasible) {
            ++infeasible;
            wrong += best < INFINITY;
        } else {
            ++solved;
            wrong += !r.ok() || !(std::fabs(objective(G, g, r.x) - best) < 1e-7 * (1 + std::fabs(best)));
            worst = std::max(worst, kkt_error(G, g, c, r) / (1 + detail::max_abs(r.lambda)));
        }
    }
    check(wrong == 0, "300 random problems agree with the exhaustive search (" + std::to_string(solved) + " solved, " +
                          std::to_string(infeasible) + " infeasible)");
    check(solved > 50 && infeasible > 50 && removals > 50, "both outcomes and removals occur (" + std::to_string(removals) + " removals)");
    check(worst < 1e-9, "Kuhn-Tucker conditions, relative error " + num(worst));

    // ---- a larger one -----------------------------------------------------------------------------
    {
        const std::size_t n = 60, m = 150;
        LinearConstraints c{random_matrix(m, n, 5), Vector(m), 10};
        const Vector inside = random_vector(n, 6);
        const Vector v = matvec(c.A, inside);
        for (std::size_t i = 0; i < m; ++i) c.b[i] = v[i] - (i < 10 ? 0.0 : 0.1 * (i % 7));
        const Matrix G = spd_matrix(n, 7);
        Vector g = random_vector(n, 8);
        for (double& t : g) t *= 50;
        const QpResult r = solve_qp(G, g, c);
        const double e = kkt_error(G, g, c, r);
        check(r.ok() && e < 1e-8, "n = 60, 150 constraints: " + std::to_string(r.active.size()) + " active, " +
                                      std::to_string(r.removals) + " removals, Kuhn-Tucker error " + num(e));
    }
    // ---- equality constraints only: formulas (9.3)-(9.12) against the null-space solver of kkt.hpp ---
    {
        const std::size_t n = 12, m = 5;
        const Matrix G = spd_matrix(n, 71);
        Matrix A = random_matrix(m, n, 72);
        const Vector g = random_vector(n, 73);
        Vector b = random_vector(m, 74), minus_g(g);
        for (double& t : minus_g) t = -t;
        const QpResult r = solve_equality_qp(G, g, A, b);
        const KktResult k = solve_kkt_null_space(G, minus_g, A, b);
        check(r.ok() && max_abs_diff(r.x, k.p) < 1e-10, "equality constraints: same point as solve_kkt_null_space");
        // kkt.hpp writes G p + C^T lambda = g, hence the opposite sign.
        Vector l(k.lambda);
        for (double& t : l) t = -t;
        check(max_abs_diff(r.lambda, l) < 1e-9, "equality constraints: same multipliers");
        for (std::size_t j = 0; j < n; ++j) A(4, j) = A(0, j) + A(1, j);
        b[4] = b[0] + b[1];
        check(solve_equality_qp(G, g, A, b).ok(), "redundant equation skipped");
        b[4] += 1;
        check(solve_equality_qp(G, g, A, b).status == QpResult::Status::Infeasible, "contradictory equations detected");
    }
    // ---- programs in sequence: the answers must be those of solve_qp ---------------------------------
    {
        int programs = 0, none = 0, different = 0;
        std::size_t cold = 0, warm = 0;
        double worst_x = 0, worst_kkt = 0;
        for (unsigned seed = 0; seed < 60; ++seed) {
            const std::size_t n = 12, m = 40, me = seed % 4 == 0 ? 0 : 4;
            LinearConstraints c{random_matrix(m, n, 5000 + seed), Vector(m), me};
            if (seed % 4 == 2)                              // a redundant equation
                for (std::size_t j = 0; j < n; ++j) c.A(3, j) = c.A(0, j) - 2 * c.A(1, j);
            const Matrix G = spd_matrix(n, 6000 + seed);
            QpSequence sequence(G, c);
            Vector centre = random_vector(n, 7000 + seed), g = random_vector(n, 8000 + seed);
            for (unsigned t = 0; t < 50; ++t) {             // small changes, a large one every ten programs
                const double size = t % 10 == 9 ? 3.0 : 0.1;
                const Vector dc = random_vector(n, 100 * seed + t), dg = random_vector(n, 9000 + 100 * seed + t);
                for (std::size_t j = 0; j < n; ++j) centre[j] += size * dc[j], g[j] += 10 * size * dg[j];
                c.b = matvec(c.A, centre);
                for (std::size_t i = me; i < m; ++i) c.b[i] -= 0.1 * double(i % 5);
                if (t % 17 == 16) c.b[seed % 4 == 2 ? 3 : m - 1] += 100;      // often without solution
                const QpResult a = solve_qp(G, g, c), b = sequence.solve(g, c.b);
                ++programs;
                different += a.status != b.status;
                none += a.status == QpResult::Status::Infeasible;
                if (!a.ok() || !b.ok()) continue;
                cold += a.iterations, warm += b.iterations;
                worst_x = std::max(worst_x, max_abs_diff(a.x, b.x) / (1 + detail::max_abs(a.x)));
                worst_kkt = std::max(worst_kkt, kkt_error(G, g, c, b) / (1 + detail::max_abs(b.lambda)));
            }
        }
        check(different == 0 && none > 30, "QpSequence: same outcome as solve_qp on " + std::to_string(programs) + " programs (" +
                                               std::to_string(none) + " without solution)");
        check(worst_x < 1e-9 && worst_kkt < 1e-9, "QpSequence: same solutions " + num(worst_x) + ", Kuhn-Tucker " + num(worst_kkt));
        check(2 * warm < cold, "QpSequence: fewer steps (" + std::to_string(warm) + " against " + std::to_string(cold) + ")");
    }
    // ---- feasible points -----------------------------------------------------------------------------
    {
        // The unit square, its corner (1,1) described four times (a degenerate vertex).
        LinearConstraints c;
        c.A = Matrix(6, 2);
        const double rows[6][3] = {{1, 0, 0}, {0, 1, 0}, {-1, 0, -1}, {0, -1, -1}, {-1, -1, -2}, {-2, -1, -3}};
        for (int i = 0; i < 6; ++i) c.A(i, 0) = rows[i][0], c.A(i, 1) = rows[i][1], c.b.push_back(rows[i][2]);
        const QpResult p = find_feasible_point(c, {3.0, 5.0});
        check(p.ok() && max_abs_diff(p.x, {1.0, 1.0}) < 1e-14, "nearest point of the square to (3,5) is (1,1), degenerate vertex");
        check(max_abs_diff(find_feasible_point(c, {0.25, 0.5}).x, {0.25, 0.5}) < 1e-15, "a feasible point is left where it is");
        c.b[0] = 2;                                     // x_1 >= 2 and x_1 <= 1
        check(find_feasible_point(c, {0.0, 0.0}).status == QpResult::Status::Infeasible, "empty set detected");
    }
    Matrix no = Matrix::identity(3);
    no(1, 1) = 0;
    check(solve_qp(no, Vector(3, 1.0), {}).status == QpResult::Status::NotPositiveDefinite, "singular G reported");
    bool thrown = false;
    try {
        QpSequence bad(no, {});
    } catch (const std::domain_error&) {
        thrown = true;
    }
    check(thrown, "QpSequence: singular G reported");
    return finish();
}
