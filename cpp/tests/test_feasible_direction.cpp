// test_feasible_direction.cpp - the reduced gradient, gradient projection and projected
// quasi-Newton methods as members of one ABS class (feasible_direction.hpp).
// Test problems with known solutions: W. Hock, K. Schittkowski, Test Examples for Nonlinear
// Programming Codes, Springer 1981 (problem numbers HS...), those with linear constraints.
#include "testing.hpp"
using namespace absla;
using namespace testing;
using FD = FeasibleDirection;

struct Problem {
    std::string name;
    Objective f;
    LinearConstraints c;
    Vector x0;
    double best;
};

// Build constraints from rows {coefficients..., right-hand side}.
static LinearConstraints rows(std::size_t equalities, const std::vector<Vector>& r) {
    LinearConstraints c;
    c.A = Matrix(r.size(), r[0].size() - 1);
    for (std::size_t i = 0; i < r.size(); ++i) {
        std::copy(r[i].begin(), r[i].end() - 1, c.A.row(i));
        c.b.push_back(r[i].back());
    }
    c.equalities = equalities;
    return c;
}
static void lower_bounds(std::vector<Vector>& r, std::size_t n, double l) {
    for (std::size_t j = 0; j < n; ++j) {
        Vector v = unit(n, j);
        v.push_back(l);
        r.push_back(v);
    }
}

static std::vector<Problem> test_problems() {
    std::vector<Problem> list;
    list.push_back({"HS28", [](const Vector& x, Vector& g) {
        const double a = x[0] + x[1], b = x[1] + x[2];
        g = {2 * a, 2 * a + 2 * b, 2 * b};
        return a * a + b * b;
    }, rows(1, {{1, 2, 3, 1}}), {-4, 1, 1}, 0.0});
    list.push_back({"HS35", [](const Vector& x, Vector& g) {
        g = {-8 + 4 * x[0] + 2 * x[1] + 2 * x[2], -6 + 4 * x[1] + 2 * x[0], -4 + 2 * x[2] + 2 * x[0]};
        return 9 - 8 * x[0] - 6 * x[1] - 4 * x[2] + 2 * x[0] * x[0] + 2 * x[1] * x[1] + x[2] * x[2] +
               2 * x[0] * x[1] + 2 * x[0] * x[2];
    }, rows(0, {{-1, -1, -2, -3}, {1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}}), {0.5, 0.5, 0.5}, 1.0 / 9});
    list.push_back({"HS36", [](const Vector& x, Vector& g) {          // not convex, solution at a vertex
        g = {-x[1] * x[2], -x[0] * x[2], -x[0] * x[1]};
        return -x[0] * x[1] * x[2];
    }, rows(0, {{-1, -2, -2, -72}, {1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {-1, 0, 0, -20}, {0, -1, 0, -11}, {0, 0, -1, -42}}),
        {10, 10, 10}, -3300.0});
    list.push_back({"HS62", [](const Vector& x, Vector& g) {
        const double k = -32.174, s = x[0] + x[1] + x[2] + 0.03, t = x[1] + x[2] + 0.03, u = x[2] + 0.03;
        const double a = 0.09 * x[0] + x[1] + x[2] + 0.03, b = 0.07 * x[1] + x[2] + 0.03, d = 0.13 * x[2] + 0.03;
        g[0] = k * 255 * (1 / s - 0.09 / a);
        g[1] = k * (255 * (1 / s - 1 / a) + 280 * (1 / t - 0.07 / b));
        g[2] = k * (255 * (1 / s - 1 / a) + 280 * (1 / t - 1 / b) + 290 * (1 / u - 0.13 / d));
        return k * (255 * std::log(s / a) + 280 * std::log(t / b) + 290 * std::log(u / d));
    }, rows(1, {{1, 1, 1, 1}, {1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {-1, 0, 0, -1}, {0, -1, 0, -1}, {0, 0, -1, -1}}),
        {0.7, 0.2, 0.1}, -26272.51448});
    list.push_back({"HS76", [](const Vector& x, Vector& g) {
        g = {2 * x[0] - x[2] - 1, x[1] - 3, 2 * x[2] - x[0] + x[3] + 1, x[3] + x[2] - 1};
        return x[0] * x[0] + 0.5 * x[1] * x[1] + x[2] * x[2] + 0.5 * x[3] * x[3] - x[0] * x[2] + x[2] * x[3] - x[0] -
               3 * x[1] + x[2] - x[3];
    }, rows(0, {{-1, -2, -1, -1, -5}, {-3, -1, -2, 1, -4}, {0, 1, 4, 0, 1.5}, {1, 0, 0, 0, 0}, {0, 1, 0, 0, 0}, {0, 0, 1, 0, 0}, {0, 0, 0, 1, 0}}),
        {0.5, 0.5, 0.5, 0.5}, -4.681818182});
    {
        std::vector<Vector> r = {{-16, 2, 0, 1, 0, -40},   {0, -2, 0, 0.4, 2, -2}, {-3.5, 0, 2, 0, 0, -0.25},
                                 {0, -2, 0, -4, -1, -4},   {0, -9, -2, 1, -2.8, -4}, {2, 0, -4, 0, 0, -1},
                                 {-1, -1, -1, -1, -1, -40}, {-1, -2, -3, -2, -1, -60}, {1, 2, 3, 4, 5, 5},
                                 {1, 1, 1, 1, 1, 1}};
        lower_bounds(r, 5, 0);
        list.push_back({"HS86", [](const Vector& x, Vector& g) {
            static const double C[5][5] = {{30, -20, -10, 32, -10}, {-20, 39, -6, -31, 32}, {-10, -6, 10, -6, -10},
                                           {32, -31, -6, 39, -20}, {-10, 32, -10, -20, 30}};
            static const double e[5] = {-15, -27, -36, -18, -12}, d[5] = {4, 8, 10, 6, 2};
            double f = 0;
            for (int i = 0; i < 5; ++i) {
                double Cx = 0;
                for (int j = 0; j < 5; ++j) Cx += C[i][j] * x[j];
                f += e[i] * x[i] + x[i] * Cx + d[i] * x[i] * x[i] * x[i];
                g[i] = e[i] + 2 * Cx + 3 * d[i] * x[i] * x[i];
            }
            return f;
        }, rows(0, r), {0, 0, 0, 0, 1}, -32.34867897});
    }
    {
        std::vector<Vector> r = {{1, 2, 2, 0, 0, 1, 0, 0, 0, 1, 2}, {0, 0, 0, 1, 2, 1, 1, 0, 0, 0, 1}, {0, 0, 1, 0, 0, 0, 1, 1, 2, 1, 1}};
        lower_bounds(r, 10, 1e-6);
        list.push_back({"HS112", [](const Vector& x, Vector& g) {      // chemical equilibrium
            static const double c[10] = {-6.089, -17.164, -34.054, -5.914, -24.721, -14.986, -24.1, -10.708, -26.662, -22.179};
            double f = 0, total = 0;
            for (double v : x) total += v;
            for (int j = 0; j < 10; ++j) {
                if (x[j] <= 0) return static_cast<double>(NAN);
                g[j] = c[j] + std::log(x[j] / total);
                f += x[j] * g[j];
            }
            return f;
        }, rows(3, r), Vector(10, 0.1), -47.76109026});
    }
    return list;
}

static const char* name(FD m) { return m == FD::Wolfe ? "Wolfe" : m == FD::Rosen ? "Rosen" : "Xia"; }

// First-order conditions, computed from scratch.
static double kkt_error(const Problem& p, const FeasibleDirectionResult& r) {
    Vector g(p.x0.size());
    p.f(r.x, g);
    const Vector Al = matTvec(p.c.A, r.lambda);
    double e = max_abs_diff(g, Al) / (1 + detail::max_abs(g));
    for (std::size_t i = 0; i < p.c.A.rows; ++i) {
        const double s = dot(p.c.A.row(i), r.x.data(), r.x.size()) - p.c.b[i];
        e = std::max(e, i < p.c.equalities ? std::fabs(s) : std::max(-s, -r.lambda[i] / (1 + detail::max_abs(g))));
    }
    return e;
}

// One step from a point with the three rows of A active: the ABS direction is the classical one.
static void test_directions() {
    const std::size_t m = 3, n = 8;
    const Matrix A = random_matrix(m, n, 81), G = spd_matrix(n, 82);
    const Vector g = random_vector(n, 83);
    detail::WolfeRows wolfe(n);
    detail::XiaRows rosen(XiaAbaffian(n), false, false), xia(XiaAbaffian(G), false, false);
    for (std::size_t i = 0; i < m; ++i) wolfe.add(A.row(i)), rosen.add(A.row(i)), xia.add(A.row(i));

    // Rosen: d = -(g - A^T (A A^T)^{-1} A g).
    const Vector l = ref::lu_solve(matmul(A, transpose(A)), matvec(A, g));
    const Vector Al = matTvec(A, l);
    Vector d(n);
    for (std::size_t j = 0; j < n; ++j) d[j] = Al[j] - g[j];
    check(max_abs_diff(rosen.direction(g), d) < 1e-12, "Huang gives Rosen's projected gradient");

    // Wolfe: with A = [B N], d_N = -(g_N - N^T B^{-T} g_B), d_B = -B^{-1} N d_N, B = the pivot columns.
    const std::vector<std::size_t> piv = solve_implicit(A, Vector(m, 0.0)).pivots;
    Matrix B(m, m);
    Vector gB(m);
    for (std::size_t t = 0; t < m; ++t) {
        gB[t] = g[piv[t]];
        for (std::size_t i = 0; i < m; ++i) B(i, t) = A(i, piv[t]);
    }
    const Vector pi = matTvec(A, ref::lu_solve(transpose(B), gB));
    Vector dN(n, 0.0);
    for (std::size_t j = 0; j < n; ++j)
        if (std::find(piv.begin(), piv.end(), j) == piv.end()) dN[j] = pi[j] - g[j];
    const Vector dB = ref::lu_solve(B, matvec(A, dN));
    for (std::size_t t = 0; t < m; ++t) dN[piv[t]] = -dB[t];
    check(max_abs_diff(wolfe.direction(g), dN) < 1e-12, "implicit LX gives Wolfe's reduced gradient direction");

    // Goldfarb-Idnani: the minimum of the quadratic model with A d = 0.
    const QpResult q = solve_equality_qp(G, g, A, Vector(m, 0.0));
    const KktResult k = solve_kkt_full(G, [&] { Vector v(g); for (double& t : v) t = -t; return v; }(), A, Vector(m, 0.0));
    check(max_abs_diff(xia.direction(g), k.p) < 1e-11 && max_abs_diff(q.x, k.p) < 1e-11,
          "Xia gives the Newton direction on the constraints");

    // After a removal the direction must leave the constraint on the feasible side.
    bool right = true;
    for (unsigned seed = 0; seed < 200; ++seed) {
        const Vector h = random_vector(n, 900 + seed);
        for (int kind = 0; kind < 3; ++kind) {
            detail::WolfeRows a(n);
            detail::XiaRows b(kind == 1 ? XiaAbaffian(n) : XiaAbaffian(G), false, false);
            detail::HeldRows& r = kind == 0 ? static_cast<detail::HeldRows&>(a) : b;
            for (std::size_t i = 0; i < m; ++i) r.add(A.row(i));
            const Vector mult = r.multipliers(h);
            const std::size_t j = static_cast<std::size_t>(std::min_element(mult.begin(), mult.end()) - mult.begin());
            if (mult[j] >= 0) continue;
            r.remove(j, h);
            const Vector s = r.direction(h);
            right = right && dot(A.row(j), s.data(), n) > 0 && dot(h, s) < 0;
        }
    }
    check(right, "after a removal: descent, and the removed constraint is left on the feasible side");
}

int main() {
    test_directions();
    for (const Problem& p : test_problems())
        for (FD method : {FD::Wolfe, FD::Rosen, FD::Xia}) {
            FeasibleDirectionOptions o;
            o.method = method;
            if (method != FD::Xia) o.tol = 1e-5, o.max_iter = 100000;   // steepest descent: linear convergence
            const FeasibleDirectionResult r = minimize_linear_constraints(p.f, p.c, p.x0, o);
            const double gap = (r.f - p.best) / (1 + std::fabs(p.best)), e = kkt_error(p, r);
            check(r.ok() && std::fabs(gap) < 1e-6 && e < 2 * o.tol,
                  p.name + " " + name(method) + ": f = " + std::to_string(r.f) + ", " + std::to_string(r.iterations) +
                      " iterations, " + std::to_string(r.evaluations) + " evaluations, KT " + num(e));
        }

    // A convex quadratic function must give the solution of solve_qp.
    {
        const std::size_t n = 20, m = 45;
        const Matrix G = spd_matrix(n, 91);
        Vector g = random_vector(n, 92);
        for (double& v : g) v *= 20;
        LinearConstraints c{random_matrix(m, n, 93), Vector(m, -0.3), 0};
        c.equalities = 3;
        const Objective f = [&](const Vector& x, Vector& grad) {
            grad = matvec(G, x);
            const double v = 0.5 * dot(x, grad) + dot(g, x);
            for (std::size_t j = 0; j < n; ++j) grad[j] += g[j];
            return v;
        };
        const QpResult q = solve_qp(G, g, c);
        for (FD method : {FD::Wolfe, FD::Rosen, FD::Xia}) {
            FeasibleDirectionOptions o;
            o.method = method;
            o.max_iter = 100000;
            const FeasibleDirectionResult r = minimize_linear_constraints(f, c, Vector(n, 0.0), o);
            check(q.ok() && r.ok() && max_abs_diff(r.x, q.x) < 1e-5,
                  std::string("quadratic function, ") + name(method) + ": same solution as solve_qp, " +
                      std::to_string(r.iterations) + " iterations, " + std::to_string(r.additions) + " rows added, " +
                      std::to_string(r.removals) + " removed");
        }
        FeasibleDirectionOptions o;
        o.G = G;
        o.bfgs = false;
        const FeasibleDirectionResult r = minimize_linear_constraints(f, c, Vector(n, 0.0), o);
        check(r.ok() && max_abs_diff(r.x, q.x) < 1e-9 && r.iterations <= r.additions + r.removals + 2,
              "exact Hessian: at most one step per change of the active set (" + std::to_string(r.iterations) + " iterations)");
    }
    // The answer must not depend on the units of f and x, nor stop at the start when the gradient is small.
    for (const double size : {1e-12, 1.0, 1e12})
        for (const double unit : {1e-9, 1.0, 1e9}) {
            bool right = true;
            for (unsigned seed = 0; seed < 30; ++seed) {
                const std::size_t n = 8, m = 14;
                const Matrix G = spd_matrix(n, 700 + seed);
                Vector g = random_vector(n, 800 + seed);
                for (double& v : g) v *= 20;
                LinearConstraints c{random_matrix(m, n, 900 + seed), Vector(m, -0.3), 2};
                const QpResult q = solve_qp(G, g, c);
                for (double& v : c.b) v *= unit;
                const Objective f = [&](const Vector& x, Vector& grad) {
                    Vector u(x);
                    for (double& v : u) v /= unit;
                    grad = matvec(G, u);
                    const double v = 0.5 * dot(u, grad) + dot(g, u);
                    for (std::size_t j = 0; j < n; ++j) grad[j] = (grad[j] + g[j]) * size / unit;
                    return v * size;
                };
                const FeasibleDirectionResult r = minimize_linear_constraints(f, c, Vector(n, 0.0));
                Vector u(r.x);
                for (double& v : u) v /= unit;
                right = right && q.ok() && r.ok() && max_abs_diff(u, q.x) < 1e-5;
            }
            check(right, "units: f times " + num(size) + ", x times " + num(unit));
        }

    // Rosenbrock's function with derivatives by differences: close to the solution the gradient does not agree with f to the last
    // digits, and tiny steps could go on until max_iter (about one start in 50, on macOS in the tests of the C interface).
    {
        std::size_t longest = 0;
        bool right = true;
        for (unsigned seed = 0; seed < 500; ++seed) {
            const auto value = [](double a, double b) { return 100 * (b - a * a) * (b - a * a) + (1 - a) * (1 - a); };
            const Objective f = [&](const Vector& x, Vector& grad) {
                const double h = 6e-6;
                grad[0] = (value(x[0] + h, x[1]) - value(x[0] - h, x[1])) / ((x[0] + h) - (x[0] - h));
                grad[1] = (value(x[0], x[1] + h) - value(x[0], x[1] - h)) / ((x[1] + h) - (x[1] - h));
                return value(x[0], x[1]);
            };
            const Vector start = random_vector(2, 5000 + seed);
            const FeasibleDirectionResult r =
                minimize_linear_constraints(f, {Matrix(0, 2), {}, 0}, {-1.2 + 0.1 * start[0], 1 + 0.1 * start[1]});
            right = right && r.ok() && max_abs_diff(r.x, {1, 1}) < 1e-6;
            longest = std::max(longest, r.iterations);
        }
        check(right && longest < 100, "derivatives by differences: at most " + std::to_string(longest) + " iterations");
    }

    // Outcomes that are not a solution.
    {
        const Objective linear = [](const Vector& x, Vector& g) { g = {1.0, 0.0}; return x[0]; };
        const LinearConstraints side = rows(0, {{0, 1, 0}});
        check(minimize_linear_constraints(linear, side, {1, 1}).status == FeasibleDirectionResult::Status::Unbounded,
              "function without minimum reported");
        const LinearConstraints empty = rows(0, {{1, 0, 1}, {-1, 0, 0}});
        check(minimize_linear_constraints(linear, empty, {0, 0}).status == FeasibleDirectionResult::Status::Infeasible,
              "empty feasible set reported");
    }
    return finish();
}
