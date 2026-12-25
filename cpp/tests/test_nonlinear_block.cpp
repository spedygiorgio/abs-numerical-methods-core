// test_nonlinear_block.cpp - the scaled block nonlinear ABS algorithm (nonlinear_block.hpp) against the theorems of
// chapter 13 of Abaffy and Spedicato (1989).
//
//   1. One block of size n is Newton's method, whatever the directions.
//   2. Blocks of size one with w = 1 are the equation by equation methods of nonlinear.hpp.
//   3. Remark 13.1: on a linear system one cycle is exact, for every block size, point, direction and scaling; the
//      linear equations that come first are solved exactly by one cycle.
//   4. Theorem 13.1 and Remark 13.2: quadratic convergence (alpha = 1) for different blocks, points and scalings.
//   5. Theorem 13.4: the same for P = A^T V (Huang) and V = A P (Conjugate).
//   6. Rows that depend on the others are skipped; wrong options are refused.
#include <cmath>
#include <random>

#include "testing.hpp"
using namespace absla;
using namespace absla::nlproblems;
using namespace testing;

static const char* name(BlockDirections d) {
    return d == BlockDirections::Huang ? "Huang" : d == BlockDirections::ImplicitLU ? "implicit LU" : "conjugate";
}

// A smooth system with a known solution, far from trivial: A x + 0.3 sin(x) componentwise, shifted.
static Problem smooth(std::size_t n, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    Matrix A(n, n);
    for (double& v : A.data) v = d(gen);
    for (std::size_t i = 0; i < n; ++i) A(i, i) += static_cast<double>(n) / 2.0;
    Vector xs(n), b(n, 0.0);
    for (double& v : xs) v = d(gen);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) b[i] += A(i, j) * std::sin(xs[j]);
        b[i] += xs[i] * xs[i];
    }
    Problem P;
    P.name = "smooth";
    P.sys.n = n;
    P.sys.f = [A, b, n](std::size_t i, const Vector& x) {
        double s = x[i] * x[i] - b[i];
        for (std::size_t j = 0; j < n; ++j) s += A(i, j) * std::sin(x[j]);
        return s;
    };
    P.sys.grad = [A, n](std::size_t i, const Vector& x, double* g) {
        for (std::size_t j = 0; j < n; ++j) g[j] = A(i, j) * std::cos(x[j]);
        g[i] += 2.0 * x[i];
    };
    P.solution = xs;
    P.x0 = xs;
    for (double& v : P.x0) v += 0.2 * d(gen);
    return P;
}

int main() {
    const BlockDirections all[] = {BlockDirections::Huang, BlockDirections::ImplicitLU, BlockDirections::Conjugate};
    const std::size_t n = 12;
    const Problem P = smooth(n, 7);
    Matrix V(n, n);  // a well conditioned scaling matrix
    {
        std::mt19937 gen(3);
        std::uniform_real_distribution<double> d(-1.0, 1.0);
        for (double& v : V.data) v = d(gen);
        for (std::size_t i = 0; i < n; ++i) V(i, i) += 4.0;
    }

    // ---- 1. one block = Newton ------------------------------------------------------------
    {
        NonlinearOptions o; o.max_iter = 3; o.eps_f = 0;
        const NonlinearResult newton = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, o, true);
        for (BlockDirections d : all) {
            BlockNonlinearOptions b; b.directions = d; b.block_size = n; b.base = o;
            const NonlinearResult r = solve_block_nonlinear(P.sys, P.x0, b, true);
            const double gap = max_abs_diff(r.iterates.at(1), newton.iterates.at(1)) +
                               max_abs_diff(r.iterates.at(2), newton.iterates.at(2));
            check(gap < 1e-10, std::string("one block, ") + name(d) + " = Newton (" + num(gap) + ")");
        }
    }

    // ---- 2. blocks of size one ------------------------------------------------------------
    {
        NonlinearOptions o; o.max_iter = 3; o.eps_f = 0;
        const std::pair<BlockDirections, NonlinearMethod> pairs[] = {
            {BlockDirections::Huang, NonlinearMethod::Huang}, {BlockDirections::ImplicitLU, NonlinearMethod::ImplicitLU}};
        for (auto pr : pairs) {
            BlockNonlinearOptions b; b.directions = pr.first; b.base = o;
            const NonlinearResult r = solve_block_nonlinear(P.sys, P.x0, b, true);
            const NonlinearResult e = solve_nonlinear(P.sys, P.x0, pr.second, o, true);
            const double gap = max_abs_diff(r.iterates.at(1), e.iterates.at(1)) +
                               max_abs_diff(r.iterates.at(2), e.iterates.at(2));
            check(gap < 1e-10, std::string("blocks of one, ") + name(pr.first) + " = equationwise (" + num(gap) + ")");
        }
    }

    // ---- 3. linear systems: exact in one cycle (Remark 13.1) ------------------------------
    {
        const Matrix A = random_matrix(n, n, 11);
        Vector xs(n, 0.0), b(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) xs[i] = 1.0 + 0.1 * static_cast<double>(i);
        for (std::size_t i = 0; i < n; ++i) b[i] = dot(A.row(i), xs.data(), n);
        const Problem L = affine(A, b);
        double worst = 0.0;
        for (BlockDirections d : all)
            for (std::size_t m : {1u, 3u, 5u})
                for (double w : {0.0, 0.5, 1.0})
                    for (bool scaled : {false, true}) {
                        if (scaled && d == BlockDirections::Conjugate) continue;
                        BlockNonlinearOptions o; o.directions = d; o.block_size = m; o.point_weight = w;
                        if (scaled) o.scaling = V;
                        o.base.max_iter = 1; o.base.eps_f = 0;
                        const NonlinearResult r = solve_block_nonlinear(L.sys, L.x0, o);
                        worst = std::max(worst, max_abs_diff(r.x, xs));
                    }
        check(worst < 1e-8, "linear system solved in one cycle by every variant (" + num(worst) + ")");

        // The first 5 equations linear, the others not: one cycle solves the linear ones.
        Problem Q = P;
        const auto f = P.sys.f;
        const auto g = P.sys.grad;
        Q.sys.f = [A, b, f, n](std::size_t i, const Vector& x) {
            return i < 5 ? dot(A.row(i), x.data(), n) - b[i] : f(i, x);
        };
        Q.sys.grad = [A, g, n](std::size_t i, const Vector& x, double* out) {
            if (i >= 5) return g(i, x, out);
            for (std::size_t j = 0; j < n; ++j) out[j] = A(i, j);
        };
        for (BlockDirections d : {BlockDirections::Huang, BlockDirections::ImplicitLU}) {
            BlockNonlinearOptions o; o.directions = d; o.blocks = {2, 3, 4, 3}; o.base.max_iter = 1; o.base.eps_f = 0;
            const NonlinearResult r = solve_block_nonlinear(Q.sys, Q.x0, o, true);
            double res = 0.0;
            for (std::size_t i = 0; i < 5; ++i) res = std::max(res, std::fabs(Q.sys.f(i, r.iterates.back())));
            check(res < 1e-9, std::string("linear equations solved exactly, ") + name(d) + " (" + num(res) + ")");
        }
    }

    // ---- 4 and 5. quadratic convergence (Theorems 13.1 and 13.4) --------------------------
    for (BlockDirections d : all)
        for (std::size_t m : {1u, 4u})
            for (double w : {0.0, 0.5, 1.0})
                for (bool scaled : {false, true}) {
                    if (scaled && d == BlockDirections::Conjugate) continue;
                    BlockNonlinearOptions o; o.directions = d; o.block_size = m; o.point_weight = w;
                    if (scaled) o.scaling = V;
                    o.base.eps_f = 1e-10; o.base.max_iter = 20;
                    const NonlinearResult r = solve_block_nonlinear(P.sys, P.x0, o, true);
                    // order from the errors: e_{k+1} <= C e_k^2 with a moderate C while e_k is above rounding
                    double C = 0.0;
                    for (std::size_t k = 0; k + 1 < r.iterates.size(); ++k) {
                        const double e0 = max_abs_diff(r.iterates[k], P.solution);
                        const double e1 = max_abs_diff(r.iterates[k + 1], P.solution);
                        if (e0 > 1e-6) C = std::max(C, e1 / (e0 * e0));
                    }
                    check(r.converged && r.stats.iterations <= 6 && C < 20.0,
                          std::string("quadratic: ") + name(d) + ", blocks of " + std::to_string(m) + ", w = " + num(w) +
                              (scaled ? ", scaled" : "") + " (cycles " + std::to_string(r.stats.iterations) +
                              ", C = " + num(C) + ")");
                }

    // ---- 6. dependent rows, finite differences, pivoting of equations, wrong options ------
    {
        Matrix A = random_matrix(6, 6, 5);
        for (std::size_t j = 0; j < 6; ++j) A(3, j) = A(0, j) + A(1, j);
        Vector xs(6, 1.0), b(6);
        for (std::size_t i = 0; i < 6; ++i) b[i] = dot(A.row(i), xs.data(), 6);
        const Problem L = affine(A, b);
        for (BlockDirections d : all) {
            BlockNonlinearOptions o; o.directions = d; o.block_size = d == BlockDirections::Conjugate ? 2 : 3;
            const NonlinearResult r = solve_block_nonlinear(L.sys, L.x0, o);
            check(r.converged && r.stats.dependent_rows > 0,
                  std::string("dependent row skipped, ") + name(d) + " (" + num(r.fnorm) + ")");
        }
        for (BlockDirections d : all) {
            BlockNonlinearOptions o; o.directions = d; o.block_size = 3;
            o.base.derivatives = Derivatives::FiniteDifference; o.base.eps_f = 1e-9;
            check(solve_block_nonlinear(P.sys, P.x0, o).converged, std::string("finite differences, ") + name(d));
        }
        BlockNonlinearOptions o; o.directions = BlockDirections::ImplicitLU; o.pivot_equations = true;
        o.base.eps_f = 1e-10;
        check(solve_block_nonlinear(P.sys, P.x0, o).converged, "implicit LU with pivoting of the equations");

        auto refused = [&](const BlockNonlinearOptions& bad) {
            try { solve_block_nonlinear(P.sys, P.x0, bad); } catch (const std::invalid_argument&) { return true; }
            return false;
        };
        BlockNonlinearOptions b1; b1.blocks = {5, 5};
        BlockNonlinearOptions b2; b2.block_size = 0;
        BlockNonlinearOptions b3; b3.point_weight = 2.0;
        BlockNonlinearOptions b4; b4.scaling = Matrix(3, 3);
        BlockNonlinearOptions b5; b5.pivot_equations = true;
        BlockNonlinearOptions b6; b6.directions = BlockDirections::Conjugate; b6.scaling = V;
        check(refused(b1) && refused(b2) && refused(b3) && refused(b4) && refused(b5) && refused(b6),
              "wrong options are refused");
    }
    return finish();
}
