// benchmark_lp.cpp - the interior point method of linear_programming.hpp with five linear solvers.
//
//   ./benchmark_lp                            LPs with nearly dependent constraints (built here)
//   ./benchmark_lp problem.mps [more.mps ...]  problems from files
//
// The Netlib test problems are, among other places, in the HiGHS repository (check/instances/*.mps).
// For every problem and solver we print two runs:
//   tolerance 1e-8       does it reach the usual accuracy, and in how many iterations?
//   best attainable      the method runs until it stops improving: smallest value reached by the largest of
//                        relative primal infeasibility, dual infeasibility and duality gap.
#include <chrono>
#include <cstdio>
#include <fstream>
#include <random>

#include "absla/mps.hpp"
using namespace absla;

// A random LP (30 constraints, 80 variables) with known solution x*, in which each odd row is the previous row
// plus delta times a random row.  As delta -> 0 the constraints become nearly dependent and
// cond(A) grows like 1/delta, but the LP still has the same well defined solution.
static StandardLp nearly_dependent(double delta, unsigned seed, Vector& xs) {
    const std::size_t m = 30, n = 80;
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> U(-1, 1), P(0.5, 1.5);
    StandardLp lp;
    lp.A = Matrix(m, n);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) lp.A(i, j) = i % 2 ? lp.A(i - 1, j) + delta * U(g) : U(g);
    Vector y(m), z(n, 0.0);
    xs.assign(n, 0.0);
    for (double& v : y) v = U(g);
    for (std::size_t j = 0; j < n; ++j) (j < m ? xs : z)[j] = P(g);      // complementary, non-degenerate
    lp.b = matvec(lp.A, xs);
    lp.c = matTvec(lp.A, y);
    for (std::size_t j = 0; j < n; ++j) lp.c[j] += z[j];
    return lp;
}

int main(int argc, char** argv) {
    const struct { LpLinearSolver s; const char* name; } solvers[] = {{LpLinearSolver::Cholesky, "Cholesky"},
                                                                      {LpLinearSolver::CholeskyPatched, "Chol. patched"},
                                                                      {LpLinearSolver::CholeskyRefined, "Chol. refined"},
                                                                      {LpLinearSolver::AbsNormal, "ABS normal"},
                                                                      {LpLinearSolver::AbsHuang, "ABS Huang"}};
    if (argc == 1) {
        std::printf("Nearly dependent constraints: worst of 9 random LPs, best attainable error (relative error in x)\n%7s",
                    "delta");
        for (auto& s : solvers) std::printf(" %19s", s.name);
        std::printf("\n");
        for (int k = 0; k <= 12; k += 2) {
            std::printf("  1e-%02d", k);
            for (auto& s : solvers) {
                double err = 0, ex = 0;
                for (unsigned seed = 1; seed <= 9; ++seed) {
                    Vector xs;
                    const StandardLp lp = nearly_dependent(std::pow(10.0, -k), seed, xs);
                    LpOptions o;
                    o.solver = s.s;
                    o.tol = 0;
                    LpResult r = solve_lp(lp, o);
                    err = std::max(err, r.error());
                    r.x.resize(xs.size(), 0.0);                    // (empty if the first Cholesky failed)
                    for (std::size_t j = 0; j < xs.size(); ++j) r.x[j] -= xs[j];
                    ex = std::max(ex, norm(r.x) / norm(xs));
                }
                std::printf("   %7.1e (%6.0e)", err, ex);
            }
            std::printf("\n");
        }
    }
    for (int a = 1; a < argc; ++a) {
        std::ifstream file(argv[a]);
        if (!file) {
            std::printf("cannot open %s\n", argv[a]);
            return 1;
        }
        const StandardLp lp = read_mps(file);
        std::string name = argv[a];
        name = name.substr(name.find_last_of("/\\") + 1);
        std::printf("%s: %zu x %zu\n", name.c_str(), lp.A.rows, lp.A.cols);
        for (auto& s : solvers) {
            LpOptions o;
            o.solver = s.s;
            const auto t0 = std::chrono::steady_clock::now();
            const LpResult r = solve_lp(lp, o);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            o.tol = 0;
            const LpResult q = solve_lp(lp, o);
            std::printf("  %-13s %-10s %3d it  %7.2f s/it  obj %.10e  err %.1e | best %.1e (p %.0e d %.0e g %.0e)", s.name,
                        r.status == LpStatus::Optimal ? "optimal" : r.status == LpStatus::Stalled ? "stalled" : "breakdown",
                        r.iterations, sec / std::max(1, r.iterations), r.objective, r.error(), q.error(), q.primal_error,
                        q.dual_error, q.gap);
            if (s.s == LpLinearSolver::AbsHuang) std::printf(" min rank %zu", q.min_rank);
            std::printf("\n");
            std::fflush(stdout);
        }
    }
}
