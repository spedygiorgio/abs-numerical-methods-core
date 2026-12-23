// benchmark_simplex.cpp - simplex method on the Abaffian of implicit LX (simplex_lx.hpp).
//   1. Cost of one iteration: the ABS form (tableau) against a dense revised simplex method with the explicit inverse of A_B, random dense
//      problems with m/n from 0.1 to 0.9.  The two methods make the same choices.
//   2. A sequence of similar problems: restart from the last basis against a new start and against the interior point method.
//   3. MPS files given on the command line: both pricing rules and the interior point method.
#include <chrono>
#include <cstdio>
#include <string>

#include "absla/absla.hpp"
#include "absla/mps.hpp"
using namespace absla;

namespace {

double now() { return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// A x <= b with A, b, c > 0: slack variables give the first basis, no phase 1.
StandardLp packing(std::size_t m, std::size_t n, unsigned seed) {
    StandardLp lp;
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> d(0.1, 1);
    lp.A = Matrix(m, n);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n - m; ++j) lp.A(i, j) = d(g);
        lp.A(i, n - m + i) = 1;
    }
    lp.b.assign(m, 0.0), lp.c.assign(n, 0.0);
    for (double& t : lp.b) t = double(n) * d(g);
    // Profits nearly proportional to the resources used: many iterations.
    for (std::size_t j = 0; j < n - m; ++j) {
        for (std::size_t i = 0; i < m; ++i) lp.c[j] -= lp.A(i, j) / double(m);
        lp.c[j] *= 0.9 + 0.2 * d(g);
    }
    return lp;
}

// The textbook revised simplex method, dense, largest coefficient rule: keeps V = A_B^{-1} and the multipliers.  Per iteration: prices all the
// columns (m (n - m)), one product V a (m^2), update of V (m^2).  Enough for the problems of `packing`.
int revised(const StandardLp& lp, double& objective) {
    const std::size_t m = lp.A.rows, n = lp.A.cols;
    Matrix V = Matrix::identity(m);
    std::vector<std::size_t> basis(m);
    std::vector<char> in(n, 0);
    for (std::size_t i = 0; i < m; ++i) basis[i] = n - m + i, in[n - m + i] = 1;
    Vector x = lp.b, y(m, 0.0), r(n), a(m), d(m);
    for (int it = 0;; ++it) {
        r = lp.c;
        detail::add_product_T(-1.0, lp.A.row(0), m, n, n, y.data(), r.data());
        std::size_t q = n;
        for (std::size_t j = 0; j < n; ++j) if (!in[j] && r[j] < -1e-9 && (q == n || r[j] < r[q])) q = j;
        if (q == n) {
            objective = dot(lp.b, y);
            return it;
        }
        for (std::size_t i = 0; i < m; ++i) a[i] = lp.A(i, q), d[i] = 0;
        detail::add_product(1.0, V.row(0), m, m, m, a.data(), d.data());
        std::size_t p = m;
        for (std::size_t i = 0; i < m; ++i) if (d[i] > 1e-9 && (p == m || x[i] / d[i] < x[p] / d[p])) p = i;
        const double t = x[p] / d[p];
        Vector row(V.row(p), V.row(p) + m);
        for (double& v : row) v /= d[p];
        for (std::size_t i = 0; i < m; ++i) x[i] -= t * d[i], y[i] += r[q] * row[i];
        x[p] = t;
        d[p] -= 1;
        detail::add_outer(-1.0, d.data(), row.data(), V.row(0), m, m, m);
        in[basis[p]] = 0, in[q] = 1, basis[p] = q;
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 1) {
        std::printf("1. microseconds per iteration, dense problems, n = 1000, largest coefficient rule\n%6s %10s %10s %12s %12s %8s\n", "m", "iter ABS",
                    "revised", "ABS", "revised", "ratio");
        for (std::size_t m : {100, 200, 333, 500, 700, 900}) {
            const StandardLp lp = packing(m, 1000, 1);
            SimplexOptions o;
            o.pricing = SimplexPricing::Dantzig, o.scale = false, o.refactor = 100000;
            std::vector<std::size_t> slack(m);
            for (std::size_t i = 0; i < m; ++i) slack[i] = 1000 - m + i;
            SimplexLx s(lp, o);
            SimplexResult r;
            double abs_time = 1e300, other = 1e300, objective;                         // best of 7 runs
            int it = 0;
            for (int k = 0; k < 7; ++k) {
                s.set_basis(slack);
                r = s.solve();
                abs_time = std::min(abs_time, 1e3 * r.iteration_seconds);
                const double t0 = now();
                it = revised(lp, objective);
                other = std::min(other, now() - t0);
            }
            std::printf("%6zu %10d %10d %12.1f %12.1f %8.2f%s\n", m, r.iterations, it, 1e3 * abs_time / r.iterations, 1e3 * other / it,
                        (other / it) / (abs_time / r.iterations), std::fabs(objective - r.objective) < 1e-8 * std::fabs(objective) ? "" : "  DIFFERENT OPTIMA");
        }
        std::printf("\n2. sequence of 50 problems, c or b change by 10%% at each step: ms per problem (iterations)\n");
        for (std::size_t m : {50, 200}) {
            StandardLp lp = packing(m, 3 * m, 2);
            SimplexLx s(lp);
            s.solve();
            std::mt19937 g(3);
            std::uniform_real_distribution<double> d(-0.1, 0.1);
            double warm = 0, cold = 0, interior = 0;
            int iw = 0, ic = 0, ii = 0;
            for (int k = 0; k < 50; ++k) {
                for (double& t : k % 2 ? lp.b : lp.c) t *= 1 + d(g);
                double t0 = now();
                if (k % 2) s.set_rhs(lp.b); else s.set_costs(lp.c);
                const SimplexResult a = s.solve();
                double t1 = now();
                warm += t1 - t0;
                const SimplexResult b = solve_simplex(lp);
                t0 = now();
                cold += t0 - t1;
                const LpResult c = solve_lp(lp);
                interior += now() - t0;
                iw += a.iterations, ic += b.iterations, ii += c.iterations;
                if (std::fabs(a.objective - b.objective) > 1e-8 * std::fabs(b.objective) || std::fabs(a.objective - c.objective) > 1e-6 * std::fabs(b.objective))
                    std::printf("DIFFERENT OPTIMA\n");
            }
            std::printf("m = %3zu, n = %3zu   last basis %7.2f (%d)   new start %7.2f (%d)   interior point %7.2f (%d)\n", m, 3 * m, warm / 50, iw / 50,
                        cold / 50, ic / 50, interior / 50, ii / 50);
        }
        return 0;
    }
    const char* names[] = {"optimal", "breakdown", "stalled", "infeasible", "unbounded"};
    std::printf("%-14s %12s  %-11s %18s %9s %7s %9s\n", "problem", "size", "method", "objective", "status", "iter", "ms");
    for (int k = 1; k < argc; ++k) {
        std::ifstream in(argv[k]);
        const StandardLp lp = read_mps(in);
        std::string name = argv[k];
        name = name.substr(name.find_last_of('/') + 1);
        const auto show = [&](const char* method, const auto& solver) {
            const double t0 = now();
            const auto r = solver();
            std::printf("%-14s %5zu x %-5zu %-11s %18.10e %9s %7d %9.1f\n", name.c_str(), lp.A.rows, lp.A.cols, method, r.objective, names[int(r.status)],
                        r.iterations, now() - t0);
            std::fflush(stdout);
        };
        for (SimplexPricing p : {SimplexPricing::Dantzig, SimplexPricing::SteepestEdge})
            show(p == SimplexPricing::Dantzig ? "Dantzig" : "steepest", [&] {
                SimplexOptions o;
                o.pricing = p;
                return solve_simplex(lp, o);
            });
        show("interior", [&] { return solve_lp(lp); });
    }
    return 0;
}
