// benchmark_truncated.cpp - truncated ABS methods (truncated.hpp): how much convergence does memory buy?
// Sweeps, multiplications (millions) and time to reduce the residual to 1e-6 of its start, for memory K = 1 .. 100, with
// truncation and with restart.  K = 1 is Gauss-Seidel, Kaczmarz, De la Garza.  "-": not reached in 20000 sweeps or 300 million
// multiplications (div = diverged).  For comparison, CG on A x = b (symmetric problems), GMRES and LSQR.
#include <chrono>
#include <cstdio>
#include <string>

#include "absla/absla.hpp"
using namespace absla;

int main() {
    struct Problem { std::string name; SparseMatrix A; bool symmetric, lu; };
    const std::size_t k = 16;
    std::vector<Problem> problems{
        {"Poisson 2D, n = 256 (half bandwidth 16)", problems::poisson2d(k), true, true},
        {"convection-diffusion, n = 256", problems::convection_diffusion2d(k, 0.5), false, true},
        {"random sparse, n = 300, 5 per row", problems::random_sparse(300, 300, 5, 3, 1.5), false, false},
        {"random dense, 60 x 120", SparseMatrix::from_dense([] {
             std::mt19937 g(4);
             std::normal_distribution<double> d;
             Matrix A(60, 120);
             for (double& t : A.data) t = d(g);
             return A;
         }()), false, false}};
    struct Method { const char* name; TruncatedMember member; };
    const Method methods[] = {{"implicit LU", TruncatedMember::ImplicitLu}, {"Huang", TruncatedMember::Huang},
                              {"Huang unscaled", TruncatedMember::HuangUnscaled}, {"implicit QR", TruncatedMember::ImplicitQr}};
    for (const Problem& P : problems) {
        std::mt19937 g(1);
        std::normal_distribution<double> d;
        Vector x(P.A.cols);
        for (double& t : x) t = d(g);
        const Vector b = matvec(P.A, x);
        std::printf("\n%s: sweeps | million multiplications | ms\n%-26s", P.name.c_str(), "memory");
        const std::size_t sizes[] = {1, 2, 5, 10, 16, 20, 40, 100};
        for (std::size_t K : sizes) std::printf(" %20zu", K);
        std::printf("\n");
        for (const Method& M : methods) {
            if (M.member == TruncatedMember::ImplicitLu && !P.lu) continue;
            for (bool restart : {false, true}) {
                std::printf("%-15s %-10s", M.name, restart ? "restart" : "truncated");
                for (std::size_t K : sizes) {
                    TruncatedOptions o;
                    o.memory = K;
                    o.restart = restart;
                    o.tol = 1e-6;
                    // One sweep to know its cost, then the limit on the operations.
                    o.max_sweeps = 1;
                    const double one = solve_truncated(P.A, b, M.member, o).operations;
                    o.max_sweeps = std::max<std::size_t>(1, std::size_t(std::min(20000.0, 3e8 / one)));
                    const auto t0 = std::chrono::steady_clock::now();
                    const TruncatedResult r = solve_truncated(P.A, b, M.member, o);
                    const double ms = 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    char text[60];
                    if (r.converged) std::snprintf(text, sizeof text, "%zu|%.1f|%.1f", r.sweeps, r.operations / 1e6, ms);
                    else std::snprintf(text, sizeof text, "%s", !(r.history.back() < 1e3) ? "div" : "-");
                    std::printf(" %20s", text);
                    std::fflush(stdout);
                }
                std::printf("\n");
            }
        }
        IterativeOptions o;
        o.tol = 1e-6;
        o.max_iter = 5000;
        const auto show = [&](const char* name, const IterativeResult& r) {
            std::printf("%-26s %s%zu iterations, %.1f ms\n", name, r.converged ? "" : "not converged, ", r.iterations, 1e3 * r.seconds);
        };
        if (P.symmetric) show("CG", cg(P.A, b, o));
        if (P.A.rows == P.A.cols) show("GMRES", gmres(P.A, b, o));
        show("LSQR", lsqr(P.A, b, o));
    }
    return 0;
}
