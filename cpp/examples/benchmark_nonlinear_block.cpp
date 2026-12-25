// benchmark_nonlinear_block.cpp - (1) Table 13.1 of Abaffy and Spedicato (1989) again: nonlinear modified Huang and
// implicit LU with pivoting of the equations, on five problems (the book does not print their definitions: ours are those of
// nonlinear_problems.hpp and nonlinear_hard_problems.hpp) from the standard starting point x1 and from 100 x1;
// (2) what the block sizes and the point of the derivatives change (nonlinear_block.hpp).
//
// The stopping rules are those of section 13.6 of the book: ||F|| <= 1e-10, or a relative step below 1e-10, or ||F||
// not reduced in three successive iterations; a row is dependent when ||H a|| <= 1e-6 ||a||.  The book's third
// method, the code of More and Cosnard for Brent's method, is not available here.  The norms are infinity norms.
#include <cmath>
#include <cstdio>

#include "absla/absla.hpp"

using namespace absla;
using namespace absla::nlproblems;

static NonlinearOptions book_rules() {
    NonlinearOptions o;
    o.eps_f = 1e-10;
    o.xtol = 1e-10;
    o.no_progress = 3;
    o.max_iter = 200;
    return o;
}

// "iterations, ||F||" or the reason of the failure
static void print(const NonlinearResult& r) {
    if (r.converged) std::printf(" | %4d  %8.1e", r.stats.iterations, r.fnorm);
    else std::printf(" | %4d  %-8s", r.stats.iterations, r.stop == NonlinearStop::Breakdown ? "breakdn" : "fails");
}

int main() {
    std::printf("Table 13.1 again (cycles and ||F|| at x1 and at 100 x1)\n\n");
    std::printf("%-28s %-14s | %14s | %14s\n", "problem", "method", "x1", "100 x1");
    const Problem problems[] = {powell_singular(), schubert_broyden(10), brown_almost_linear(10),
                                brown_almost_linear(40), trigonometric(4)};
    for (const Problem& P : problems) {
        for (int method = 0; method < 2; ++method) {
            std::printf("%-28s %-14s", P.name.c_str(), method == 0 ? "mod. Huang" : "implicit LU");
            for (double scale : {1.0, 100.0}) {
                const Problem S = scaled_start(P, scale);
                if (method == 0) {
                    NonlinearOptions o = book_rules();
                    o.dep_tol = 1e-12;  // nonlinear.hpp compares ||H a||^2 with ||a||^2
                    print(solve_nonlinear(S.sys, S.x0, NonlinearMethod::ModifiedHuang, o));
                } else {
                    BlockNonlinearOptions o;
                    o.directions = BlockDirections::ImplicitLU;
                    o.pivot_equations = true;
                    o.base = book_rules();
                    o.base.dep_tol = 1e-6;
                    print(solve_block_nonlinear(S.sys, S.x0, o));
                }
            }
            std::printf("\n");
        }
    }

    std::printf("\nBlock sizes and point of the derivatives (w = 1: newest point, w = 0: start of the cycle)\n\n");
    std::printf("%-28s %-12s %5s %4s | %14s | %14s\n", "problem", "directions", "block", "w", "x1", "10 x1");
    const Problem larger[] = {schubert_broyden(40), brown_almost_linear(40), extended_rosenbrock(40),
                              trigonometric(40)};
    for (const Problem& P : larger) {
        for (BlockDirections d : {BlockDirections::Huang, BlockDirections::ImplicitLU, BlockDirections::Conjugate}) {
            for (std::size_t m : {1u, 5u, 20u, 40u}) {
                for (double w : {1.0, 0.0}) {
                    if (d == BlockDirections::Conjugate && m == 40 && w == 0.0) continue;
                    const char* dn = d == BlockDirections::Huang ? "Huang"
                                     : d == BlockDirections::ImplicitLU ? "implicit LU" : "conjugate";
                    std::printf("%-28s %-12s %5zu %4.0f", P.name.c_str(), dn, m, w);
                    for (double scale : {1.0, 10.0}) {
                        const Problem S = scaled_start(P, scale);
                        BlockNonlinearOptions o;
                        o.directions = d;
                        o.block_size = m;
                        o.point_weight = w;
                        o.base = book_rules();
                        o.base.no_progress = 10;
                        print(solve_block_nonlinear(S.sys, S.x0, o));
                    }
                    std::printf("\n");
                }
            }
        }
    }
    return 0;
}
