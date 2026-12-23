// test_craig.cpp - Craig's method: textbook (CGNE) and the ABS optimally stable form in limited
// memory must agree with each other and with the dense optimally stable engine.
#include "testing.hpp"
using namespace absla;
using namespace testing;

int main() {
    const std::size_t m = 12, n = 30;                  // underdetermined, consistent
    Matrix A = random_matrix(m, n, 31);
    Vector b = random_vector(m, 32);
    double worst_dense = 0, worst_text = 0;
    for (std::size_t k = 1; k <= 8; ++k) {
        IterativeOptions o; o.max_iter = k; o.tol = 0;
        Vector xa = abs_craig(A, b, o).x, xc = craig(A, b, o).x;
        Vector xd = solve_optimally_stable(A, b, params::craig(), {}, k).x;
        worst_dense = std::max(worst_dense, max_abs_diff(xa, xd));
        worst_text = std::max(worst_text, max_abs_diff(xa, xc));
    }
    check(worst_dense < 1e-10, "ABS-Craig (limited memory) = dense optimally stable Craig, steps 1..8 (" + num(worst_dense) + ")");
    check(worst_text < 1e-8, "ABS-Craig = textbook Craig (CGNE), steps 1..8 (" + num(worst_text) + ")");
    Vector xmin = matTvec(A, ref::lu_solve(matmul(A, transpose(A)), b));
    IterativeResult ra = abs_craig(A, b), rc = craig(A, b);
    check(ra.converged && max_abs_diff(ra.x, xmin) < 1e-8, "ABS-Craig converges to the minimum-norm solution in " + std::to_string(ra.iterations) + " steps");
    check(rc.converged && max_abs_diff(rc.x, xmin) < 1e-7, "textbook Craig converges to the minimum-norm solution");
    check(ra.iterations <= m, "ABS-Craig terminates in at most m steps");
    // With re-orthogonalised residuals the textbook method also ends within m steps, on ill-conditioned rows too.
    Matrix G = A;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) G(i, j) *= std::pow(10.0, -4.0 * double(i) / double(m - 1));
    IterativeOptions full; full.reorthogonalize = true; full.tol = 1e-12;
    const IterativeResult rr = craig(G, b, full);
    check(rr.converged && rr.iterations <= m, "Craig, re-orthogonalised: " + std::to_string(rr.iterations) + " steps with cond about 1e4");
    // sparse operator
    SparseMatrix S = problems::random_sparse(40, 100, 5, 33);
    Vector bs = random_vector(40, 34);
    IterativeResult rs = abs_craig(S, bs);
    check(rs.converged, "ABS-Craig works with a sparse operator (" + std::to_string(rs.iterations) + " steps)");
    return finish();
}
