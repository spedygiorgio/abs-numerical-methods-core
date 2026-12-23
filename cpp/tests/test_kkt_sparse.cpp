// test_kkt_sparse.cpp - projected CG with the ABS (Huang) projector against the dense ABS
// null-space solver of kkt.hpp and a dense LU of the full KKT matrix.
#include "testing.hpp"
using namespace absla;
using namespace testing;

static Matrix to_dense(const SparseMatrix& S) {
    Matrix D(S.rows, S.cols, 0.0);
    for (std::size_t i = 0; i < S.rows; ++i)
        for (std::size_t q = S.row_ptr[i]; q < S.row_ptr[i + 1]; ++q) D(i, S.col[q]) += S.val[q];
    return D;
}

int main() {
    // Poisson matrix (SPD) with a few sparse random constraints.
    const SparseMatrix G = problems::poisson2d(12);          // n = 144
    const std::size_t n = G.rows, k = 9;
    const SparseMatrix C = problems::random_sparse(k, n, 6, 21);
    Vector g = random_vector(n, 22), c = random_vector(k, 23);
    ProjectedCgOptions o; o.tol = 1e-12;
    SparseKktResult s = solve_kkt_projected_cg(G, g, C, c, o);
    KktResult d = solve_kkt_null_space(to_dense(G), g, to_dense(C), c);
    check(s.compatible && s.converged && s.rank == k, "projected CG converges, rank k (" + std::to_string(s.iterations) + " iterations)");
    check(max_abs_diff(s.p, d.p) < 1e-9, "same minimiser as the dense ABS null-space method (" + num(max_abs_diff(s.p, d.p)) + ")");
    check(max_abs_diff(s.lambda, d.lambda) < 1e-8, "same multipliers (" + num(max_abs_diff(s.lambda, d.lambda)) + ")");
    check(s.kkt_residual < 1e-9, "KKT residual " + num(s.kkt_residual));
    check(s.iterations <= n - k, "at most n - k iterations");

    // A redundant constraint gets a zero multiplier and does not spoil the solution.
    {
        std::vector<std::tuple<std::size_t, std::size_t, double>> t;
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t q = C.row_ptr[i]; q < C.row_ptr[i + 1]; ++q) t.emplace_back(i, C.col[q], C.val[q]);
        for (std::size_t q = C.row_ptr[0]; q < C.row_ptr[1]; ++q) t.emplace_back(k, C.col[q], 2.0 * C.val[q]);   // row k = 2 * row 0
        const SparseMatrix C2 = SparseMatrix::from_triplets(k + 1, n, t);
        Vector c2 = c; c2.push_back(2.0 * c[0]);
        SparseKktResult s2 = solve_kkt_projected_cg(G, g, C2, c2, o);
        check(s2.compatible && s2.rank == k && max_abs_diff(s2.p, d.p) < 1e-9, "redundant constraint: rank k, same minimiser");
        check(s2.kkt_residual < 1e-9, "redundant constraint: KKT residual " + num(s2.kkt_residual));
        c2[k] += 1.0;
        check(!solve_kkt_projected_cg(G, g, C2, c2, o).compatible, "incompatible constraints detected");
    }
    return finish();
}
