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

    // ---- the incomplete factorization ----------------------------------------------------------------------
    {
        IncompleteCholeskyOptions all;
        all.fill = n;                                        // nothing is dropped: L L^T = G
        const IncompleteCholesky F = incomplete_cholesky(G, all);
        double error = 0;
        for (unsigned seed = 0; seed < 5; ++seed) {
            const Vector x = random_vector(n, 50 + seed);
            Vector y = matvec(G, x), t = x;
            F.solve_L(y.data()), F.solve_LT(y.data());
            F.multiply_LT(t.data()), F.solve_LT(t.data());
            error = std::max({error, max_abs_diff(x, y), max_abs_diff(x, t)});
        }
        check(F.ok && F.shift == 0 && error < 1e-12, "complete fill: exact Cholesky factor (" + num(error) + ")");
        IncompleteCholeskyOptions few;
        few.fill = 3;
        const IncompleteCholesky I = incomplete_cholesky(G, few);
        check(I.ok && I.nnz() <= n + (G.nnz() - n) / 2 + 3 * n, "memory of the factor within the limit");
        SparseMatrix N = G;
        for (std::size_t q = N.row_ptr[5]; q < N.row_ptr[6]; ++q)
            if (N.col[q] == 5) N.val[q] = 0;
        check(!incomplete_cholesky(N).ok, "a zero on the diagonal: no factorization");
    }

    // ---- with and without preconditioner, G badly scaled, the solution known from the dense method ----------
    {
        std::size_t with = 0, without = 0;
        bool right = true;
        for (unsigned seed = 0; seed < 20; ++seed) {
            Vector s = random_vector(n, 100 + seed);
            for (double& v : s) v = std::pow(10.0, v);
            SparseMatrix S = G;
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t q = S.row_ptr[i]; q < S.row_ptr[i + 1]; ++q) S.val[q] *= s[i] * s[S.col[q]];
            const Vector h = random_vector(n, 200 + seed);
            const KktResult e = solve_kkt_null_space(to_dense(S), h, to_dense(C), c);
            ProjectedCgOptions plain = o;
            plain.precondition = false;
            plain.max_iter = 20 * n;
            const SparseKktResult a = solve_kkt_projected_cg(S, h, C, c, o), b = solve_kkt_projected_cg(S, h, C, c, plain);
            const double size = absla::detail::max_abs(e.p);
            right = right && a.converged && a.preconditioned && !b.preconditioned && max_abs_diff(a.p, e.p) < 1e-8 * size &&
                    (!b.converged || max_abs_diff(b.p, e.p) < 1e-8 * size);
            with += a.iterations, without += b.iterations;
        }
        check(right && 5 * with < without, "badly scaled G: right solutions, " + std::to_string(with) + " iterations against " +
                                               std::to_string(without) + " without preconditioner");
    }
    // ---- G positive definite only on Null(C), with a negative element on its diagonal -------------------------
    {
        SparseMatrix N = G;
        std::vector<std::tuple<std::size_t, std::size_t, double>> t{{0, 0, 1.0}};
        for (std::size_t q = N.row_ptr[0]; q < N.row_ptr[1]; ++q)
            if (N.col[q] == 0) N.val[q] = -3;
        const SparseMatrix fix = SparseMatrix::from_triplets(1, n, t);          // the constraint p_0 = 1
        const SparseKktResult a = solve_kkt_projected_cg(N, g, fix, {1.0}, o);
        const KktResult e = solve_kkt_null_space(to_dense(N), g, to_dense(fix), {1.0});
        check(a.converged && !a.preconditioned && max_abs_diff(a.p, e.p) < 1e-9, "G indefinite, positive definite on Null(C)");
        const SparseKktResult free = solve_kkt_projected_cg(N, g, SparseMatrix::from_triplets(0, n, {}), {}, o);
        check(free.indefinite && !free.converged, "G indefinite, without constraints: reported");
    }
    // ---- the same preconditioner in the iterative ABS methods --------------------------------------------------
    {
        const SparseMatrix P = problems::poisson2d(40);
        const Vector x = random_vector(P.rows, 60), b = matvec(P, x);
        const IncompleteCholesky F = incomplete_cholesky(P);
        const PreconditionedMatrix M(P, F);
        IterativeOptions io;
        io.tol = 1e-10;
        const IterativeResult a = abs_cg(M, M.rhs(b), io), plain = abs_cg(P, b, io), m = cg(M, M.rhs(b), io);
        check(a.converged && max_abs_diff(M.solution(a.x), x) < 1e-7 && max_abs_diff(M.solution(m.x), x) < 1e-7 &&
                  4 * a.iterations < plain.iterations,
              "ABS-CG with H_1 = M^-1: " + std::to_string(a.iterations) + " iterations instead of " + std::to_string(plain.iterations));
    }
    return finish();
}
