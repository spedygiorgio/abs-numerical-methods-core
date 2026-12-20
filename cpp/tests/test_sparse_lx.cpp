// test_sparse_lx.cpp - the sparse implicit LX (sparse_lx.hpp).
//
// What is checked:
//   1. with the same pivot rule (largest |s_k|) the sparse code reproduces the dense compact
//      implicit LX of implicit_lx.hpp: same pivots, same solution;
//   2. all pivot rules solve sparse model problems accurately;
//   3. rank-deficient, incompatible and underdetermined systems are handled like the dense code;
//   4. the fill-in counters agree with the theory for a tridiagonal matrix in natural order:
//      the compact block has ONE non-empty row (peak ~ n entries) but the search directions are
//      dense (nnz(P) ~ n^2/2), see the header of sparse_lx.hpp.
#include "absla/implicit_lx.hpp"
#include "absla/sparse_lx.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

static double relres(const SparseMatrix& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return norm(r) / norm(b);
}

int main() {
    // ---- 1. same as the dense compact LX ----
    {
        const SparseMatrix S = problems::random_sparse(60, 60, 4, 5, 3.0);
        const Vector b = random_vector(60, 6);
        SparseLXOptions so;
        so.pivoting = SparsePivoting::Largest;
        const SparseLXResult sp = solve_sparse_lx(S, b, so);
        const ImplicitResult de = solve_implicit(S.to_dense(), b);
        check(sp.pivots == de.pivots, "sparse LX (largest pivot) chooses the same pivots as the dense LX");
        check(max_abs_diff(sp.x, de.x) < 1e-12, "sparse LX = dense LX solution (" + num(max_abs_diff(sp.x, de.x)) + ")");
    }
    // ---- 2. every pivot rule on model problems ----
    {
        const SparseMatrix P = problems::poisson2d(15);
        const SparseMatrix C = problems::convection_diffusion2d(15, 0.8);
        const SparseMatrix R = problems::random_sparse(300, 300, 5, 9, 2.0);
        const Vector b = random_vector(225, 7), br = random_vector(300, 8);
        const char* names[] = {"natural", "largest", "Markowitz"};
        const SparsePivoting rules[] = {SparsePivoting::Natural, SparsePivoting::Largest, SparsePivoting::Markowitz};
        for (int q = 0; q < 3; ++q) {
            SparseLXOptions o;
            o.pivoting = rules[q];
            const SparseLXResult a = solve_sparse_lx(P, b, o), c = solve_sparse_lx(C, b, o);
            check(a.rank == 225 && relres(P, a.x, b) < 1e-12, std::string("Poisson 225, ") + names[q] + " pivots: relres " + num(relres(P, a.x, b)));
            check(c.rank == 225 && relres(C, c.x, b) < 1e-12, std::string("conv-diff 225, ") + names[q] + " pivots: relres " + num(relres(C, c.x, b)));
            if (rules[q] != SparsePivoting::Natural) {   // natural order may meet a zero pivot here
                const SparseLXResult r = solve_sparse_lx(R, br, o);
                check(r.rank == 300 && relres(R, r.x, br) < 1e-10, std::string("random sparse 300, ") + names[q] + " pivots: relres " + num(relres(R, r.x, br)));
            }
        }
        SparseLXOptions mk, lg;
        lg.pivoting = SparsePivoting::Largest;
        const SparseLXResult a = solve_sparse_lx(R, br, mk), c = solve_sparse_lx(R, br, lg);
        check(a.nnz_C_peak <= c.nnz_C_peak, "Markowitz pivoting does not fill more than largest-pivot (" +
              std::to_string(a.nnz_C_peak) + " vs " + std::to_string(c.nnz_C_peak) + ")");
    }
    // ---- growth monitor: the measured instability of threshold 0.1 is flagged ----
    {
        const SparseMatrix C = problems::convection_diffusion2d(40, 0.5);
        const Vector b = random_vector(C.rows, 9);
        SparseLXOptions bad, good;
        bad.threshold = 0.1;
        const SparseLXResult rb = solve_sparse_lx(C, b, bad), rg = solve_sparse_lx(C, b, good);
        check(rb.growth > 1e8 && relres(C, rb.x, b) > 1e-8,
              "Markowitz threshold 0.1 on conv-diff 1600: growth " + num(rb.growth) + " flagged, relres " + num(relres(C, rb.x, b)));
        check(rg.growth < 1e3 && relres(C, rg.x, b) < 1e-13,
              "default threshold 0.5: growth " + num(rg.growth) + ", relres " + num(relres(C, rg.x, b)));
    }
    // ---- 3. special systems ----
    {
        // rank deficient but compatible: equation 3 = equation 0 + equation 1
        std::vector<std::tuple<std::size_t, std::size_t, double>> t = {
            {0, 0, 2}, {0, 1, 1}, {1, 1, 3}, {1, 2, -1}, {2, 2, 4}, {2, 3, 1}, {3, 0, 2}, {3, 1, 4}, {3, 2, -1}, {4, 3, 5}};
        const SparseMatrix A = SparseMatrix::from_triplets(5, 4, t);
        Vector xs = {1, -2, 3, 0.5};
        Vector b = matvec(A, xs);
        const SparseLXResult r = solve_sparse_lx(A, b);
        check(r.compatible && r.rank == 4 && r.dependent_rows.size() == 1 && r.dependent_rows[0] == 3,
              "redundant equation detected and skipped");
        check(relres(A, r.x, b) < 1e-14, "rank-deficient compatible system solved");
        b[3] += 1.0;
        const SparseLXResult bad = solve_sparse_lx(A, b);
        check(!bad.compatible && bad.failed_row == 3, "incompatible system detected");

        // underdetermined: 40 sparse equations, 100 unknowns
        const SparseMatrix U = problems::random_sparse(40, 100, 5, 17);
        const Vector bu = random_vector(40, 18);
        const SparseLXResult u = solve_sparse_lx(U, bu);
        check(u.rank == 40 && relres(U, u.x, bu) < 1e-12 && u.nnz_C_final > 0,
              "underdetermined sparse system solved; the null-space block remains (" + std::to_string(u.nnz_C_final) + " entries)");
    }
    // ---- 4. fill-in on a tridiagonal matrix (natural order) ----
    {
        const std::size_t n = 400;
        const SparseMatrix T = problems::banded(n, 1, 3, 4.0);
        const Vector b = random_vector(n, 4);
        SparseLXOptions o;
        o.pivoting = SparsePivoting::Natural;
        const SparseLXResult r = solve_sparse_lx(T, b, o);
        check(relres(T, r.x, b) < 1e-13, "tridiagonal 400 solved in natural order");
        check(r.nnz_C_peak <= n, "compact block of a tridiagonal matrix: at most ~n entries (" + std::to_string(r.nnz_C_peak) + ")");
        check(r.nnz_P >= n * (n - 1) / 2 - n, "but the search directions are dense: nnz(P) ~ n^2/2 (" + std::to_string(r.nnz_P) + ")");
    }
    return finish();
}
