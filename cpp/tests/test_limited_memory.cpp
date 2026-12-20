// test_limited_memory.cpp - the limited-memory ABS engine must reproduce the dense engine.
#include "testing.hpp"
using namespace absla;
using namespace testing;

int main() {
    // Every subclass with H_1 = I: same solution as solve_generic, at a fraction of the memory.
    struct Case { const char* name; Parameters prm; bool spd; };
    std::vector<Case> cases = {
        {"implicit LU", params::implicit_lu(), false},
        {"implicit LX", params::implicit_lu_pivot(), false},
        {"Huang", params::huang(), false},
        {"ABS Cholesky", params::abs_cholesky(), true},
        {"Hestenes-Stiefel", params::hestenes_stiefel(), true},
        {"implicit QR", params::implicit_qr(), false},
        {"GMRES", params::gmres(), false},
    };
    for (auto& c : cases) {
        const std::size_t n = 16;
        Matrix A = c.spd ? spd_matrix(n, 3) : well_conditioned(n, 3);
        Vector b = random_vector(n, 4);
        GenericResult d = solve_generic(A, b, c.prm);
        LimitedMemoryResult l = solve_limited_memory(A, b, c.prm);
        check(max_abs_diff(d.x, l.x) < 1e-10 && l.rank == d.rank,
              std::string(c.name) + ": limited-memory x equals the dense engine (" + num(max_abs_diff(d.x, l.x)) + ")");
    }
    // Underdetermined, m << n: H applied implicitly must equal the dense H, and H A^T = 0.
    {
        const std::size_t m = 6, n = 50;
        Matrix A = random_matrix(m, n, 7);
        Vector b = random_vector(m, 8);
        Options o; o.reprojections = 1;
        GenericResult d = solve_generic(A, b, params::huang(), o);
        LimitedMemoryResult l = solve_limited_memory(A, b, params::huang(), o);
        check(max_abs_diff(d.x, l.x) < 1e-12, "Huang m<<n: same minimum-norm solution");
        double eH = 0, eNull = 0;
        for (std::size_t j = 0; j < n; ++j) {          // compare H e_j and H^T e_j column by column
            Vector hj = l.H.apply(unit(n, j)), htj = l.H.apply_transpose(unit(n, j));
            for (std::size_t k = 0; k < n; ++k) eH = std::max({eH, std::fabs(hj[k] - d.H(k, j)), std::fabs(htj[k] - d.H(j, k))});
        }
        for (std::size_t i = 0; i < m; ++i) {
            Vector ai(A.row(i), A.row(i) + n);
            eNull = std::max(eNull, norm(l.H.apply(ai)));
        }
        check(eH < 1e-12, "implicit H and H^T equal the dense Abaffian (" + num(eH) + ")");
        check(eNull < 1e-12, "H a_i = 0 for every row (rows are in the null space of H)");
        Vector xq = l.H.with_null_component(l.x, random_vector(n, 9));
        check(residual_norm(A, xq, b) < 1e-12, "x + H^T q is still a solution");
        check(l.H.memory_doubles() == 2 * n * m, "memory 2 n m numbers instead of n^2");
        // LX in limited memory on the same underdetermined system
        LimitedMemoryResult lx = solve_limited_memory(A, b, params::implicit_lu_pivot());
        check(residual_norm(A, lx.x, b) < 1e-12, "implicit LX in limited memory solves the m<<n system");
    }
    // Redundant and incompatible equations are still detected.
    {
        Matrix A = random_matrix(5, 20, 11);
        for (std::size_t j = 0; j < 20; ++j) A(4, j) = A(0, j) - A(2, j);
        Vector b = matvec(A, random_vector(20, 12));
        LimitedMemoryResult l = solve_limited_memory(A, b, params::huang());
        check(l.rank == 4 && l.dependent_steps.size() == 1, "redundant equation detected");
        b[4] += 1;
        check(!solve_limited_memory(A, b, params::huang()).compatible, "incompatible equation detected");
    }
    // StreamingHuang: minimum-norm solution after every equation, one vector per equation.
    {
        const std::size_t m = 8, n = 40;
        Matrix A = random_matrix(m, n, 13);
        Vector b = random_vector(m, 14);
        StreamingHuang s(n);
        bool ok = true;
        for (std::size_t i = 0; i < m; ++i) {
            s.add_equation(A.row(i), b[i]);
            Matrix Ai(i + 1, n);                        // reference: min-norm solution of the first i+1 rows
            for (std::size_t r = 0; r <= i; ++r) for (std::size_t c = 0; c < n; ++c) Ai(r, c) = A(r, c);
            Vector bi(b.begin(), b.begin() + i + 1);
            Vector xmin = matTvec(Ai, ref::lu_solve(matmul(Ai, transpose(Ai)), bi));
            if (max_abs_diff(s.x(), xmin) > 1e-10) ok = false;
        }
        check(ok, "StreamingHuang keeps the minimum-norm solution after each equation");
        check(s.memory_doubles() == n * m, "StreamingHuang stores one vector per equation");
    }
    return finish();
}
