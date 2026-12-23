// test_kkt.cpp - Phase 3b: KKT systems.  Both ABS solvers are checked against an independent
// dense LU (partial pivoting) on the full KKT matrix, for positive definite and for INDEFINITE G
// (the null-space method only needs G positive definite on Null(C)).
#include "testing.hpp"
using namespace absla;
using namespace testing;

// Reference: dense LU with partial pivoting on the full KKT matrix.
static void reference(const Matrix& G, const Vector& g, const Matrix& C, const Vector& c, Vector& p, Vector& lam) {
    const std::size_t n = G.rows, k = C.rows;
    Matrix K(n + k, n + k, 0.0);
    Vector rhs(n + k);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) K(i, j) = G(i, j);
        for (std::size_t j = 0; j < k; ++j) K(i, n + j) = C(j, i);
        rhs[i] = g[i];
    }
    for (std::size_t j = 0; j < k; ++j) {
        for (std::size_t i = 0; i < n; ++i) K(n + j, i) = C(j, i);
        rhs[n + j] = c[j];
    }
    Vector x = ref::lu_solve(K, rhs);
    p.assign(x.begin(), x.begin() + n);
    lam.assign(x.begin() + n, x.end());
}

int main() {
    for (int indefinite = 0; indefinite < 2; ++indefinite) {
        const std::size_t n = 14, k = 5;
        Matrix G = spd_matrix(n, 100 + indefinite);
        if (indefinite) {                       // subtract a big multiple of a vector direction: G becomes
            G(0, 0) -= 3.0 * (double)n;         // indefinite, yet (for this seed) still positive definite on Null(C)
            G(1, 1) -= 3.0 * (double)n;
        }
        Matrix C = random_matrix(k, n, 200);
        Vector g = random_vector(n, 300), c = random_vector(k, 400);
        Vector pr, lr;
        reference(G, g, C, c, pr, lr);
        const char* kind = indefinite ? "indefinite G" : "SPD G";
        KktResult a = solve_kkt_null_space(G, g, C, c), f = solve_kkt_full(G, g, C, c);
        check(a.rank == k, std::string(kind) + ": null-space method finds rank k");
        check(max_abs_diff(a.p, pr) < 1e-8, std::string(kind) + ": null-space p equals the reference (" + num(max_abs_diff(a.p, pr)) + ")");
        check(max_abs_diff(a.lambda, lr) < 1e-8, std::string(kind) + ": null-space multipliers equal the reference (" + num(max_abs_diff(a.lambda, lr)) + ")");
        check(a.kkt_residual < 1e-9, std::string(kind) + ": null-space KKT residual " + num(a.kkt_residual));
        check(max_abs_diff(f.p, pr) < 1e-8 && max_abs_diff(f.lambda, lr) < 1e-8, std::string(kind) + ": full-system LX equals the reference");
    }
    // a redundant constraint (row 3 = row 0 + row 1, with a compatible right-hand side)
    {
        const std::size_t n = 10, k = 4;
        Matrix G = spd_matrix(n, 7);
        Matrix C = random_matrix(k, n, 8);
        Vector c = random_vector(k, 9), g = random_vector(n, 10);
        for (std::size_t j = 0; j < n; ++j) C(3, j) = C(0, j) + C(1, j);
        c[3] = c[0] + c[1];
        KktResult a = solve_kkt_null_space(G, g, C, c);
        check(a.rank == 3 && a.compatible, "redundant constraint: rank 3 and still feasible");
        check(a.kkt_residual < 1e-9, "redundant constraint: KKT residual " + num(a.kkt_residual));
        c[3] += 1.0;
        check(!solve_kkt_null_space(G, g, C, c).compatible, "incompatible constraints are detected");
    }
    return finish();
}
