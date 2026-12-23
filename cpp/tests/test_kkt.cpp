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

// The two other ABS methods of kkt.hpp.
struct Variant {
    const char* name;
    KktResult (*solve)(const Matrix&, const Vector&, const Matrix&, const Vector&);
};
static const Variant variants[] = {{"one-sided reduction", solve_kkt_one_sided}, {"modified Huang", solve_kkt_huang}};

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
        for (const Variant& v : variants) {
            const KktResult t = v.solve(G, g, C, c);
            check(t.rank == k && max_abs_diff(t.p, pr) < 1e-8 && max_abs_diff(t.lambda, lr) < 1e-8,
                  std::string(kind) + ": " + v.name + " equals the reference (" + num(max_abs_diff(t.p, pr)) + ")");
        }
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
        for (const Variant& v : variants) {
            const KktResult t = v.solve(G, g, C, c);
            check(t.rank == 3 && t.compatible && t.kkt_residual < 1e-9 && max_abs_diff(t.p, a.p) < 1e-9,
                  std::string("redundant constraint, ") + v.name + ": same minimiser");
        }
        c[3] += 1.0;
        for (const Variant& v : variants)
            check(!v.solve(G, g, C, c).compatible, std::string("incompatible constraints, ") + v.name);
        check(!solve_kkt_null_space(G, g, C, c).compatible, "incompatible constraints are detected");
    }
    // No constraints, and a full set of constraints (one feasible point only).
    for (std::size_t k : {std::size_t(0), std::size_t(6)}) {
        Matrix G = spd_matrix(6, 31), C = random_matrix(k, 6, 32);
        Vector g = random_vector(6, 33), c = random_vector(k, 34), pr, lr;
        reference(G, g, C, c, pr, lr);
        for (const Variant& v : variants)
            check(max_abs_diff(v.solve(G, g, C, c).p, pr) < 1e-9, std::to_string(k) + " constraints in 6 unknowns, " + v.name);
    }
    // G singular on the null space: min (p0 + p1)^2 / 2 - (p0 + p1), p2 = 1.  The minimisers have p0 + p1 = 1;
    // the shortest is (1/2, 1/2, 1).  With g = (1, -1, 0) there is no stationary point.
    {
        Matrix G(3, 3), C(1, 3);
        G(0, 0) = G(0, 1) = G(1, 0) = G(1, 1) = C(0, 2) = 1.0;
        for (const Variant& v : variants) {
            const KktResult t = v.solve(G, {1, 1, 0}, C, {1});
            check(t.kkt_residual < 1e-12 && t.message.find("not unique") != std::string::npos, std::string("many minimisers, ") + v.name);
            const KktResult none = v.solve(G, {1, -1, 0}, C, {1});
            check(none.message.find("no stationary") != std::string::npos, std::string("no stationary point, ") + v.name);
        }
        check(max_abs_diff(solve_kkt_huang(G, {1, 1, 0}, C, {1}).p, {0.5, 0.5, 1.0}) < 1e-12,
              "many minimisers, modified Huang: the one of minimum norm");
    }
    return finish();
}
