// test_explicit_inequalities.cpp - the explicit solution of A x <= b, m <= n (ESM04), and of the LP
// max c^T x subject to A x <= b.  Every statement of the paper that the code uses is checked directly.
#include "testing.hpp"
using namespace absla;
using namespace testing;

static double max_entry(const Matrix& M) {
    double e = 0;
    for (double v : M.data) e = std::max(e, std::fabs(v));
    return e;
}
static double distance(const Matrix& A, const Matrix& B) {
    double e = 0;
    for (std::size_t i = 0; i < A.data.size(); ++i) e = std::max(e, std::fabs(A.data[i] - B.data[i]));
    return e;
}
static Vector positive(std::size_t n, unsigned seed) {
    Vector v = random_vector(n, seed);
    for (double& t : v) t = std::fabs(t);
    return v;
}
// |det M| by Gaussian elimination with partial pivoting.
static double abs_det(Matrix M) {
    double det = 1;
    for (std::size_t k = 0; k < M.rows; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < M.rows; ++i) if (std::fabs(M(i, k)) > std::fabs(M(p, k))) p = i;
        for (std::size_t j = 0; j < M.cols; ++j) std::swap(M(k, j), M(p, j));
        det *= M(k, k);
        for (std::size_t i = k + 1; i < M.rows; ++i) {
            const double f = M(i, k) / M(k, k);
            for (std::size_t j = k; j < M.cols; ++j) M(i, j) -= f * M(k, j);
        }
    }
    return std::fabs(det);
}

int main() {
    // 1. The representation (3.11), with fewer inequalities than unknowns and with as many.
    for (std::size_t m : {std::size_t{1}, std::size_t{7}, std::size_t{12}}) {
        const std::size_t n = 12;
        const std::string tag = "m=" + std::to_string(m) + " n=12: ";
        const Matrix A = m == n ? well_conditioned(n, 5) : random_matrix(m, n, 5);
        const Vector b = random_vector(m, 6);
        const ExplicitPolyhedron s = explicit_solution(A, b);
        check(s.full_rank && s.Z.cols == n - m, tag + "full rank, n - m free parameters");
        check(distance(matmul(A, s.R), Matrix::identity(m)) < 1e-12, tag + "A R = I");
        check(m == n || max_entry(matmul(A, s.Z)) < 1e-12, tag + "A Z = 0");
        check(max_abs_diff(matvec(A, s.vertex), b) < 1e-12, tag + "x* satisfies all the inequalities as equations");
        // From parameters to points: the slacks of point(gamma, q) are gamma.
        const Vector gamma = positive(m, 7), q = random_vector(n - m, 8);
        const Vector ax = matvec(A, s.point(gamma, q));
        double e = 0;
        for (std::size_t i = 0; i < m; ++i) e = std::max(e, std::fabs(b[i] - ax[i] - gamma[i]));
        check(e < 1e-12, tag + "the slacks of point(gamma, q) are gamma");
        // From points to parameters: a solution found without the formula is described by it.
        // x - x* + R gamma must be in Null(A), i.e. equal to Z q; least squares gives q.
        Vector x = random_vector(n, 9);
        const Vector ax0 = matvec(A, x);
        Vector big(m), g(m);
        for (std::size_t i = 0; i < m; ++i) big[i] = std::max(b[i], ax0[i]) , g[i] = big[i] - ax0[i];
        const ExplicitPolyhedron t = explicit_solution(A, big);     // x solves A x <= big
        Vector rest = t.point(g);
        for (std::size_t j = 0; j < n; ++j) rest[j] = x[j] - rest[j];
        const Vector found = n > m ? ref::qr_least_squares(t.Z, rest) : Vector{};
        check(max_abs_diff(t.point(g, found), x) < 1e-11, tag + "a given solution is point(slacks, q) for some q");
    }

    // 2. The formula holds for every ABS method with z = w: Huang, random parameters, random H_1.
    {
        const std::size_t m = 5, n = 9;
        const Matrix A = random_matrix(m, n, 21), W = random_matrix(m, n, 22);   // w_i = row i of W
        const Vector b = random_vector(m, 23);
        Parameters prm;
        prm.H1 = well_conditioned(n, 24);
        prm.z = [&](const State& s) { return Vector(W.row(s.i), W.row(s.i) + n); };
        const GenericResult g = solve_generic(A, b, prm);
        Matrix P(n, m);
        for (std::size_t i = 0; i < m; ++i) for (std::size_t j = 0; j < n; ++j) P(j, i) = g.P[i][j];
        const Matrix R = right_inverse_from_directions(A, P);
        check(distance(matmul(A, R), Matrix::identity(m)) < 1e-10, "random z = w and H_1: A R = I");
        // Definition: R^T = (W^T H_1 A^T)^{-1} W^T H_1   (here W has the w_i as rows)
        const Matrix WH = matmul(W, prm.H1), Q = matmul(WH, transpose(A));
        check(distance(matmul(Q, transpose(R)), WH) < 1e-9, "random z = w and H_1: Remark 3.4 gives the W-inverse");
        double product = 1;                                   // Lemma 3.1: w_i^T s_i = a_i^T p_i
        for (std::size_t i = 0; i < m; ++i) product *= dot(A.row(i), g.P[i].data(), n);
        check(std::fabs(std::fabs(product) / abs_det(Q) - 1) < 1e-10, "Lemma 3.1: |det(W^T H_1 A^T)| is the product of the pivots");
        // Same recurrence and L^{-1}: R = P L^{-1}
        const Matrix L = matmul(A, P);
        check(distance(matmul(R, L), P) < 1e-9, "R = P L^{-1}");
    }

    // 3. Linear programs, Theorem 3.10.
    {
        using Status = ExplicitLpResult::Status;
        const std::size_t m = 6, n = 10;
        const Matrix A = random_matrix(m, n, 31);
        const Vector b = random_vector(m, 32);
        Vector u = positive(m, 33);
        u[1] = u[4] = 0;
        const Vector c = matTvec(A, u);                       // then the optimum is b^T u, by duality
        const ExplicitLpResult r = solve_explicit_lp(c, A, b);
        check(r.status == Status::Optimal, "LP with c = A^T u, u >= 0: optimal");
        check(std::fabs(r.value - dot(b, u)) < 1e-12 && max_abs_diff(r.u, u) < 1e-12, "LP: value b^T u and multipliers u");
        check(r.free_slacks == std::vector<std::size_t>({1, 4}), "LP: the zero multipliers are recognised");
        const Vector x = r.optimal_point({2.0, 0.5}, random_vector(n - m, 34));
        const Vector ax = matvec(A, x);
        bool inside = true;
        for (std::size_t i = 0; i < m; ++i) inside = inside && ax[i] <= b[i] + 1e-12;
        check(inside && std::fabs(dot(c, x) - r.value) < 1e-11, "LP: the other optimal points are feasible, same value");
        // Unbounded in the two ways of the theorem; the ray proves it.
        for (int kind = 0; kind < 2; ++kind) {
            Vector cu = c;
            if (kind == 0) cu[0] += 1; else { Vector v = u; v[2] = -0.3; cu = matTvec(A, v); }
            const ExplicitLpResult s = solve_explicit_lp(cu, A, b);
            bool good = s.status == Status::Unbounded && dot(cu, s.ray) > 1e-6;
            if (good) for (double t : matvec(A, s.ray)) good = good && t <= 1e-12;
            check(good, kind ? "LP with a negative multiplier: unbounded, with a ray" : "LP with H c != 0: unbounded, with a ray");
        }
        // m = n with positive multipliers: x* is the only optimal point (the paper says "infinite").
        const Matrix S = well_conditioned(n, 35);
        const ExplicitLpResult o = solve_explicit_lp(matTvec(S, Vector(n, 1.0)), S, random_vector(n, 36));
        check(o.status == Status::Optimal && o.free_slacks.empty() && o.set.Z.cols == 0, "LP with m = n: one optimal point");
    }

    // 4. Outside the hypotheses the code says so.
    {
        Matrix A = random_matrix(4, 6, 41);
        for (std::size_t j = 0; j < 6; ++j) A(3, j) = A(0, j) - A(2, j);
        check(!explicit_solution(A, random_vector(4, 42)).full_rank, "dependent rows are reported");
        check(!explicit_solution(random_matrix(7, 6, 43), random_vector(7, 44)).full_rank, "m > n is reported");
        check(solve_explicit_lp(Vector(6, 1.0), A, Vector(4, 0.0)).status == ExplicitLpResult::Status::RankDeficient,
              "LP: dependent rows are reported");
    }
    return finish();
}
