// test_reprojection.cpp - adaptive reprojection (Options::reproject_kappa, IterativeOptions::reproject_kappa).
//
//   (1) Pascal matrix: the directions are conjugate only with a second projection; (2) nothing is repeated, and nothing
//   changes, where it is not needed; (3) dependent equations; (4) the two engines agree; (5) ABS-Craig on an
//   ill-conditioned system; (6) the other iterative methods, also with restart and window; (7) wrong arguments.
#include "testing.hpp"

using namespace absla;
using namespace testing;

namespace {
// max over i != j of |p_i^T A p_j| / (||p_i||_A ||p_j||_A)
double conjugacy(const Matrix& A, const std::vector<Vector>& P) {
    double worst = 0.0;
    for (std::size_t i = 0; i < P.size(); ++i) {
        const Vector Ap = matvec(A, P[i]);
        for (std::size_t j = 0; j < i; ++j)
            worst = std::max(worst, std::fabs(dot(P[j], Ap)) / std::sqrt(dot(P[i], Ap) * dot(P[j], matvec(A, P[j]))));
    }
    return worst;
}
Matrix with_singular_values(std::size_t m, std::size_t n, double cond, unsigned seed) {   // in geometric progression
    const std::size_t k = std::min(m, n);
    const Matrix U = MgsFactorization(random_matrix(m, k, seed)).Q, V = MgsFactorization(random_matrix(n, k, seed + 1)).Q;
    Matrix A(m, n);
    for (std::size_t t = 0; t < k; ++t)
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, t) * std::pow(cond, -double(t) / double(k - 1)) * V(j, t);
    return A;
}
double relative_residual(const Matrix& A, const Vector& x, const Vector& b) { return residual_norm(A, x, b) / norm(b); }
double error(const Vector& x, const Vector& y) {
    Vector d = x;
    for (std::size_t i = 0; i < d.size(); ++i) d[i] -= y[i];
    return norm(d) / norm(y);
}
template <class F> bool refused(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
}  // namespace

int main() {
    Options adaptive;
    adaptive.dep_tol = 1e-15, adaptive.reproject_kappa = 1.25;
    Options once;
    once.dep_tol = 1e-15;

    std::printf("== 1. Pascal matrix, z_i = row of A, w_i = z_i ==\n");
    {
        Matrix A(10, 10, 1.0);
        for (std::size_t i = 1; i < 10; ++i)
            for (std::size_t j = 1; j < 10; ++j) A(i, j) = A(i - 1, j) + A(i, j - 1);
        Parameters prm;
        prm.v_depends_on_p = true;
        prm.v = [](const State& s) { return s.p; };
        prm.z = [](const State& s) { return Vector(s.A.row(s.i), s.A.row(s.i) + s.A.cols); };
        const Vector b = matvec(A, random_vector(10, 3));
        const GenericResult plain = solve_generic(A, b, prm, once), good = solve_generic(A, b, prm, adaptive);
        check(conjugacy(A, plain.P) > 1e-7, "one projection: conjugacy lost, " + num(conjugacy(A, plain.P)));
        check(conjugacy(A, good.P) < 1e-8 && good.rank == 10, "adaptive: " + num(conjugacy(A, good.P)));
        check(good.reprojected > 0 && good.reprojected <= 30 && plain.reprojected == 0, "repeated products are counted: " + std::to_string(good.reprojected));
        check(relative_residual(A, good.x, b) < 1e-14, "residual " + num(relative_residual(A, good.x, b)));
    }

    std::printf("\n== 2. well-conditioned matrix: nothing to repeat ==\n");
    {
        Matrix A = random_matrix(40, 40, 4);
        for (std::size_t i = 0; i < 40; ++i) {
            for (std::size_t j = 0; j < i; ++j) A(i, j) = A(j, i);
            A(i, i) += 20.0;
        }
        const Vector b = matvec(A, random_vector(40, 5));
        const GenericResult p = solve_generic(A, b, params::abs_cholesky(), once), q = solve_generic(A, b, params::abs_cholesky(), adaptive);
        check(q.reprojected == 0 && p.x == q.x, "the solution is the same, digit by digit");
    }

    std::printf("\n== 3. dependent equations ==\n");
    for (const Parameters& prm : {params::huang(), params::implicit_lu_pivot()}) {
        const Matrix A = matmul(random_matrix(12, 5, 6), random_matrix(5, 15, 7));    // rank 5
        const Vector b = matvec(A, random_vector(15, 8));
        Options o;
        o.reproject_kappa = 1.25;
        const GenericResult g = solve_generic(A, b, prm, o);
        check(g.compatible && !g.breakdown && g.rank == 5 && relative_residual(A, g.x, b) < 1e-12, prm.name + ": rank 5");
        Vector c = b;
        c[11] += 1.0;
        check(!solve_generic(A, c, prm, o).compatible, prm.name + ": contradictory equations found");
    }

    std::printf("\n== 4. the engine without Abaffian ==\n");
    {
        const Matrix A = with_singular_values(30, 30, 1e6, 9), S = matmul(transpose(A), A);
        const Vector b = matvec(S, random_vector(30, 10));
        for (const Parameters& prm : {params::huang(), params::abs_cholesky(), params::implicit_qr()}) {
            const Matrix& M = prm.v_depends_on_p ? S : A;
            const LimitedMemoryResult l = solve_limited_memory(M, b, prm, adaptive);
            const GenericResult g = solve_generic(M, b, prm, adaptive);
            check(l.reprojected > 0 && g.reprojected > 0 && relative_residual(M, l.x, b) < 1e-9 && relative_residual(M, g.x, b) < 1e-9,
                  prm.name + ": residuals " + num(relative_residual(M, l.x, b)) + ", " + num(relative_residual(M, g.x, b)));
        }
    }

    std::printf("\n== 5. ABS-Craig ==\n");
    {
        const Matrix A = with_singular_values(60, 60, 1e8, 11);
        const Vector xs = random_vector(60, 12), b = matvec(A, xs);
        IterativeOptions o;
        o.tol = 1e-12;
        const IterativeResult plain = abs_craig(A, b, o);
        o.reproject_kappa = 2.0;
        const IterativeResult good = abs_craig(A, b, o);
        check(!plain.converged && good.converged && relative_residual(A, good.x, b) < 1.1e-11,
              "cond 1e8: " + std::to_string(plain.iterations) + " iterations without convergence, " + std::to_string(good.iterations) + " with");
        check(good.reprojected > 0 && good.matvecs < plain.matvecs, "fewer products: " + std::to_string(plain.matvecs) + ", " + std::to_string(good.matvecs));
        Vector c = b;                                              // a row twice, with different right-hand sides
        Matrix B = A;
        for (std::size_t j = 0; j < 60; ++j) B(1, j) = B(0, j);
        c[0] = 1.0, c[1] = 2.0;
        const IterativeResult wrong = abs_craig(B, c, o);
        check(!wrong.converged && wrong.iterations <= 120, "incompatible system: no solution declared");
    }

    std::printf("\n== 6. the other iterative methods ==\n");
    {
        const Matrix R = with_singular_values(60, 60, 1e3, 13), A = matmul(transpose(R), R);
        const Vector xs = random_vector(60, 14), b = matvec(A, xs);
        IterativeOptions o;
        o.tol = 1e-11, o.reproject_kappa = 1.25;
        check(error(abs_cg(A, b, o).x, xs) < 1e-4, "ABS-CG");
        check(error(abs_gmres(A, b, o).x, xs) < 1e-4, "ABS-GMRES");
        const Vector c = matvec(R, xs);
        check(error(abs_lsqr(R, c, o).x, xs) < 1e-4, "ABS-LSQR");
        const IterativeResult s = abs_cg(A, b, o);
        check(s.reprojected > 0 && s.matvecs == s.iterations + s.reprojected, "ABS-CG: products = iterations + repetitions");
        const Matrix W = well_conditioned(60, 15, 20.0);
        const Vector d = matvec(W, xs);
        o.restart = 7;
        check(error(abs_gmres(W, d, o).x, xs) < 1e-9, "ABS-GMRES with restart");
        check(error(abs_craig(W, d, o).x, xs) < 1e-9, "ABS-Craig with restart");
        o.restart = 0, o.window = 5;
        check(error(abs_gmres(W, d, o).x, xs) < 1e-9, "ABS-GMRES with window");
        Matrix N(2, 2);                                            // indefinite: the squared lengths can be negative
        N(0, 0) = 2, N(1, 1) = -3;
        o.window = 0;
        const IterativeResult i = abs_cg(N, Vector{2.0, -3.0}, o);
        check(i.converged && error(i.x, Vector{1.0, 1.0}) < 1e-12, "ABS-CG, indefinite matrix");
    }

    std::printf("\n== 7. wrong arguments ==\n");
    {
        const Matrix A = Matrix::identity(3);
        const Vector b(3, 1.0);
        for (double kappa : {-1.0, 0.5, 1.0, std::nan("")}) {
            Options o;
            o.reproject_kappa = kappa;
            IterativeOptions i;
            i.reproject_kappa = kappa;
            check(refused([&] { solve_generic(A, b, params::huang(), o); }) && refused([&] { solve_limited_memory(A, b, params::huang(), o); }) &&
                      refused([&] { abs_cg(A, b, i); }) && refused([&] { abs_craig(A, b, i); }),
                  "kappa = " + num(kappa) + " refused");
        }
        Matrix G = Matrix::identity(3);
        G(0, 0) = 2.0;
        check(refused([&] { solve_generic(A, b, params::weighted_huang(G), adaptive); }), "H_1 different from I refused");
    }
    return finish();
}
