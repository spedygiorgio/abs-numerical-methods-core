// test_stochastic.cpp - systems with a random right-hand side (stochastic.hpp).
//
// Checked: (1) the example of math/0105168, with the exact fractions; (2) the law of the solution
// against its definition for several methods, and the formulas of the paper for the partial solutions;
// (3) samples: single outcomes, empirical covariance, a right-hand side that is not normal;
// (4) redundant equations, with independent and with dependent right-hand sides; (5) Huang has the
// smallest total variance; (6) random starting point, conditional law; (7) refused parameters and input.
#include "absla/stochastic.hpp"
#include "absla/subclasses.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

static double diff(const Matrix& X, const Matrix& Y) { return max_abs_diff(X.data, Y.data); }
static Matrix sandwich(const Matrix& F, const Matrix& S) { return matmul(matmul(F, S), transpose(F)); }
static double trace(const Matrix& X) {
    double t = 0;
    for (std::size_t i = 0; i < X.rows; ++i) t += X(i, i);
    return t;
}
static Parameters random_z() {      // z_i = w_i random: an arbitrary member of the class
    Parameters P;
    P.name = "random z";
    P.z = [](const State& st) { return random_vector(st.A.cols, 900 + unsigned(st.i)); };
    return P;
}
// The parameters actually used in the example of the paper: z_i = a_i, w_i = e_i.
static Parameters paper_parameters() {
    Parameters P = params::huang();
    P.w = [](const State& st) { return unit(st.A.cols, st.i); };
    return P;
}

int main() {
    // ---- (1) the example of section 5 of math/0105168 ------------------------------------------------
    {
        Matrix A(3, 6);
        A.data = {1, 3, -1, 0, 2, 0,   0, -2, 4, 1, 0, 0,   0, -4, 1, 0, -2, 1};
        const NormalLaw eta{{6, 12, 2}, Matrix::identity(3)};
        const NormalLaw start{Vector(6, 1.0), {}};
        const auto R = solve_stochastic(A, eta, paper_parameters(), {}, start);
        // xi_4 = c0 + G eta: the coefficients printed in the paper, over 630.
        Matrix G(6, 3);
        G.data = {479, 120, 315,  -388, 300, -630,  -199, 300, -315,  20, 30, 0,  558, -360, 630,  -237, 180, -315};
        for (double& t : G.data) t /= 630;
        check(R.compatible && R.rank == 3 && diff(R.G, G) < 1e-13, "paper's example: xi_4 as a function of eta");
        Vector U = {-865, -850, -535, 440, 1440, 15};
        for (double& t : U) t /= 630;
        const Vector Gv = matvec(G, eta.mean);
        for (std::size_t k = 0; k < 6; ++k) U[k] += Gv[k];
        check(max_abs_diff(R.law.mean, U) < 1e-13, "... and its mean");
        check(std::fabs(R.steps[0].tau_mean + 1) < 1e-14 && std::fabs(R.steps[0].alpha_var - 1.0 / 225) < 1e-14 &&
              std::fabs(R.steps[1].tau_var - 13.0 / 9) < 1e-13 && std::fabs(R.steps[2].tau_mean + 169.0 / 105) < 1e-13,
              "... and the laws of the steps");
        // The covariance printed in the paper is wrong: A Sigma A^T must be I.
        check(diff(sandwich(A, R.law.cov), Matrix::identity(3)) < 1e-12, "our covariance satisfies A Sigma A^T = I");
        check(std::fabs(R.law.cov(0, 0) - (479.0 * 479 + 120.0 * 120 + 315.0 * 315) / (630.0 * 630)) < 1e-13,
              "variance of the first component: " + num(R.law.cov(0, 0)) + " (0.525 in the paper)");
    }
    const std::size_t m = 6, n = 10;
    const Matrix A = random_matrix(m, n, 1);
    const Matrix F = random_matrix(m, m, 2), S = matmul(F, transpose(F));   // a full covariance matrix
    const NormalLaw eta{random_vector(m, 3), S};
    const NormalLaw fixed{random_vector(n, 4), {}};
    // ---- (2) definition of solution and formulas of the paper ------------------------------------------
    for (const Parameters& P : {params::huang(), params::implicit_lu_pivot(), params::implicit_lu(), random_z()}) {
        const auto R = solve_stochastic(A, eta, P, {}, fixed);
        const double e1 = max_abs_diff(matvec(A, R.law.mean), eta.mean), e2 = diff(sandwich(A, R.law.cov), S);
        check(e1 < 1e-10 && e2 < 1e-10, P.name + ": A xi has the law of eta (" + num(e1) + ", " + num(e2) + ")");
        const auto g = solve_generic(A, eta.mean, P, {}, fixed.mean);
        // Theorem 4.6: Cov xi = sum_jk cov(alpha_j, alpha_k) p_j p_k^T, E xi = xi_1 - sum E(alpha_j) p_j.
        Matrix sum(n, n);
        Vector mean = fixed.mean;
        double variances = 0;
        for (std::size_t j = 0; j < R.rank; ++j) {
            variances = std::max(variances, std::fabs(R.alpha_cov(j, j) - R.steps[j].alpha_var) / R.steps[j].alpha_var);
            for (std::size_t r = 0; r < n; ++r) mean[r] -= R.steps[j].alpha_mean * g.P[j][r];
            for (std::size_t k = 0; k < R.rank; ++k)
                for (std::size_t r = 0; r < n; ++r)
                    for (std::size_t c = 0; c < n; ++c) sum(r, c) += R.alpha_cov(j, k) * g.P[j][r] * g.P[k][c];
        }
        check(diff(sum, R.law.cov) < 1e-9 && max_abs_diff(mean, R.law.mean) < 1e-11 && variances < 1e-9,
              P.name + ": the sums of theorem 4.6");
    }
    {   // xi_{i+1} solves the first i equations (theorem 4.7)
        bool ok = true;
        for (std::size_t i = 1; i <= m; ++i) {
            StochasticOptions o;
            o.max_steps = i;
            const auto R = solve_stochastic(A, eta, params::huang(), o, fixed);
            const Vector Am = matvec(A, R.law.mean);
            const Matrix AC = sandwich(A, R.law.cov);
            ok = ok && R.rank == i;
            for (std::size_t r = 0; r < i; ++r) {
                ok = ok && std::fabs(Am[r] - eta.mean[r]) < 1e-11;
                for (std::size_t c = 0; c < i; ++c) ok = ok && std::fabs(AC(r, c) - S(r, c)) < 1e-11;
            }
        }
        check(ok, "after i steps the first i equations hold, in law");
    }
    {   // scaled class, square systems: the solution is A^-1 eta whatever the method
        const std::size_t q = 7;
        const Matrix B = spd_matrix(q, 5), T = random_matrix(q, q, 6), Sq = matmul(T, transpose(T));
        const NormalLaw e{random_vector(q, 7), Sq};
        Matrix Binv(q, q);
        for (std::size_t j = 0; j < q; ++j) {
            const Vector c = ref::lu_solve(B, unit(q, j));
            for (std::size_t k = 0; k < q; ++k) Binv(k, j) = c[k];
        }
        for (const Parameters& P : {params::abs_cholesky(), params::implicit_qr()}) {
            const auto R = solve_stochastic(B, e, P);
            check(diff(R.G, Binv) < 1e-9 && diff(R.law.cov, sandwich(Binv, Sq)) < 1e-9, P.name + ": G = A^-1");
        }
    }
    // ---- (3) outcomes ------------------------------------------------------------------------------------
    {
        const auto R = solve_stochastic(A, eta, params::huang(), {}, fixed);
        double worst = 0;
        for (unsigned s = 0; s < 20; ++s) {
            const Vector b = random_vector(m, 50 + s);
            worst = std::max(worst, max_abs_diff(R.realize(A, fixed.mean, b), solve_generic(A, b, params::huang(), {}, fixed.mean).x));
        }
        check(worst < 1e-11, "one outcome = the ordinary ABS method on it (" + num(worst) + ")");
        // eta = v + F t with t uniform, variance 1: not normal, same mean and covariance.
        std::mt19937 g(8);
        const int samples = 100000;
        Vector mean(n, 0.0);
        Matrix cov(n, n);
        for (int k = 0; k < samples; ++k) {
            Vector t(m);
            for (double& c : t) c = (double(g()) / 4294967296.0 - 0.5) * std::sqrt(12.0);
            Vector b = matvec(F, t);
            for (std::size_t i = 0; i < m; ++i) b[i] += eta.mean[i];
            const Vector x = R.realize(A, fixed.mean, b);
            for (std::size_t i = 0; i < n; ++i) {
                mean[i] += (x[i] - R.law.mean[i]) / samples;
                for (std::size_t j = 0; j < n; ++j) cov(i, j) += (x[i] - R.law.mean[i]) * (x[j] - R.law.mean[j]) / samples;
            }
        }
        const double top = trace(R.law.cov);
        check(norm(mean) < 0.02 * std::sqrt(top) && diff(cov, R.law.cov) < 0.02 * top,
              "100000 samples of a non-normal eta: same mean and covariance (" + num(diff(cov, R.law.cov) / top) + ")");
    }
    // ---- (4) redundant equations ---------------------------------------------------------------------------
    {
        Matrix B = A;
        for (std::size_t c = 0; c < n; ++c) B(4, c) = 2 * A(0, c) - A(2, c);
        Vector mean = eta.mean;
        mean[4] = 2 * mean[0] - mean[2];
        const auto I = solve_stochastic(B, {mean, Matrix::identity(m)}, params::huang());
        check(!I.compatible && I.failed_step == 4 && I.rank == 4 && I.H.rows == 0, "independent right-hand sides: no solution, although the means agree");
        // eta_4 = 2 eta_0 - eta_2 exactly: S is singular and the system has a solution.
        Matrix L = F;
        for (std::size_t c = 0; c < m; ++c) L(4, c) = 2 * F(0, c) - F(2, c);
        const Matrix S0 = matmul(L, transpose(L));
        for (const Parameters& P : {params::huang(), params::implicit_lu_pivot(), random_z()}) {
            const auto R = solve_stochastic(B, {mean, S0}, P);
            check(R.compatible && R.rank == m - 1 && R.dependent_steps == std::vector<std::size_t>{4} &&
                  diff(sandwich(B, R.law.cov), S0) < 1e-10, P.name + ": dependent right-hand sides, solved");
        }
        const auto C = solve_stochastic(B, {mean, {}}, params::huang());
        check(C.compatible && diff(C.law.cov, Matrix(n, n)) == 0, "constant eta: ordinary system, zero covariance");
        mean[4] += 1;
        const auto W = solve_stochastic(B, {mean, S0}, params::huang());
        check(!W.compatible && W.failed_step == 4, "wrong mean: no solution");
    }
    // ---- (5) Huang has the smallest total variance -----------------------------------------------------------
    {
        const auto Hu = solve_stochastic(A, eta, params::huang(), {}, fixed);
        const double best = trace(Hu.law.cov);
        const double lx = trace(solve_stochastic(A, eta, params::implicit_lu_pivot(), {}, fixed).law.cov);
        const double rz = trace(solve_stochastic(A, eta, random_z(), {}, fixed).law.cov);
        check(best < lx && best < rz, "total variance: Huang " + num(best) + ", implicit LX " + num(lx) + ", random " + num(rz));
        // The difference is exactly trace(N S N^T), N = G - A^+.
        const auto R = solve_stochastic(A, eta, random_z(), {}, fixed);
        Matrix N = R.G;
        for (std::size_t k = 0; k < N.data.size(); ++k) N.data[k] -= Hu.G.data[k];
        check(std::fabs(rz - best - trace(sandwich(N, S))) < 1e-9 * rz, "... and the difference is that of the proof");
        // Weighted Huang, H_1 = D: smallest trace(D^-1 Cov).
        Matrix D(n, n);
        for (std::size_t k = 0; k < n; ++k) D(k, k) = 1.0 + double(k);
        auto weighted = [&](const Matrix& C) { double t = 0; for (std::size_t k = 0; k < n; ++k) t += C(k, k) / D(k, k); return t; };
        const auto Wh = solve_stochastic(A, eta, params::weighted_huang(D), {}, fixed);
        check(weighted(Wh.law.cov) < weighted(Hu.law.cov) && trace(Wh.law.cov) > best, "weighted Huang: smallest weighted variance");
    }
    // ---- (6) random starting point ------------------------------------------------------------------------------
    {
        const Matrix C = spd_matrix(n, 9);
        const NormalLaw prior{random_vector(n, 10), C};
        for (const Parameters& P : {params::huang(), params::implicit_lu_pivot()}) {
            const auto R = solve_stochastic(A, eta, P, {}, prior);
            check(diff(sandwich(A, R.law.cov), S) < 1e-9 && max_abs_diff(matvec(A, R.law.mean), eta.mean) < 1e-10,
                  P.name + ": random xi_1, A xi still has the law of eta");
        }
        // H_1 = C: conditional law of the prior given A x = b.  Reference: the textbook formulas
        //   mean = mu + C A^T (A C A^T)^-1 (b - A mu),   cov = C - C A^T (A C A^T)^-1 A C.
        auto conditional = [](const Matrix& B, const NormalLaw& p, const Vector& b) {
            const Matrix BC = matmul(B, p.cov), K = matmul(BC, transpose(B));
            Vector r = matvec(B, p.mean);
            for (std::size_t i = 0; i < r.size(); ++i) r[i] = b[i] - r[i];
            NormalLaw q = p;
            const Vector shift = matTvec(BC, ref::lu_solve(K, r));
            for (std::size_t k = 0; k < shift.size(); ++k) q.mean[k] += shift[k];
            for (std::size_t j = 0; j < B.cols; ++j) {
                Vector c(B.rows);
                for (std::size_t i = 0; i < B.rows; ++i) c[i] = BC(i, j);
                const Vector d = matTvec(BC, ref::lu_solve(K, c));
                for (std::size_t k = 0; k < B.cols; ++k) q.cov(k, j) -= d[k];
            }
            return q;
        };
        const NormalLaw q = conditional(A, prior, eta.mean);
        const auto R = solve_stochastic(A, {eta.mean, {}}, params::weighted_huang(C), {}, prior);
        check(max_abs_diff(R.law.mean, q.mean) < 1e-9 && diff(R.law.cov, q.cov) < 1e-9, "H_1 = C: conditional law given A x = b");
        check(diff(R.H, R.law.cov) < 1e-9, "... and the final Abaffian IS the conditional covariance");
        // Data with errors, A x + e = b: unknowns (x, e).  Compare with C - C A^T (A C A^T + S)^-1 A C.
        Matrix AI(m, n + m), big(n + m, n + m);
        Vector mu = prior.mean;
        mu.resize(n + m, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) AI(i, j) = A(i, j);
            AI(i, n + i) = 1;
            for (std::size_t j = 0; j < m; ++j) big(n + i, n + j) = S(i, j);
        }
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) big(i, j) = C(i, j);
        const auto E = solve_stochastic(AI, {eta.mean, {}}, params::weighted_huang(big), {}, {mu, big});
        // Reference for the block of x: gain K = C A^T (A C A^T + S)^-1.
        Matrix K = sandwich(A, C);
        for (std::size_t k = 0; k < K.data.size(); ++k) K.data[k] += S.data[k];
        const Matrix AC = matmul(A, C);
        double worst = 0;
        for (std::size_t j = 0; j < n; ++j) {
            Vector c(m);
            for (std::size_t i = 0; i < m; ++i) c[i] = AC(i, j);
            const Vector d = matTvec(AC, ref::lu_solve(K, c));
            for (std::size_t k = 0; k < n; ++k) worst = std::max(worst, std::fabs(E.law.cov(k, j) - (C(k, j) - d[k])));
        }
        check(worst < 1e-9, "data with errors: Bayesian (Kalman) covariance (" + num(worst) + ")");
    }
    // ---- (7) refused input ------------------------------------------------------------------------------------------
    {
        const Matrix B = spd_matrix(5, 11);
        const NormalLaw e{Vector(5, 1.0), Matrix::identity(5)};
        auto throws = [](auto f) { try { f(); } catch (const std::invalid_argument&) { return true; } return false; };
        check(throws([&] { solve_stochastic(B, e, params::hestenes_stiefel()); }), "conjugate gradients refused: directions would be random");
        check(throws([&] { solve_stochastic(B, e, params::gmres()); }), "GMRES refused");
        check(throws([&] { solve_stochastic(B, {Vector(4), {}}, params::huang()); }), "wrong size of the mean");
        check(throws([&] { solve_stochastic(B, {Vector(5), Matrix::identity(4)}, params::huang()); }), "wrong size of the covariance");
        Matrix bad = Matrix::identity(5);
        bad(0, 1) = 0.5;
        check(throws([&] { solve_stochastic(B, {Vector(5), bad}, params::huang()); }), "covariance not symmetric");
        bad(0, 1) = 0;
        bad(2, 2) = -1;
        check(throws([&] { solve_stochastic(B, {Vector(5), bad}, params::huang()); }), "negative variance");
        check(throws([&] { solve_stochastic(B, e, params::huang(), {}, {{}, Matrix::identity(5)}); }), "random xi_1 without a mean");
        Parameters stop = params::huang();
        stop.z = [](const State& st) { return st.i == 2 ? Vector(5, 0.0) : Vector(st.A.row(st.i), st.A.row(st.i) + 5); };
        const auto R = solve_stochastic(B, e, stop);
        check(R.breakdown && R.failed_step == 2 && R.rank == 2, "breakdown of the parameters reported");
    }
    return finish();
}
