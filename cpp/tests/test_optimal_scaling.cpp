// test_optimal_scaling.cpp - optimally conditioned scaling vectors (optimal_scaling.hpp).
//
// Checked: (1) the formula of Spedicato and Yang, v_i = A^-T H_i s, gives an update matrix
// B = W^T A^T V equal to I and the same vectors as the form without inverse; (2) every method keeps
// its iterates and its Abaffian, while cond(B) falls to 1; (3) rectangular systems, general
// solution, redundant and incompatible equations; (4) the bound for bordered matrices; (5) cond(B)
// = 1 does not bound the norm of H, the minimal-norm update does; (6) on an ill-conditioned system
// an oblique method gains many digits, and the gain comes from the step length; (7) wrong input.
#include "absla/optimal_scaling.hpp"
#include "absla/subclasses.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

static double max_entry_diff(const Matrix& X, const Matrix& Y) { return max_abs_diff(X.data, Y.data); }

// Q with orthonormal rows (Gram-Schmidt, twice).
static Matrix orthogonal(std::size_t n, unsigned seed) {
    Matrix Q = random_matrix(n, n, seed);
    for (std::size_t i = 0; i < n; ++i) {
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t j = 0; j < i; ++j) {
                const double c = dot(Q.row(i), Q.row(j), n);
                for (std::size_t k = 0; k < n; ++k) Q(i, k) -= c * Q(j, k);
            }
        const double q = norm(Q.row(i), n);
        for (std::size_t k = 0; k < n; ++k) Q(i, k) /= q;
    }
    return Q;
}

// Huang's search direction with an OBLIQUE update: w_i makes with s_i an angle of cosine `cosine`.
static Parameters oblique(double cosine) {
    Parameters P = params::huang();
    auto g = std::make_shared<std::mt19937>(5);
    P.on_start = [g]() { g->seed(5); };
    P.w = [g, cosine](const State& st) {
        std::uniform_real_distribution<double> d(-1, 1);
        const std::size_t n = st.s.size();
        const double ns = norm(st.s);
        Vector w(n);
        for (double& t : w) t = d(*g);
        const double q = dot(w, st.s) / (ns * ns);
        for (std::size_t k = 0; k < n; ++k) w[k] -= q * st.s[k];
        const double nw = norm(w), sine = std::sqrt(1 - cosine * cosine);
        for (std::size_t k = 0; k < n; ++k) w[k] = sine * w[k] / nw + cosine * st.s[k] / ns;
        return w;
    };
    return P;
}

static Matrix dense(const LowRankAbaffian& H) {
    Matrix D(H.n, H.n);
    for (std::size_t k = 0; k < H.n; ++k) {
        const Vector row = H.apply_transpose(unit(H.n, k));
        std::copy(row.begin(), row.end(), D.row(k));
    }
    return D;
}

int main() {
    // ---- (1) the formula of the paper, with the inverse, step by step --------------------------------
    {
        const std::size_t n = 12;
        const Matrix A = well_conditioned(n, 1), At = transpose(A);
        Matrix H = Matrix::identity(n);
        std::vector<Vector> V, W, T;
        for (std::size_t i = 0; i < n; ++i) {
            const Vector t = random_vector(n, 100 + unsigned(i));   // s = A^T t is an arbitrary vector
            const Vector Hs = matvec(H, matTvec(A, t));
            const Vector v = ref::lu_solve(At, Hs);                 // v_i = A^-T H_i s
            Vector w = matTvec(H, random_vector(n, 200 + unsigned(i)));   // w_i = H_i^T t', w^T H_i s = 1
            const double ws = dot(w, Hs);
            for (double& q : w) q /= ws;
            const Vector s = matvec(H, matTvec(A, v)), q = matTvec(H, w);
            for (std::size_t k = 0; k < n; ++k)
                for (std::size_t c = 0; c < n; ++c) H(k, c) -= s[k] * q[c];
            V.push_back(v), W.push_back(w), T.push_back(t);
        }
        const double e = max_entry_diff(update_matrix(A, V, W), Matrix::identity(n));
        check(e < 1e-8, "paper's formula v = A^-T H s: B = I (" + num(e) + ")");

        // The same choices handed to the form without inverse: v_i starts from t_i.
        Parameters P;
        P.v = [&](const State& st) { return T[st.i]; };
        P.z = [](const State& st) { return st.s; };
        P.w = [&](const State& st) { return W[st.i]; };
        const auto R = solve_optimally_conditioned(A, random_vector(n, 3), P);
        double d = 0;
        for (std::size_t i = 0; i < R.rank; ++i) d = std::max(d, max_abs_diff(R.V[i], V[i]) / norm(V[i]));
        check(R.rank == n && d < 1e-8, "the form without A^-T gives the same scaling vectors (" + num(d) + ")");
    }
    // ---- (2) same iterates and same H for every method, cond(B) = 1 ----------------------------------
    {
        const std::size_t n = 20;
        const Matrix G = well_conditioned(n, 4), S = spd_matrix(n, 5);
        const std::vector<std::pair<Parameters, const Matrix*>> methods = {
            {params::huang(), &G},        {params::implicit_lu(), &G}, {params::implicit_lu_pivot(), &G},
            {params::implicit_qr(), &G},  {params::gmres(), &G},       {params::abs_cholesky(), &S},
            {params::hestenes_stiefel(), &S}, {oblique(0.8), &G}};
        for (std::size_t q = 0; q < methods.size(); ++q) {
            const Parameters& P = methods[q].first;
            const Matrix& A = *methods[q].second;
            const std::string name = q + 1 == methods.size() ? "oblique Huang" : P.name;
            const Vector xs = random_vector(n, 6), b = matvec(A, xs);
            double dx = 0, dH = 0;
            for (std::size_t k : {1, 4, 9}) {        // stop after k steps (Krylov methods converge early)
                const auto g = solve_generic(A, b, P, {}, {}, k);
                const auto o = solve_optimally_conditioned(A, b, P, {}, {}, k);
                dx = std::max(dx, max_abs_diff(g.x, o.x));
                dH = std::max(dH, max_entry_diff(g.H, dense(o.H)));
            }
            auto W = std::make_shared<std::vector<Vector>>();
            const auto g = solve_generic(A, b, record_updates(P, W), {}, {}, 9);
            const auto o = solve_optimally_conditioned(A, b, P, {}, {}, 9);
            const double before = condition_number(update_matrix(A, g.V, *W));
            const double after = condition_number(update_matrix(A, o.V, o.H.G));
            check(dx < 1e-9 && dH < 1e-9, name + ": same iterates (" + num(dx) + ") and same H (" + num(dH) + ")");
            check(before > 1.5 && after < 1 + 1e-6, name + ": cond(B) from " + num(before) + " to 1 + " + num(after - 1));
        }
    }
    // ---- (3) rectangular, redundant and incompatible systems -----------------------------------------
    {
        const std::size_t m = 9, n = 15;
        Matrix A = random_matrix(m, n, 7);
        for (std::size_t c = 0; c < n; ++c) A(5, c) = A(1, c) - 2 * A(3, c);   // redundant row
        Vector b = matvec(A, random_vector(n, 8));
        const auto R = solve_optimally_conditioned(A, b, params::implicit_lu_pivot());
        check(R.compatible && R.rank == m - 1 && R.dependent_steps == std::vector<std::size_t>{5},
              "redundant equation found and skipped");
        check(residual_norm(A, R.x, b) < 1e-12, "underdetermined system solved");
        const Vector y = R.H.with_null_component(R.x, random_vector(n, 9));
        check(residual_norm(A, y, b) < 1e-12 && max_abs_diff(y, R.x) > 1e-3, "general solution x + H^T q");
        const auto M = solve_optimally_conditioned(A, b, params::huang());
        check(max_abs_diff(M.x, solve(A, b, Method::ModifiedHuang).x) < 1e-12, "Huang: minimum-norm solution");
        b[5] += 1;
        const auto I = solve_optimally_conditioned(A, b, params::huang());
        check(!I.compatible && I.failed_step == 5, "incompatible equation reported");
    }
    // ---- (4) the bound for bordered positive definite matrices ----------------------------------------
    {
        const std::size_t k = 8;
        bool holds = true;
        double tightest = 1e300;
        for (unsigned seed = 0; seed < 200; ++seed) {
            const Matrix F = random_matrix(k + 1, k + 1, 300 + seed);
            const Matrix C1 = matmul(transpose(F), F);            // the bordered matrix
            Matrix C(k, k);
            Vector d(k);
            for (std::size_t i = 0; i < k; ++i) {
                d[i] = C1(i, k);
                for (std::size_t j = 0; j < k; ++j) C(i, j) = C1(i, j);
            }
            const Vector ev = singular_values(C);                 // = eigenvalues, C is positive definite
            const double mu = C1(k, k), f2 = dot(d, ref::lu_solve(C, d)) / mu;
            const double bound = bordered_condition_bound(ev.back(), ev.front(), mu, f2);
            const double ratio = bound / condition_number(C1);
            holds = holds && ratio > 1 - 1e-6;
            tightest = std::min(tightest, ratio);
        }
        check(holds, "cond of 200 bordered matrices below the bound (smallest ratio " + num(tightest) + ")");
        // C = I, mu = 1: the bound is attained.
        Matrix E = Matrix::identity(3);
        E(0, 2) = E(2, 0) = 0.6;
        check(std::fabs(condition_number(E) - bordered_condition_bound(1, 1, 1, 0.36)) < 1e-12, "the bound is strict (attained)");
    }
    // ---- (5) cond(B) = 1 says nothing about the norm of H ----------------------------------------------
    {
        const std::size_t n = 20;
        const Matrix A = well_conditioned(n, 10);
        const Vector b = random_vector(n, 11);
        const auto O = solve_optimally_conditioned(A, b, oblique(0.05), {}, {}, 5);
        OptimalScalingOptions mn;
        mn.update = UpdateChoice::MinimalNorm;
        const auto N = solve_optimally_conditioned(A, b, oblique(0.05), mn, {}, 5);
        const double cO = condition_number(update_matrix(A, O.V, O.H.G)), nO = projector_norm(O.H);
        check(cO < 1 + 1e-6 && nO > 10, "oblique update: cond(B) = 1 but ||H|| = " + num(nO));
        check(std::fabs(projector_norm(N.H) - 1) < 1e-12, "minimal-norm update: ||H|| = 1");
        const auto Hu = solve_optimally_conditioned(A, b, params::huang(), {}, {}, 5);
        check(max_abs_diff(N.x, Hu.x) < 1e-12, "... and the iterates are those of Huang");
    }
    // ---- (6) rounding errors: oblique method, cond(A) = 1e6 --------------------------------------------
    {
        const std::size_t n = 60;
        Matrix D(n, n);
        for (std::size_t i = 0; i < n; ++i) D(i, i) = std::pow(1e6, -double(i) / double(n - 1));
        const Matrix A = matmul(matmul(orthogonal(n, 12), D), orthogonal(n, 13));
        const Vector xs = random_vector(n, 14), b = matvec(A, xs);
        Options rep;
        rep.reprojections = 1;
        rep.dep_tol = auto_tol;
        rep.res_tol = 1e9;                    // here we measure the error, not the compatibility
        OptimalScalingOptions opt, old;
        opt.dep_tol = old.dep_tol = auto_tol;
        opt.res_tol = old.res_tol = 1e9;
        old.original_violation = true;
        const double e0 = max_abs_diff(solve_generic(A, b, oblique(0.9), rep).x, xs);
        const double e1 = max_abs_diff(solve_optimally_conditioned(A, b, oblique(0.9), opt).x, xs);
        const double e2 = max_abs_diff(solve_optimally_conditioned(A, b, oblique(0.9), old).x, xs);
        check(e1 < 1e-2 * e0, "oblique method: error " + num(e0) + " with reprojection, " + num(e1) + " optimally conditioned");
        check(e1 < 1e-2 * e2, "... and " + num(e2) + " with the step length of the original equation");
        const double h0 = max_abs_diff(solve_generic(A, b, params::huang(), rep).x, xs);
        const double h1 = max_abs_diff(solve_optimally_conditioned(A, b, params::huang(), opt).x, xs);
        check(h1 < 10 * h0 && h0 < 10 * h1, "Huang: no real difference from reprojection (" + num(h0) + ", " + num(h1) + ")");
    }
    // ---- (7) wrong input ---------------------------------------------------------------------------------
    {
        const Matrix A = well_conditioned(4, 15);
        auto throws = [](auto f) { try { f(); } catch (const std::invalid_argument&) { return true; } return false; };
        OptimalScalingOptions zero;
        zero.passes = 0;
        check(throws([&] { solve_optimally_conditioned(A, Vector(3), params::huang()); }), "wrong size of b");
        check(throws([&] { solve_optimally_conditioned(A, Vector(4), params::weighted_huang(Matrix::identity(4))); }), "H_1 is not accepted");
        check(throws([&] { solve_optimally_conditioned(A, Vector(4), params::huang(), zero); }), "passes = 0");
        check(throws([&] { bordered_condition_bound(1, 2, 1, 1.0); }), "bound: matrix not positive definite");
    }
    return finish();
}
