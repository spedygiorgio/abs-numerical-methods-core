// test_conjugate_type.cpp - chapter 8 of the ABS book (Abaffy, Spedicato 1989).
//
//   1. each short recurrence of conjugate_type.hpp gives the same iterates as the scaled ABS method that the book associates to it,
//      run by the generic engine;
//   2. the theorems of the chapter, on the methods of this file and on those that the library already had;
//   3. behaviour on larger, sparse and ill-conditioned problems, breakdowns, wrong arguments.
#include "testing.hpp"
using namespace absla;
using namespace testing;

namespace {
Matrix symmetric_part(const Matrix& A, double sign = 1.0) {      // (A + sign A^T) / 2
    Matrix S(A.rows, A.cols);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j) S(i, j) = 0.5 * (A(i, j) + sign * A(j, i));
    return S;
}
// U diag(d) U^T with U orthogonal.
Matrix with_eigenvalues(const Vector& d, unsigned seed) {
    const std::size_t n = d.size();
    const Matrix U = MgsFactorization(random_matrix(n, n, seed)).Q;
    Matrix A(n, n);
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j <= i; ++j) A(i, j) += U(i, k) * d[k] * U(j, k);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) A(j, i) = A(i, j);
    return A;
}
// Eigenvalues of both signs, moduli from 1/cond to 1.
Vector indefinite_spectrum(std::size_t n, double cond) {
    Vector d(n);
    for (std::size_t k = 0; k < n; ++k) d[k] = (k % 2 ? -1.0 : 1.0) * std::pow(cond, -double(k) / double(n - 1));
    return d;
}
Matrix columns(const std::vector<Vector>& L) {
    Matrix M(L[0].size(), L.size());
    for (std::size_t j = 0; j < L.size(); ++j)
        for (std::size_t i = 0; i < M.rows; ++i) M(i, j) = L[j][i];
    return M;
}
// V^T M W with the columns of V and W scaled to length 1.
Matrix gram(const std::vector<Vector>& V, const Matrix& M, const std::vector<Vector>& W) {
    Matrix G(V.size(), W.size());
    for (std::size_t j = 0; j < W.size(); ++j) {
        const Vector Mw = matvec(M, W[j]);
        for (std::size_t i = 0; i < V.size(); ++i) G(i, j) = dot(V[i], Mw) / (norm(V[i]) * norm(W[j]));
    }
    return G;
}
// Largest element of G on the diagonals j - i < lower or j - i > upper.
double outside(const Matrix& G, int lower, int upper) {
    double w = 0;
    for (std::size_t i = 0; i < G.rows; ++i)
        for (std::size_t j = 0; j < G.cols; ++j) {
            const int k = int(j) - int(i);
            if (k < lower || k > upper) w = std::max(w, std::fabs(G(i, j)));
        }
    return w;
}
double max_abs(const Matrix& G) { return outside(G, 1, 0); }
Vector minus(Vector a, const Vector& b) {
    for (std::size_t i = 0; i < a.size(); ++i) a[i] -= b[i];
    return a;
}
// Largest difference between the iterates 1..k of a recurrence and those of the engine.
template <class Recurrence>
double iterates_differ(const Matrix& A, const Vector& b, const Parameters& P, std::size_t k, Recurrence run) {
    double w = 0;
    for (std::size_t i = 1; i <= k; ++i) {
        IterativeOptions o;
        o.tol = 0, o.max_iter = i;
        std::vector<Vector> xs;                                   // the iterates, not the best point
        o.observer = [&](std::size_t, const Vector& x, const Vector&) { xs.push_back(x); };
        run(o);
        const GenericResult g = solve_generic(A, b, P, {}, {}, i);
        w = std::max(w, xs.size() == i ? max_abs_diff(xs.back(), g.x) : 1e300);
    }
    return w;
}
// The scaled ABS method with prescribed scaling vectors v_i and z_i = w_i.
Parameters prescribed(std::vector<Vector> V, std::vector<Vector> Z) {
    Parameters P;
    P.v = [V](const State& st) { return V.at(st.i); };
    P.z = [Z](const State& st) { return Z.at(st.i); };
    return P;
}
}  // namespace

int main() {
    const std::size_t n = 12;
    const Matrix I = Matrix::identity(n);
    const Matrix K = symmetric_part(random_matrix(n, n, 1));      // symmetric indefinite
    const Matrix S = spd_matrix(n, 2);                            // symmetric positive definite
    const Matrix N = well_conditioned(n, 3);                      // nonsymmetric, positive definite symmetric part
    const Vector b = random_vector(n, 4);

    // ---- Fridman: algorithm 11 = scaled Huang with v_1 = r_1, v_i = p_{i-1} (theorem 8.5) --------------------------------
    {
        for (FridmanForm form : {FridmanForm::Original, FridmanForm::Stabilised}) {
            const double w = iterates_differ(K, b, params::fridman(), 8, [&](IterativeOptions o) { return fridman(K, b, o, form); });
            check(w < 1e-9, std::string("theorem 8.5: Fridman, ") + (form == FridmanForm::Original ? "original" : "stabilised") + ", = scaled Huang, steps 1..8 (" + num(w) + ")");
        }
        Options twice;
        twice.reprojections = 1;
        const GenericResult g = solve_generic(K, b, params::fridman(), twice);
        check(g.rank == n && residual_norm(K, g.x, b) < 1e-10, "Fridman as an ABS method solves an indefinite system in n steps");
        check(outside(gram(g.P, I, g.P), 0, 0) < 1e-12, "corollary 8.1: orthogonal directions");
        check(outside(gram(g.P, K, g.P), -1, 1) < 1e-9, "(8.14): P^T A P is tridiagonal");
        // The error never increases, and x_i is the best point of x_1 + span(p_1, ..., p_i).
        const Vector xs = ref::lu_solve(K, b);
        IterativeOptions o;
        o.tol = 1e-12;
        double before = norm(xs);
        bool monotone = true;
        o.observer = [&](std::size_t, const Vector& x, const Vector&) {
            const double e = norm(minus(x, xs));
            monotone = monotone && e <= before * (1 + 1e-12) + 1e-12;
            before = e;
        };
        const IterativeResult f = fridman(K, b, o);
        check(f.converged && f.iterations <= n + 1 && monotone, "Fridman: the error decreases at every step, " + std::to_string(f.iterations) + " steps");
        check(f.matvecs == f.iterations + 1, "Fridman: one product for each step, and one at the start");
        // Few distinct eigenvalues: as many steps.
        Vector d(n);
        for (std::size_t i = 0; i < n; ++i) d[i] = i % 3 == 0 ? 1.0 : i % 3 == 1 ? -2.0 : 0.5;
        const Matrix D = with_eigenvalues(d, 5);
        o.observer = nullptr;
        const IterativeResult f3 = fridman(D, b, o);
        check(f3.converged && f3.iterations == 3, "Fridman: 3 distinct eigenvalues, " + std::to_string(f3.iterations) + " steps");
    }
    // Formula (8.15) as printed moves along q_i (in the book p_i); the right direction is A q_i.
    {
        const Vector q = random_vector(n, 6), Aq = matvec(K, q), xs = ref::lu_solve(K, b);
        const Vector r = matvec(K, minus(Vector(n, 0.0), xs));    // residual at x = 0
        const double alpha = dot(r, q) / dot(Aq, Aq);
        const auto moved = [&](const Vector& p) {
            Vector e = xs;                                        // -(error) at x = 0 is x*; error after the step
            for (std::size_t i = 0; i < n; ++i) e[i] += alpha * p[i];
            return e;
        };
        check(std::fabs(dot(moved(Aq), Aq)) < 1e-12 && std::fabs(dot(moved(q), q)) > 1e-3, "misprint in (8.15): the direction of STOD is A p_i, not p_i");
    }

    // ---- Lanczos: algorithm 13 (theorem 8.9), same points as Hestenes-Stiefel --------------------------------------------
    {
        auto last = std::make_shared<Vector>();
        Parameters P;
        P.v_depends_on_p = true;
        P.on_start = [last] { last->clear(); };
        P.z = [last](const State& st) { return last->empty() ? st.r : matvec(st.A, *last); };
        P.v = [last](const State& st) { *last = st.p; return st.p; };
        // w_i = z_i must be evaluated before `last` changes: this is what the engine does, as z is stored.
        const double w = iterates_differ(S, b, P, 8, [&](IterativeOptions o) { return lanczos_cg(S, b, o); });
        check(w < 1e-9, "theorem 8.9: Lanczos = ABS with v_i = p_i, z_i = A p_{i-1} (" + num(w) + ")");
        const double w2 = iterates_differ(S, b, params::hestenes_stiefel(), 8, [&](IterativeOptions o) { return lanczos_cg(S, b, o); });
        check(w2 < 1e-9, "Lanczos = Hestenes-Stiefel (" + num(w2) + ")");
        // (8.30) divides the last term by p_i^T A p_i; the proof, (8.42), by p_{i-1}^T A p_{i-1}: conjugacy to p_1 decides.
        const Vector p1 = b, a1 = matvec(S, p1);
        Vector p2 = a1;
        detail_krylov::axpy(-dot(a1, a1) / dot(p1, a1), p1, p2);
        const Vector a2 = matvec(S, p2);
        Vector p3 = a2;
        detail_krylov::axpy(-dot(a2, a2) / dot(p2, a2), p2, p3);
        Vector printed = p3;
        detail_krylov::axpy(-dot(a1, a2) / dot(p1, a1), p1, p3);
        detail_krylov::axpy(-dot(a1, a2) / dot(p2, a2), p1, printed);
        check(std::fabs(dot(p3, a1)) < 1e-10 * norm(p3) * norm(a1) && std::fabs(dot(printed, a1)) > 1e-3 * norm(printed) * norm(a1),
              "misprint in (8.30): the last divisor is p_{i-1}^T A p_{i-1}");
        check(lanczos_cg(K, b).indefinite, "Lanczos tells that the matrix is indefinite");
    }

    // ---- subclass S2, conjugate directions ---------------------------------------------------------------------------------
    {
        const GenericResult ch = solve_generic(S, b, params::abs_cholesky()), lu = solve_generic(S, b, params::implicit_lu());
        double wp = 0;
        for (std::size_t i = 0; i < n; ++i) wp = std::max(wp, max_abs_diff(ch.P[i], lu.P[i]));
        check(wp < 1e-11 && max_abs_diff(ch.x, lu.x) < 1e-10, "theorem 8.7: ABS Cholesky and implicit LU give the same directions (" + num(wp) + ")");
        const GenericResult hs = solve_generic(S, b, params::hestenes_stiefel(), {}, {}, 9);
        check(outside(gram(hs.P, S, hs.P), 0, 0) < 1e-9, "theorem 8.6: A-conjugate directions");
        check(outside(gram(hs.P, matmul(S, S), hs.P), -1, 1) < 1e-8, "theorem 8.10: P^T A^2 P is tridiagonal for Hestenes-Stiefel");
    }

    // ---- subclass S3, orthogonally scaled ------------------------------------------------------------------------------------
    {
        const GenericResult q = solve_generic(N, b, params::implicit_qr());
        check(outside(gram(q.V, I, q.V), 0, 0) < 1e-12, "theorem 8.15: orthogonal scaling vectors");
        Matrix X(n, n);                                           // sum p_j v_j^T / v_j^T v_j
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) X(i, j) += q.P[k][i] * q.V[k][j] / dot(q.V[k], q.V[k]);
        Matrix E = matmul(N, X);
        for (std::size_t i = 0; i < n; ++i) E(i, i) -= 1.0;
        check(max_abs(E) < 1e-12, "theorem 8.16: the inverse is the sum of p_j v_j^T / v_j^T v_j");
        check(outside(columns(q.P), 0, int(n)) < 1e-13, "theorem 8.18: P is upper triangular, A = Q R");
        // theorem 8.12 and formula (8.55), on a method outside S3 and on one inside.
        Vector x(n, 0.0), r = b;
        double w = 0;
        for (double& t : r) t = -t;
        for (std::size_t k = 0; k < n; ++k) {
            const double before = dot(r, r), rv = dot(r, q.V[k]);
            detail_krylov::axpy(-rv / dot(q.V[k], q.V[k]), q.V[k], r);
            w = std::max(w, std::fabs(before - dot(r, r) - rv * rv / dot(q.V[k], q.V[k])));
        }
        check(w < 1e-13 && norm(r) < 1e-12, "(8.50) and (8.55): decrease of the residual in S3");
    }

    // ---- subclass S4, optimally stable ---------------------------------------------------------------------------------------
    {
        const GenericResult os = solve_optimally_stable(N, b, params::craig());
        check(outside(gram(os.P, I, os.P), 0, 0) < 1e-10, "theorem 8.22: orthogonal directions, V^T A A^T V diagonal");
        Matrix X(n, n);
        for (std::size_t k = 0; k < os.P.size(); ++k)
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) X(i, j) += os.P[k][i] * os.V[k][j] / dot(os.P[k], os.P[k]);
        Matrix E = matmul(N, X);
        for (std::size_t i = 0; i < n; ++i) E(i, i) -= 1.0;
        check(max_abs(E) < 1e-9, "theorem 8.23: the inverse is the sum of p_j v_j^T / p_j^T p_j");
        // theorem 8.26: S1 with v_i = u_i and S4 with t_i = u_i generate the same points, for any u_i.
        const Matrix U = random_matrix(n, n, 7);
        const auto row = [U](const State& st) { return Vector(U.row(st.i), U.row(st.i) + st.b.size()); };
        OptimallyStableParameters O;
        O.t = row;
        double w = 0;
        for (std::size_t k = 1; k <= n; ++k)
            w = std::max(w, max_abs_diff(solve_generic(N, b, params::scaled_huang(row), {}, {}, k).x, solve_optimally_stable(N, b, O, {}, k).x));
        check(w < 1e-9, "theorem 8.26: S1 and S4 generate the same points (" + num(w) + ")");
        // theorem 8.28: orthogonal residuals, and the closed form (8.100) of the directions.
        std::vector<Vector> R(1, b);
        IterativeOptions o;
        o.tol = 0, o.max_iter = 6;
        o.observer = [&](std::size_t, const Vector&, const Vector& r) { R.push_back(r); };
        craig(N, b, o);
        check(outside(gram(R, I, R), 0, 0) < 1e-9, "theorem 8.28: orthogonal residuals");
        Vector p = matTvec(N, R[0]), sum = R[0];
        double plus = 0, printed = 0;
        for (double& t : sum) t /= dot(R[0], R[0]);
        for (std::size_t i = 1; i <= 5; ++i) {
            const double rr = dot(R[i], R[i]), beta = rr / dot(R[i - 1], R[i - 1]);
            const Vector ATr = matTvec(N, R[i]);
            for (std::size_t j = 0; j < n; ++j) p[j] = ATr[j] + beta * p[j];                    // (8.97)
            Vector a = R[i], c = R[i];
            detail_krylov::axpy(rr, sum, a);
            detail_krylov::axpy(-rr, sum, c);
            plus = std::max(plus, max_abs_diff(matTvec(N, a), p) / norm(p));
            printed = std::max(printed, max_abs_diff(matTvec(N, c), p) / norm(p));
            detail_krylov::axpy(1.0 / rr, R[i], sum);
        }
        check(plus < 1e-9 && printed > 1e-2, "misprint in (8.100): the sum has the sign plus");
    }

    // ---- subclass S5, Voyevodin (theorem 8.29) ----------------------------------------------------------------------------------
    {
        const Matrix M = symmetric_part(N), NT = transpose(N), NNT = matmul(N, NT);
        const Matrix Mi = [&] {
            Matrix X(n, n);
            for (std::size_t j = 0; j < n; ++j) {
                const Vector c = ref::lu_solve(M, unit(n, j));
                for (std::size_t i = 0; i < n; ++i) X(i, j) = c[i];
            }
            return symmetric_part(X);
        }();
        const Matrix SPD = spd_matrix(n, 8);                      // M^-1 of a preconditioner for S
        struct Case { const char* name; const Matrix &A, &B, &C; double a, c; };
        for (const Case& t : {Case{"B = C = I", S, I, I, 0, 1}, Case{"B = A^T, C = I (Craig)", N, NT, I, 0, 1},
                              Case{"B = A^T, C = A A^T", N, NT, NNT, 0, 1}, Case{"B = C = M^-1, A symmetric", S, SPD, SPD, 0, 1},
                              Case{"B = C = M^-1, complete Hermitian", N, Mi, Mi, 2, -1}}) {
            // condition (8.102) multiplied by C on the right
            const Matrix CAB = matmul(t.C, matmul(t.A, t.B));
            const Matrix right = matmul(matmul(transpose(t.B), transpose(t.A)), t.C);
            double w = 0;
            for (std::size_t i = 0; i < n * n; ++i) w = std::max(w, std::fabs(CAB.data[i] - t.a * t.C.data[i] - t.c * right.data[i]));
            check(w < 1e-9 * max_abs(CAB), std::string("(8.102), ") + t.name);
            const auto apply = [&](const Vector& r) { return std::make_pair(matvec(t.B, r), matvec(t.C, r)); };
            Parameters P;                                         // (8.114), (8.115)
            P.v_depends_on_p = true;
            P.z = [&](const State& st) { return matvec(t.B, st.r); };
            P.v = [&](const State& st) { return matTvec(t.C, ref::lu_solve(t.B, st.p)); };
            w = iterates_differ(t.A, b, P, 7, [&](IterativeOptions o) { return voyevodin(t.A, b, apply, t.c, o); });
            check(w < 1e-8, std::string("theorem 8.29, ") + t.name + " (" + num(w) + ")");
            IterativeOptions o;
            o.tol = 1e-11;
            const IterativeResult r = voyevodin(t.A, b, apply, t.c, o);
            check(r.converged && residual_norm(t.A, r.x, b) < 1e-10 * norm(b) && r.matvecs == r.iterations,
                  std::string("  converges, one product for each step: ") + std::to_string(r.iterations));
        }
        // (8.105) as printed, s_{i+1} = r_{i+1} + beta_i A B s_i, against s_{i+1} = r_{i+1} + beta_i s_i: conjugacy decides.
        const Vector r1 = b, As = matvec(S, r1);
        Vector r2 = r1;
        detail_krylov::axpy(-dot(r1, r1) / dot(r1, As), As, r2);
        const double beta = -dot(r1, matvec(S, r2)) / dot(r1, As);
        Vector good = r2, printed = r2;
        detail_krylov::axpy(beta, r1, good);
        detail_krylov::axpy(beta, As, printed);
        check(std::fabs(dot(As, good)) < 1e-10 * norm(As) && std::fabs(dot(As, printed)) > 1e-3 * norm(As) * norm(printed),
              "misprint in (8.105): beta_i multiplies s_i, not A B s_i");
        const IterativeResult e = voyevodin(K, b, [](const Vector& r) { return std::make_pair(r, r); }, 1.0);
        check(e.indefinite && !e.converged, "Voyevodin tells that C A B is not positive definite");
    }

    // ---- subclass S6, Hegedues-Bodocs (theorem 8.30) ------------------------------------------------------------------------------
    {
        const Vector start = random_vector(n, 9);
        const std::size_t k = 8;
        // The vectors of both recursions, written again from (8.135)-(8.142) with C = K = I.
        for (bool lanczos : {true, false}) {
            std::vector<Vector> Sv, Qv, V, U;
            Vector r = b;
            for (double& t : r) t = -t;
            Vector s = lanczos ? start : r, q = lanczos ? r : start, v = s, u = q;
            for (std::size_t i = 0; i < k; ++i) {
                Sv.push_back(s), Qv.push_back(q), V.push_back(v), U.push_back(u);
                const Vector Au = matvec(N, u), ATv = matTvec(N, v);
                const double d = dot(v, Au), ss = lanczos ? dot(s, q) : dot(s, s), qq = lanczos ? ss : dot(q, q);
                detail_krylov::axpy(-ss / d, lanczos ? ATv : Au, s);
                detail_krylov::axpy(-qq / d, lanczos ? Au : ATv, q);
                const double fs = (lanczos ? dot(s, q) : dot(s, s)) / ss, fq = lanczos ? fs : dot(q, q) / qq;
                for (std::size_t j = 0; j < n; ++j) v[j] = s[j] + fs * v[j], u[j] = q[j] + fq * u[j];
            }
            const std::string name = lanczos ? "Lanczos type" : "Hestenes-Stiefel type";
            check(outside(gram(V, N, U), 0, 0) < 1e-9, "(8.123), " + name + ": v_i^T A u_j = 0");
            check(outside(lanczos ? gram(Sv, I, Qv) : gram(Sv, I, Sv), 0, 0) < 1e-9 && (lanczos || outside(gram(Qv, I, Qv), 0, 0) < 1e-9),
                  "  basis vectors " + std::string(lanczos ? "biorthogonal" : "orthogonal, both sequences"));
            check(outside(gram(Sv, N, Qv), -1, 1) < 1e-9, "  (8.143): S^T A Q is tridiagonal");
            const double w = iterates_differ(N, b, prescribed(V, U), k, [&](IterativeOptions o) {
                return lanczos ? bicg(N, b, o, start) : hb_tridiagonal(N, b, o, start); });
            check(w < 1e-9, "theorem 8.30, " + name + " (" + num(w) + ")");
            const GenericResult g = solve_generic(N, b, prescribed(V, U), {}, {}, k);
            double wp = 0;
            for (std::size_t i = 0; i < k; ++i) wp = std::max(wp, max_abs_diff(g.P[i], U[i]) / norm(U[i]));
            check(wp < 1e-9, "  remark 8.13: H_i^T z_i = z_i");
        }
        IterativeOptions o;
        o.tol = 1e-10;
        for (const IterativeResult& r : {bicg(N, b, o), hb_tridiagonal(N, b, o)})
            check(r.converged && residual_norm(N, r.x, b) < 1e-9 && r.iterations <= n + 1, r.method + ": " + std::to_string(r.iterations) + " steps");
        // A symmetric and s_1 = q_1: Hestenes-Stiefel.
        for (bool lanczos : {true, false}) {
            const double w = iterates_differ(S, b, params::hestenes_stiefel(), 7, [&](IterativeOptions p) { return lanczos ? bicg(S, b, p) : hb_tridiagonal(S, b, p); });
            check(w < 1e-9, "Hegedues-Bodocs on a symmetric matrix = Hestenes-Stiefel (" + num(w) + ")");
        }
        // A rotation of 90 degrees: v^T A v = 0, breakdown at once.
        Matrix J(2, 2);
        J(0, 1) = 1, J(1, 0) = -1;
        const IterativeResult r = bicg(J, Vector{1.0, 0.0});
        check(!r.converged && !r.message.empty() && r.iterations == 0, "BiCG reports the breakdown (" + r.message + ")");
    }

    // ---- subclasses S7 and S8 --------------------------------------------------------------------------------------------------------
    {
        const Matrix B = spd_matrix(n, 10);
        const std::size_t k = 8;
        const GenericResult g = solve_generic(N, b, params::b_conjugate_residuals(B), {}, {}, k);
        std::vector<Vector> R;
        for (const Vector& v : g.V) R.push_back(ref::lu_solve(B, v));
        check(outside(gram(R, B, R), 0, 0) < 1e-8, "theorem 8.31: B-conjugate residuals");
        check(outside(gram(g.V, N, g.P), -1, 0) < 1e-8, "theorem 8.32: V^T A P is lower bidiagonal");
        const double w = iterates_differ(N, b, params::b_conjugate_residuals(I), 8, [&](IterativeOptions o) { return craig(N, b, o); });
        check(w < 1e-8, "B = I gives the points of Craig (" + num(w) + ")");
        const std::size_t m = 7;
        const Matrix A = random_matrix(m, m, 11);
        Options twice;
        twice.reprojections = 1;
        const GenericResult h = solve_generic(A, random_vector(m, 12), params::krylov_sequence(random_vector(m, 13)), twice);
        check(h.rank == m && outside(gram(h.P, Matrix::identity(m), h.P), 0, 0) < 1e-12, "S8: orthogonal directions");
        check(outside(gram(h.P, A, h.P), -int(m), 1) < 1e-9, "theorem 8.33: P^-1 A P is lower Hessenberg");
    }

    // ---- larger problems ----------------------------------------------------------------------------------------------------------------
    {
        const std::size_t N1 = 100;
        const Matrix A = with_eigenvalues(indefinite_spectrum(N1, 1e2), 21);
        const Vector xs = random_vector(N1, 22), c = matvec(A, xs);
        IterativeOptions o;
        o.tol = 1e-10, o.max_iter = 1000;
        const IterativeResult st = fridman(A, c, o), od = fridman(A, c, o, FridmanForm::Original);
        check(st.converged && max_abs_diff(st.x, xs) < 1e-7, "indefinite, cond 1e2: Fridman stabilised, " + std::to_string(st.iterations) + " steps");
        check(!od.converged, "  the original form does not converge (" + num(*std::min_element(od.history.begin(), od.history.end())) + ")");
        IterativeOptions full = o;
        full.reorthogonalize = true;
        full.tol = 1e-13;
        const IterativeResult r = fridman(A, c, full), ro = fridman(A, c, full, FridmanForm::Original);
        check(r.converged && r.iterations <= N1 + 1 && max_abs_diff(r.x, xs) < 1e-10, "  re-orthogonalised: " + std::to_string(r.iterations) + " steps");
        check(max_abs_diff(ro.x, xs) > 10 * max_abs_diff(r.x, xs), "  re-orthogonalised, original step: orthogonal directions are not enough (error " +
              num(max_abs_diff(ro.x, xs)) + " instead of " + num(max_abs_diff(r.x, xs)) + ")");
        full.reorth_vectors = 5;
        check(fridman(A, c, full).memory_doubles <= 17 * N1, "  limited re-orthogonalisation: bounded memory");
        // Asked for more accuracy than possible, the iteration must settle and not grow.  With the recurrence of Freund (form STOD),
        // used at first, the residual came down to 1.5e-11 and then grew up to overflow in 245 steps.
        SparseMatrix P = problems::poisson2d(30);
        for (std::size_t i = 0; i < P.rows; ++i)
            for (std::size_t q = P.row_ptr[i]; q < P.row_ptr[i + 1]; ++q) if (P.col[q] == i) P.val[q] -= 0.05;
        const Vector ps = random_vector(P.rows, 3);
        IterativeOptions beyond;
        beyond.tol = 1e-300, beyond.max_iter = 2000;
        const IterativeResult far = fridman(P, matvec(P, ps), beyond);
        check(!far.converged && far.history.back() < 1e-13 && max_abs_diff(far.x, ps) < 1e-11,
              "Fridman continued past the attainable accuracy: no growth (residual " + num(far.history.back()) + ")");
        // Singular but compatible system: the minimum-norm solution.  b in the null space: no solution.
        Vector d = indefinite_spectrum(20, 10);
        d[4] = d[9] = 0.0;
        const Matrix Z = with_eigenvalues(d, 23);
        const Vector zmin = matvec(Z, random_vector(20, 24)), bz = matvec(Z, zmin);
        const IterativeResult z = fridman(Z, bz, o);
        check(z.converged && max_abs_diff(z.x, zmin) < 1e-7, "singular compatible system: minimum-norm solution");
        check(!fridman(Z, random_vector(20, 25), o).converged, "singular incompatible system: no false convergence");
        Matrix zero(3, 3);
        const IterativeResult none = fridman(zero, Vector{1, 2, 3});
        check(!none.converged && norm(none.x) == 0.0, "zero matrix: reported");
        check(fridman(A, Vector(N1, 0.0)).converged, "b = 0");
    }
    {
        // Sparse, preconditioned by an incomplete Cholesky factorization.
        const SparseMatrix P = problems::poisson2d(40);
        const Vector c = random_vector(P.rows, 31);
        const IncompleteCholesky L = incomplete_cholesky(P);
        const auto solve_M = [&](Vector r) { L.solve_L(r.data()); L.solve_LT(r.data()); return r; };
        IterativeOptions o;
        o.tol = 1e-10;
        const IterativeResult plain = cg(P, c, o), pre = preconditioned_cg(P, c, solve_M, o), lz = lanczos_cg(P, c, o);
        check(pre.converged && 2 * pre.iterations < plain.iterations, "Poisson 1600, preconditioned CG: " + std::to_string(pre.iterations) + " steps instead of " + std::to_string(plain.iterations));
        check(lz.converged && max_abs_diff(lz.x, pre.x) < 1e-6, "  Lanczos: " + std::to_string(lz.iterations) + " steps");
        // I + N, N antisymmetric: complete Hermitian decomposition with M = I.
        std::vector<std::tuple<std::size_t, std::size_t, double>> t;
        const std::size_t m = 500;
        for (std::size_t i = 0; i < m; ++i) {
            t.emplace_back(i, i, 1.0);
            if (i + 1 < m) t.emplace_back(i, i + 1, 0.8), t.emplace_back(i + 1, i, -0.8);
            if (i + 7 < m) t.emplace_back(i, i + 7, -0.5), t.emplace_back(i + 7, i, 0.5);
        }
        const SparseMatrix Q = SparseMatrix::from_triplets(m, m, t);
        const Vector e = random_vector(m, 32);
        const IterativeResult h = complete_hermitian_cg(Q, e, [](const Vector& r) { return r; }, o), bi = bicg(Q, e, o);
        check(h.converged && bi.converged && max_abs_diff(h.x, bi.x) < 1e-8 && h.matvecs < bi.matvecs,
              "I + N: complete Hermitian " + std::to_string(h.matvecs) + " products, BiCG " + std::to_string(bi.matvecs));
        const SparseMatrix C = problems::convection_diffusion2d(20, 0.5);
        const Vector f = random_vector(C.rows, 33);
        for (const IterativeResult& r : {bicg(C, f, o), hb_tridiagonal(C, f, o)})
            std::printf("      convection-diffusion 400, %s: %zu steps, converged %d\n", r.method.c_str(), r.iterations, int(r.converged));
        check(bicg(C, f, o).converged, "convection-diffusion: BiCG converges");
    }
    // ---- wrong arguments --------------------------------------------------------------------------------------------------------------------
    {
        const Matrix R = random_matrix(3, 4, 41);
        int caught = 0;
        const auto refuses = [&](auto f) { try { f(); } catch (const std::invalid_argument&) { ++caught; } };
        refuses([&] { fridman(R, Vector(3, 1.0)); });
        refuses([&] { bicg(R, Vector(3, 1.0)); });
        refuses([&] { lanczos_cg(S, Vector(3, 1.0)); });
        refuses([&] { hb_tridiagonal(S, b, {}, Vector(2, 1.0)); });
        check(caught == 4, "wrong sizes are refused");
    }
    return finish();
}
