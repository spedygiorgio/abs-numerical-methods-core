// test_krylov.cpp - classical Krylov solvers and their ABS forms (krylov.hpp).
//
// What is checked:
//   1. the ABS forms reproduce, step by step, the dense ABS engine (solve_generic with the
//      same parameters) AND the classical method: CG = ABS-CG, GMRES = ABS-GMRES,
//      LSQR = ABS-LSQR (equal iterates after k steps, exact-arithmetic theory);
//   2. every solver converges on sparse model problems (Poisson, convection-diffusion,
//      sparse least squares), also in restarted form;
//   3. the CSR sparse matrix type: products, symmetry test, Matrix Market round trip.
#include <cstdio>

#include "absla/krylov.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

// true residual ||A x - b|| / ||b||
template <class Op>
double relres(const Op& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return norm(r) / norm(b);
}

int main() {
    // ---- 1. step-by-step equivalences -------------------------------------------------------
    {
        const std::size_t n = 30, k = 6;
        IterativeOptions o;
        o.tol = 0.0;            // never stop early: compare the iterates after exactly k steps
        o.max_iter = k;

        const Matrix S = spd_matrix(n, 11);
        const Vector b = random_vector(n, 12);
        const GenericResult g = solve_generic(S, b, params::hestenes_stiefel(), {}, {}, k);
        const IterativeResult a = abs_cg(S, b, o), c = cg(S, b, o);
        check(max_abs_diff(a.x, g.x) < 1e-10, "ABS-CG (operator form) = dense ABS Hestenes-Stiefel after 6 steps (" + num(max_abs_diff(a.x, g.x)) + ")");
        check(max_abs_diff(a.x, c.x) < 1e-8, "ABS-CG = classical CG after 6 steps (" + num(max_abs_diff(a.x, c.x)) + ")");

        const Matrix N = well_conditioned(n, 13);
        const GenericResult gg = solve_generic(N, b, params::gmres(), {}, {}, k);
        const IterativeResult ag = abs_gmres(N, b, o), cgm = gmres(N, b, o);
        check(max_abs_diff(ag.x, gg.x) < 1e-10, "ABS-GMRES (operator form) = dense ABS GMRES after 6 steps (" + num(max_abs_diff(ag.x, gg.x)) + ")");
        check(max_abs_diff(ag.x, cgm.x) < 1e-8, "ABS-GMRES = classical GMRES after 6 steps (" + num(max_abs_diff(ag.x, cgm.x)) + ")");

        const Matrix L = random_matrix(50, 20, 14);
        const Vector bl = random_vector(50, 15);
        const IterativeResult al = abs_lsqr(L, bl, o), cl = lsqr(L, bl, o);
        check(max_abs_diff(al.x, cl.x) < 1e-8, "ABS-LSQR = LSQR after 6 steps (" + num(max_abs_diff(al.x, cl.x)) + ")");
        IterativeOptions full;
        full.tol = 1e-12;
        const Vector xls = ref::qr_least_squares(L, bl);
        const IterativeResult al2 = abs_lsqr(L, bl, full), cl2 = lsqr(L, bl, full);
        check(al2.converged && max_abs_diff(al2.x, xls) < 1e-9, "ABS-LSQR converges to the least-squares solution (" + num(max_abs_diff(al2.x, xls)) + ")");
        check(cl2.converged && max_abs_diff(cl2.x, xls) < 1e-9, "LSQR converges to the least-squares solution (" + num(max_abs_diff(cl2.x, xls)) + ")");
        check(al2.iterations <= 20, "ABS-LSQR terminates within n = 20 steps (" + std::to_string(al2.iterations) + ")");
    }

    // ---- 2. sparse model problems ------------------------------------------------------------
    {
        const SparseMatrix P = problems::poisson2d(20);          // n = 400
        check(P.is_symmetric(), "Poisson 2D matrix is symmetric");
        const Vector b = random_vector(P.rows, 21);
        IterativeOptions o;
        o.tol = 1e-10;
        for (const IterativeResult& R : {cg(P, b, o), abs_cg(P, b, o), gmres(P, b, o), abs_gmres(P, b, o)})
            check(R.converged && relres(P, R.x, b) < 1e-9,
                  "Poisson 400: " + R.method + " converges in " + std::to_string(R.iterations) + " its, true relres " + num(relres(P, R.x, b)));
        IterativeOptions rs = o;
        rs.restart = 20;
        rs.max_iter = 5000;
        for (const IterativeResult& R : {abs_cg(P, b, rs), gmres(P, b, rs), abs_gmres(P, b, rs)})
            check(R.converged && relres(P, R.x, b) < 1e-9,
                  "Poisson 400: restarted " + R.method + " converges in " + std::to_string(R.iterations) + " its");
        // truncated ABS (sliding window): window 1 already gives the CG iterates on an SPD matrix
        IterativeOptions w1 = o;
        w1.window = 1;
        const IterativeResult cgc = cg(P, b, o), aw1 = abs_cg(P, b, w1);
        check(aw1.converged && aw1.iterations == cgc.iterations,
              "ABS-CG with a window of ONE correction behaves like CG (" + std::to_string(aw1.iterations) + " vs " + std::to_string(cgc.iterations) + " its)");
        IterativeOptions ro = o;
        ro.reorthogonalize = true;
        const IterativeResult cro = cg(P, b, ro);
        check(cro.converged && relres(P, cro.x, b) < 1e-9, "CG with full reorthogonalisation converges in " + std::to_string(cro.iterations) + " its");
        const IterativeResult cr1 = abs_gmres(P, b, w1);
        check(cr1.converged, "ABS-GMRES window 1 on a symmetric matrix (conjugate residual) converges in " + std::to_string(cr1.iterations) + " its");
        // memory: full ABS-CG stores 2 vectors per step, restarted at most 2*20
        const IterativeResult full = abs_cg(P, b, o), restarted = abs_cg(P, b, rs);
        check(restarted.memory_doubles <= (2 * 20 + 4) * P.rows && full.memory_doubles > restarted.memory_doubles,
              "restart caps the ABS memory (" + std::to_string(restarted.memory_doubles) + " vs " + std::to_string(full.memory_doubles) + " doubles)");

        const SparseMatrix C = problems::convection_diffusion2d(20, 0.5);
        check(!C.is_symmetric(), "convection-diffusion matrix is nonsymmetric");
        for (const IterativeResult& R : {gmres(C, b, o), abs_gmres(C, b, o), gmres(C, b, rs), abs_gmres(C, b, rs)})
            check(R.converged && relres(C, R.x, b) < 1e-9,
                  "conv-diff 400: " + R.method + " converges in " + std::to_string(R.iterations) + " its");
        // full GMRES and full ABS-GMRES minimise the same residual: same iteration count (+-1)
        const IterativeResult g1 = gmres(C, b, o), g2 = abs_gmres(C, b, o);
        check(g1.iterations + 1 >= g2.iterations && g2.iterations + 1 >= g1.iterations,
              "GMRES and ABS-GMRES need the same number of iterations (" + std::to_string(g1.iterations) + ", " + std::to_string(g2.iterations) + ")");

        // sparse least squares, m > n
        const SparseMatrix L = problems::random_sparse(600, 200, 6, 31);
        const Vector bl = random_vector(600, 32);
        const Vector xls = ref::qr_least_squares(L.to_dense(), bl);
        for (const IterativeResult& R : {lsqr(L, bl, o), abs_lsqr(L, bl, o)})
            check(R.converged && max_abs_diff(R.x, xls) < 1e-7,
                  "sparse LS 600x200: " + R.method + " reaches the LS solution in " + std::to_string(R.iterations) + " its (err " + num(max_abs_diff(R.x, xls)) + ")");
    }

    // ---- 3. the CSR type ----------------------------------------------------------------------
    {
        const SparseMatrix S = problems::random_sparse(40, 30, 4, 41);
        const Matrix D = S.to_dense();
        const Vector x = random_vector(30, 42), y = random_vector(40, 43);
        check(max_abs_diff(matvec(S, x), matvec(D, x)) < 1e-14, "sparse A x = dense A x");
        check(max_abs_diff(matTvec(S, y), matTvec(D, y)) < 1e-14, "sparse A^T y = dense A^T y");
        const std::string path = "test_roundtrip.mtx";
        write_matrix_market(S, path);
        const SparseMatrix R = read_matrix_market(path);
        std::remove(path.c_str());
        check(R.rows == S.rows && R.col == S.col && max_abs_diff(R.val, S.val) == 0.0, "Matrix Market write/read round trip");
        // duplicates are summed by from_triplets
        const SparseMatrix T = SparseMatrix::from_triplets(2, 2, {{0, 0, 1.0}, {0, 0, 2.0}, {1, 1, 5.0}});
        check(T.nnz() == 2 && T.val[0] == 3.0, "from_triplets sums duplicated entries");
    }
    // ---- limited re-orthogonalisation of CG and Craig --------------------------------------------
    {
        const std::size_t n = 60;                         // SPD with eigenvalues from 1e-6 to 1: CG needs more than n steps
        const Matrix U = MgsFactorization(random_matrix(n, n, 91)).Q;
        Matrix A(n, n);
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, k) * std::pow(1e-6, (double)k / (n - 1)) * U(j, k);
        const Vector b = matvec(A, random_vector(n, 92));
        IterativeOptions o;
        o.tol = 1e-10, o.max_iter = 2000;
        using Solver = IterativeResult (*)(const Matrix&, const Vector&, IterativeOptions);
        for (Solver solver : {static_cast<Solver>(cg<Matrix>), static_cast<Solver>(craig<Matrix>)}) {
            const IterativeResult plain = solver(A, b, o);
            IterativeOptions full = o;
            full.reorthogonalize = true;
            const IterativeResult r = solver(A, b, full);
            check(r.converged && r.iterations <= n + 2 && r.iterations < plain.iterations,
                  r.method + ": " + std::to_string(r.iterations) + " steps, without " + std::to_string(plain.iterations));
            full.reorthogonalize_directions = true;
            const IterativeResult both = solver(A, b, full);
            check(both.converged && both.iterations <= n + 2, both.method + ": " + std::to_string(both.iterations) + " steps");
            full.reorth_vectors = 5000;                   // a limit never reached changes nothing
            check(solver(A, b, full).x == both.x, both.method + ": the limit is not reached, same numbers");
            for (bool first : {false, true}) {
                full.reorth_vectors = 10, full.reorth_first = first;
                const IterativeResult w = solver(A, b, full);
                check(w.iterations <= plain.iterations && w.memory_doubles <= 3 * n + 30 * n, w.method + ": " + std::to_string(w.iterations) + " steps, bounded memory");
            }
        }
    }
    return finish();
}
