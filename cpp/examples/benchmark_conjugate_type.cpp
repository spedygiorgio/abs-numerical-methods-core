// benchmark_conjugate_type.cpp - the methods of chapter 8 of the ABS book (conjugate_type.hpp) against the usual ones.
//
//   1. symmetric indefinite, prescribed eigenvalues: Fridman (three forms), MINRES (Paige, Saunders 1975), GMRES, Craig
//   2. symmetric indefinite, large and sparse: Poisson minus a multiple of the identity
//   3. nonsymmetric: convection-diffusion
//   4. I + N with N antisymmetric: the method of complete Hermitian decomposition
//   5. preconditioned conjugate gradients
// Columns: iterations, products with A or A^T, true relative residual, relative error, seconds, numbers of memory.
// Results: docs/CONJUGATE_TYPE.md.
#include <cstdio>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
using namespace absla;

namespace {
void axpy(double a, const Vector& x, Vector& y) { detail_krylov::axpy(a, x, y); }

// MINRES without preconditioner, as in Paige and Saunders: the point of least residual in the Krylov space, short recurrences.  It is
// here as a yardstick, and is not an ABS method.
template <class Op>
IterativeResult minres(const Op& A, const Vector& b, const IterativeOptions& opt) {
    const auto t0 = detail_krylov::clock::now();
    const std::size_t n = A.cols;
    IterativeResult R;
    R.method = "MINRES";
    R.x.assign(n, 0.0);
    Vector v = b, v_old(n, 0.0), w(n, 0.0), w_old(n, 0.0);
    double beta = norm(b), eta = beta, c = 1, c_old = 1, s = 0, s_old = 0;
    const double nb = beta;
    for (double& t : v) t /= beta;
    beta = 0;
    for (std::size_t it = 1; it <= opt.max_iter; ++it) {
        Vector z = matvec(A, v);
        ++R.matvecs;
        const double alpha = dot(v, z);
        axpy(-alpha, v, z);
        axpy(-beta, v_old, z);
        const double beta_new = norm(z);
        // The two previous rotations on the new column of the tridiagonal matrix, then a new one.
        const double delta = c * alpha - c_old * s * beta, r1 = std::hypot(delta, beta_new);
        const double r2 = s * alpha + c_old * c * beta, r3 = s_old * beta;
        c_old = c, s_old = s, c = delta / r1, s = beta_new / r1;
        for (std::size_t k = 0; k < n; ++k) {
            const double t = (v[k] - r3 * w_old[k] - r2 * w[k]) / r1;
            w_old[k] = w[k], w[k] = t;
        }
        axpy(c * eta, w, R.x);
        eta *= -s;
        R.iterations = it;
        if (std::fabs(eta) <= opt.tol * nb) { R.converged = true; break; }
        v_old = v;
        for (std::size_t k = 0; k < n; ++k) v[k] = z[k] / beta_new;
        beta = beta_new;
    }
    R.memory_doubles = 5 * n;
    R.seconds = detail_krylov::since(t0);
    return R;
}

template <class Op>
void show(const Op& A, const Vector& b, const Vector& xs, const IterativeResult& r) {
    Vector d = matvec(A, r.x), e = r.x;
    axpy(-1.0, b, d);
    axpy(-1.0, xs, e);
    std::printf("  %-28s %6zu it %s %6zu prod.  residual %.1e  error %.1e  %7.3f s  %8zu numbers\n", r.method.c_str(), r.iterations,
                r.converged ? "       " : "(no c.)", r.matvecs, norm(d) / norm(b), norm(e) / norm(xs), r.seconds, r.memory_doubles);
}
IterativeResult named(const char* name, IterativeResult r) { r.method = name; return r; }
}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    using testing::random_vector;
    {
        const std::size_t n = 200;
        const Matrix U = MgsFactorization(testing::random_matrix(n, n, 1)).Q;
        for (double cond : {1e1, 1e2, 1e3, 1e4}) {
            Matrix A(n, n);
            for (std::size_t k = 0; k < n; ++k) {
                const double d = (k % 2 ? -1.0 : 1.0) * std::pow(cond, -double(k) / double(n - 1));
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, k) * d * U(j, k);
            }
            const Vector xs = random_vector(n, 2), b = matvec(A, xs);
            std::printf("\n1. symmetric indefinite, n = %zu, cond(A) = %.0e, tolerance 1e-10\n", n, cond);
            IterativeOptions o;
            o.tol = 1e-10, o.max_iter = 20 * n;
            IterativeOptions f = o;
            f.reorthogonalize = true;
            show(A, b, xs, fridman(A, b, o, FridmanForm::Original));
            show(A, b, xs, fridman(A, b, o));
            show(A, b, xs, named("Fridman, re-orthogonalised", fridman(A, b, f)));
            show(A, b, xs, minres(A, b, o));
            show(A, b, xs, gmres(A, b, o));
            show(A, b, xs, craig(A, b, o));
        }
    }
    for (double sigma : {0.05, 0.5}) {
        SparseMatrix A = problems::poisson2d(100);
        for (std::size_t i = 0; i < A.rows; ++i)
            for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) if (A.col[q] == i) A.val[q] -= sigma;
        const Vector xs = random_vector(A.rows, 3), b = matvec(A, xs);
        std::printf("\n2. Poisson - %.2f I, n = %zu, tolerance 1e-8\n", sigma, A.rows);
        IterativeOptions o;
        o.max_iter = 20000;
        show(A, b, xs, fridman(A, b, o));
        show(A, b, xs, minres(A, b, o));
        show(A, b, xs, bicg(A, b, o));
        show(A, b, xs, craig(A, b, o));
        o.max_iter = 1500;
        show(A, b, xs, gmres(A, b, o));
    }
    for (double peclet : {0.5, 5.0}) {
        const SparseMatrix A = problems::convection_diffusion2d(100, peclet);
        const Vector xs = random_vector(A.rows, 4), b = matvec(A, xs);
        std::printf("\n3. convection-diffusion, Peclet %.1f, n = %zu, tolerance 1e-8\n", peclet, A.rows);
        IterativeOptions o;
        o.max_iter = 10000;
        show(A, b, xs, bicg(A, b, o));
        show(A, b, xs, hb_tridiagonal(A, b, o));
        show(A, b, xs, craig(A, b, o));
        show(A, b, xs, lsqr(A, b, o));
        IterativeOptions r = o;
        r.restart = 30;
        show(A, b, xs, gmres(A, b, r));
        show(A, b, xs, gmres(A, b, o));
    }
    for (double size : {1.0, 5.0}) {
        const std::size_t n = 100000;
        std::vector<std::tuple<std::size_t, std::size_t, double>> t;
        for (std::size_t i = 0; i < n; ++i) {
            t.emplace_back(i, i, 1.0);
            for (std::size_t step : {std::size_t(1), std::size_t(300)})
                if (i + step < n) t.emplace_back(i, i + step, 0.25 * size), t.emplace_back(i + step, i, -0.25 * size);
        }
        const SparseMatrix A = SparseMatrix::from_triplets(n, n, t);
        const Vector xs = random_vector(n, 5), b = matvec(A, xs);
        std::printf("\n4. I + N, N antisymmetric, ||N|| = %.0f, n = %zu, tolerance 1e-8\n", size, n);
        IterativeOptions o;
        show(A, b, xs, complete_hermitian_cg(A, b, [](const Vector& r) { return r; }, o));
        show(A, b, xs, bicg(A, b, o));
        show(A, b, xs, lsqr(A, b, o));
        show(A, b, xs, gmres(A, b, o));
    }
    {
        const SparseMatrix A = problems::poisson2d(300);
        const Vector xs = random_vector(A.rows, 6), b = matvec(A, xs);
        std::printf("\n5. Poisson, n = %zu, tolerance 1e-8\n", A.rows);
        const auto t0 = detail_krylov::clock::now();
        const IncompleteCholesky L = incomplete_cholesky(A);
        std::printf("  incomplete Cholesky factorization %.3f s\n", detail_krylov::since(t0));
        IterativeOptions o;
        show(A, b, xs, cg(A, b, o));
        show(A, b, xs, lanczos_cg(A, b, o));
        show(A, b, xs, preconditioned_cg(A, b, [&](Vector r) { L.solve_L(r.data()); L.solve_LT(r.data()); return r; }, o));
    }
}
