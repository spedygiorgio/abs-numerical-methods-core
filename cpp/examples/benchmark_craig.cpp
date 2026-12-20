// benchmark_craig.cpp - Craig's method (CGNE) against its ABS form (optimally stable subclass,
// limited memory), on consistent underdetermined systems with prescribed singular values.
//
//   A = U diag(sigma) V^T  (m x n, m < n), sigma geometric from 1 to 1/cond, x* = minimum-norm
//   solution chosen in the row space, b = A x*.  Craig works on A A^T, whose condition number is
//   cond^2: the classical short recurrence loses orthogonality and needs many more than m steps.
// Reported: iterations to ||A x - b|| <= 1e-10 ||b||, error ||x - x*|| / ||x*||, time, memory.
#include <cstdio>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
using namespace absla;

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const std::size_t m = 200, n = 400;
    Matrix U = MgsFactorization(testing::random_matrix(m, m, 1)).Q;
    Matrix V = MgsFactorization(testing::random_matrix(n, n, 2)).Q;
    for (double cond : {1e1, 1e2, 1e3, 1e4}) {
        Matrix A(m, n, 0.0);
        for (std::size_t k = 0; k < m; ++k) {
            const double sg = std::pow(cond, -double(k) / double(m - 1));
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, k) * sg * V(j, k);
        }
        Vector c = testing::random_vector(m, 3), xs(n, 0.0);    // x* = V_m c lies in the row space
        for (std::size_t k = 0; k < m; ++k) for (std::size_t j = 0; j < n; ++j) xs[j] += V(j, k) * c[k];
        Vector b = matvec(A, xs);
        std::printf("\nm = %zu, n = %zu, cond(A) = %.0e (cond(A A^T) = %.0e)\n", m, n, cond, cond * cond);
        IterativeOptions o; o.tol = 1e-10; o.max_iter = 20 * m;
        for (int which = 0; which < 4; ++which) {
            IterativeOptions oo = o;
            if (which == 1) oo.reorthogonalize = true;
            if (which == 3) oo.restart = 20;
            IterativeResult r = which <= 1 ? craig(A, b, oo) : abs_craig(A, b, oo);
            double e = 0, nx = 0;
            for (std::size_t j = 0; j < n; ++j) e += (r.x[j] - xs[j]) * (r.x[j] - xs[j]), nx += xs[j] * xs[j];
            std::printf("  %-22s %5zu iter %s  error %.1e   %.3f s   memory %7zu numbers\n", r.method.c_str(), r.iterations,
                        r.converged ? "(conv.)   " : "(NOT conv.)", std::sqrt(e / nx), r.seconds, r.memory_doubles);
        }
    }
    return 0;
}
