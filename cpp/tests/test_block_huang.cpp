// test_block_huang.cpp - block modified Huang (block_huang.hpp).
//
// Checked: (1) for every block size the result equals the dense modified Huang of classic.hpp;
// (2) the minimum-norm solution of an underdetermined system; (3) the basis Q is orthonormal;
// (4) dependent rows are skipped and an incompatible system is reported; (5) single precision
// works with the accuracy expected of float; (6) passes = 1 (plain Huang) is less accurate than
// passes = 2 on an ill-conditioned matrix, as the theory of reprojection says; (7) on an
// ill-conditioned matrix error and orthogonality do not depend on the block size.
#include "absla/block_huang.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

template <class V>
static double rel_err(const V& x, const Vector& y) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < y.size(); ++i) a += (double(x[i]) - y[i]) * (double(x[i]) - y[i]), b += y[i] * y[i];
    return std::sqrt(a / b);
}

int main() {
    // ---- (1) square system, every block size, against classic modified Huang ---------------------
    {
        const std::size_t n = 90;
        Matrix A = well_conditioned(n, 1);
        Vector xs = random_vector(n, 2);
        Vector b = matvec(A, xs);
        Vector xmh = solve(A, b, Method::ModifiedHuang).x;
        for (std::size_t kb : {1, 2, 7, 32, 64, 200}) {
            BlockHuangOptions o;
            o.block = kb;
            BlockHuangResult R = solve_block_huang(A, b, o);
            check(R.rank == n && max_abs_diff(R.x, xmh) < 1e-12,
                  "block " + std::to_string(kb) + ": same solution as dense modified Huang (" + num(max_abs_diff(R.x, xmh)) + ")");
        }
    }
    // ---- (2)+(3) underdetermined: minimum-norm solution and orthonormal Q ------------------------
    {
        Matrix A = random_matrix(25, 60, 3);
        Vector b = random_vector(25, 4);
        Vector xmin = matTvec(A, ref::lu_solve(matmul(A, transpose(A)), b));
        BlockHuangOptions o;
        o.block = 8;
        BlockHuangResult R = solve_block_huang(A, b, o);
        check(max_abs_diff(R.x, xmin) < 1e-12, "underdetermined: x = A^T (A A^T)^-1 b (minimum norm)");
        double e = 0;
        for (std::size_t s = 0; s < R.Q.size(); ++s)
            for (std::size_t t = 0; t <= s; ++t)
                e = std::max(e, std::fabs(dot(R.Q[s], R.Q[t]) - (s == t ? 1.0 : 0.0)));
        check(e < 1e-14, "Q^T Q = I (" + num(e) + ")");
    }
    // ---- (4) dependent and incompatible rows -----------------------------------------------------
    {
        Matrix A = random_matrix(12, 10, 5);
        for (std::size_t c = 0; c < 10; ++c) {
            A(4, c) = A(1, c) + A(2, c);     // row 4 = row 1 + row 2
            A(9, c) = 2 * A(0, c);           // row 9 = 2 row 0
        }
        Vector b = matvec(A, random_vector(10, 6));   // compatible
        BlockHuangOptions o;
        o.block = 5;
        BlockHuangResult R = solve_block_huang(A, b, o);
        check(R.compatible && R.rank == 10 && R.dependent_rows.size() == 2, "two dependent rows skipped, rank 10");
        check(residual_norm(A, R.x, b) < 1e-12, "compatible system with dependent rows solved");
        b[9] += 1.0;                                    // now row 9 contradicts row 0
        BlockHuangResult I = solve_block_huang(A, b, o);
        check(!I.compatible && I.failed_row == 9, "incompatible row 9 detected");
    }
    // ---- (5) single precision --------------------------------------------------------------------
    {
        const std::size_t n = 200;
        std::mt19937 g(7);
        std::uniform_int_distribution<int> d(-10, 10);
        Matrix A(n, n);
        for (auto& v : A.data) v = d(g);
        Vector xs(n);
        for (auto& v : xs) v = d(g);
        Vector b = matvec(A, xs);
        BlockHuangResultT<float> R = solve_block_huang<float>(A, b);
        check(R.rank == n && rel_err(R.x, xs) < 1e-3, "float, random integer n=200: rank 200, error " + num(rel_err(R.x, xs)));
        check(rel_err(solve_block_huang<double>(A, b).x, xs) < 1e-12, "double, same problem: error below 1e-12");
    }
    // ---- (6) reprojection matters ------------------------------------------------------------------
    {
        const std::size_t n = 12;
        Matrix A(n, n);                                 // Hilbert matrix, cond ~ 1e16
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) = 1.0 / (i + j + 1);
        Vector xs(n, 1.0);
        Vector b = matvec(A, xs);
        BlockHuangOptions o1, o2;
        o1.passes = 1;
        o1.dep_tol = o2.dep_tol = 0.0;                  // keep every row
        o1.block = o2.block = 4;
        const double r1 = residual_norm(A, solve_block_huang(A, b, o1).x, b);
        const double r2 = residual_norm(A, solve_block_huang(A, b, o2).x, b);
        check(r2 < r1, "Hilbert 12: modified Huang residual " + num(r2) + " < plain Huang " + num(r1));
    }
    // ---- (7) ill-conditioned matrix: the accuracy must not depend on the block size ----------------
    {
        // A = U D V, singular values from 1 to 1e-10, U and V orthogonal (products of reflections).
        const std::size_t n = 100;
        Matrix A(n, n);
        for (std::size_t i = 0; i < n; ++i) A(i, i) = std::pow(10.0, -10.0 * double(i) / double(n - 1));
        for (unsigned k = 0; k < 200; ++k) {
            const Vector u = random_vector(n, 100 + k);
            const bool left = k % 2 == 0;
            const Vector w = left ? matTvec(A, u) : matvec(A, u);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) -= 2 / dot(u, u) * (left ? u[i] * w[j] : w[i] * u[j]);
        }
        const Vector xs = random_vector(n, 8), b = matvec(A, xs);
        double err1 = 0;
        for (std::size_t kb : {1, 8, 32, 64}) {
            BlockHuangOptions o;
            o.block = kb;
            const BlockHuangResult R = solve_block_huang(A, b, o);
            const double err = rel_err(R.x, xs);
            if (kb == 1) err1 = err;
            double orth = 0;
            for (std::size_t s = 0; s < R.Q.size(); ++s)
                for (std::size_t t = 0; t < s; ++t) orth = std::max(orth, std::fabs(dot(R.Q[s], R.Q[t])));
            check(R.rank == n && orth < 1e-14 && err < 5 * err1, "cond 1e10, block " + std::to_string(kb) + ": error " +
                      num(err) + ", orthogonality " + num(orth));
        }
    }
    return finish();
}
