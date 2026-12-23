// test_kernels.cpp - the blocked kernels of the compiled library against the header-only algorithms.
#include <array>
#include <sstream>

#include "kernels.hpp"
#include "testing.hpp"

using namespace testing;
using abspack::Array;
using abspack::Int;

// Column-major copy of a row-major matrix.
static Array columns(const absla::Matrix& A) {
    Array C(A.rows * A.cols);
    for (std::size_t j = 0; j < A.cols; ++j)
        for (std::size_t i = 0; i < A.rows; ++i) C[i + j * A.rows] = A(i, j);
    return C;
}
static absla::Matrix product(std::size_t m, std::size_t n, std::size_t r, unsigned seed) {
    return absla::matmul(random_matrix(m, r, seed), random_matrix(r, n, seed + 1));   // rank r
}

static void test_gemm() {
    double worst = 0;
    for (bool ta : {false, true})
        for (Int k : {0, 1, 7, 130}) {
            const Int m = 131, n = 6;
            const absla::Matrix A = ta ? random_matrix(k, m, 1) : random_matrix(m, k, 1), B = random_matrix(k, n, 2);
            const absla::Matrix C0 = random_matrix(m, n, 3), P = absla::matmul(ta ? absla::transpose(A) : A, B);
            const Array a = columns(A), b = columns(B);
            for (double beta : {0.0, 1.0, -0.5}) {
                Array c = columns(C0);
                if (beta == 0) c.assign(c.size(), std::nan(""));   // must be ignored
                abspack::gemm(ta, m, n, k, -2.0, a.data(), std::max<Int>(1, ta ? k : m), b.data(), std::max<Int>(1, k), beta, c.data(), m);
                for (Int j = 0; j < n; ++j)
                    for (Int i = 0; i < m; ++i) {
                        const double e = std::fabs(c[i + j * m] - (-2 * P(i, j) + (beta == 0 ? 0 : beta * C0(i, j))));
                        worst = e < 1e300 ? std::max(worst, e) : 1e300;
                    }
            }
        }
    check(worst < 1e-12, std::string("matrix product, ") + abspack::blas_name() + ": " + num(worst));
}

// Same pivots, same solution and same null space as the reference implicit LX.  The kernel may postpone some
// equations (see "the order of the equations" in kernels.cpp), so the reference receives them in the order chosen.
static void test_lx(std::size_t m, std::size_t n, std::size_t rank) {
    const absla::Matrix A0 = product(m, n, rank, 10);
    const absla::Vector b0 = absla::matvec(A0, random_vector(n, 12));
    const Array a = columns(A0);
    const abspack::Lx f = abspack::implicit_lx(m, n, 1, a.data(), m, b0.data(), m, 1e-10);
    std::vector<Int> order = f.rows;
    order.insert(order.end(), f.dependent_rows.begin(), f.dependent_rows.end());
    absla::Matrix A(m, n);
    absla::Vector b(m);
    for (std::size_t i = 0; i < m; ++i) {
        std::copy(A0.row(order[i]), A0.row(order[i]) + n, A.row(i));
        b[i] = b0[order[i]];
    }
    absla::ImplicitOptions opt;
    opt.dep_tol = 1e-10;
    opt.null_space = true;
    const absla::ImplicitResult ref = absla::solve_implicit(A, b, opt);
    const std::string name = "LX " + std::to_string(m) + "x" + std::to_string(n) + " rank " + std::to_string(rank);
    bool same = f.rank == Int(ref.rank) && f.rows.size() == ref.rows.size() && f.dependent_rows.size() == ref.dependent_rows.size();
    for (std::size_t t = 0; same && t < ref.rank; ++t)
        same = f.order[t] == Int(ref.pivots[t]) && ref.rows[t] == t;
    check(same, name + ": same rank, equations and pivots");
    absla::Vector x(n);
    f.solution(x.data(), n);
    double dx = max_abs_diff(x, ref.x), dz = 0;
    check(dx < 1e-8, name + ": same solution " + num(dx));
    Array Z(n * (n - rank));
    f.null_space(Z.data(), n);
    for (std::size_t j = 0; j < n - rank; ++j)
        for (std::size_t i = 0; i < n; ++i) dz = std::max(dz, std::fabs(Z[i + j * n] - ref.Z(i, j)));
    check(dz < 1e-8, name + ": same null space " + num(dz));
}

static void test_huang(std::size_t m, std::size_t n, std::size_t rank) {
    const absla::Matrix A = product(m, n, rank, 20);
    const absla::Vector b = absla::matvec(A, random_vector(n, 22)), noisy = random_vector(m, 23);
    const std::string name = "Huang " + std::to_string(m) + "x" + std::to_string(n) + " rank " + std::to_string(rank);
    const Array a = columns(A), at = columns(absla::transpose(A));
    // minimum norm
    const abspack::Huang f = abspack::huang_factor(n, m, at.data(), n, 1e-10);
    absla::BlockHuangOptions opt;
    opt.dep_tol = 1e-10;
    const absla::BlockHuangResult ref = absla::solve_block_huang(A, b, opt);
    absla::Vector x(n);
    abspack::huang_min_norm(f, 1, b.data(), m, x.data(), n);
    check(f.rank == Int(rank) && max_abs_diff(x, ref.x) < 1e-9, name + ": same solution " + num(max_abs_diff(x, ref.x)));
    // orthogonality of Q and A^T = Q R
    double q = 0, r = 0;
    for (Int s = 0; s < f.rank; ++s)
        for (Int t = 0; t <= s; ++t)
            q = std::max(q, std::fabs(absla::dot(&f.Q[s * n], &f.Q[t * n], n) - (s == t)));
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < n; ++i) {
            double v = at[i + j * n];
            for (Int t = 0; t < f.rank; ++t) v -= f.Q[i + t * n] * f.R[t + j * f.ldr];
            r = std::max(r, std::fabs(v));
        }
    check(q < 1e-13 && r < 1e-12, name + ": orthogonality " + num(q) + ", factorisation " + num(r));
    // least squares
    const Int k = abspack::least_squares(m, n, 1, a.data(), m, noisy.data(), m, 1e-10, x.data(), n);
    const absla::MgsFactorization mgs(A, 1e-10);
    const double d = max_abs_diff(x, mgs.solve(noisy));
    check(k == Int(rank) && d < 1e-8, name + ": same least squares " + num(d));
}

// Orthogonality must survive columns that nearly depend on the previous ones, inside a block and across blocks.
static void test_nearly_dependent() {
    const std::size_t p = 120, q = 80;
    absla::Matrix V = random_matrix(p, q, 30);
    for (std::size_t j = 1; j < q; j += 2)
        for (std::size_t i = 0; i < p; ++i) V(i, j) = V(i, j / 2) + V(i, j - 1) + 1e-11 * V(i, j);
    const Array v = columns(V);
    // The new parts are about 1e-11 long: a smaller tolerance than the default keeps all of them.
    const abspack::Huang f = abspack::huang_factor(p, q, v.data(), p, 1e-14);
    double worst = 0;
    for (Int s = 0; s < f.rank; ++s)
        for (Int t = 0; t < s; ++t) worst = std::max(worst, std::fabs(absla::dot(&f.Q[s * p], &f.Q[t * p], p)));
    check(f.rank == Int(q) && worst < 1e-13, "nearly dependent columns: orthogonality " + num(worst));
}

// Every column keeps the fraction `keep` of its length outside the span of the previous ones, just enough for the second
// projection not to seem necessary.  Without the measure made in huang_factor the errors build up: 3e-10 with 400 columns.
static void test_orthogonality(double keep, bool equal) {
    const Int p = 600, q = 300;
    const abspack::Huang u = abspack::huang_factor(p, q, columns(random_matrix(p, q, 71)).data(), p, 0.0);
    const absla::Matrix c = random_matrix(q, q, 72);
    Array v(p * q, 0.0), g(q * q);
    for (Int j = 0; j < q; ++j) {
        double s = 0;
        for (Int t = 0; t < j; ++t) s += equal ? 1.0 : c(j, t) * c(j, t);
        for (Int t = 0; t <= j; ++t) {
            const double f = t == j ? keep : (equal ? 1.0 : c(j, t)) * std::sqrt((1 - keep * keep) / s);
            for (Int i = 0; i < p; ++i) v[i + j * p] += f * u.Q[i + t * p];
        }
    }
    const abspack::Huang f = abspack::huang_factor(p, q, v.data(), p, 1e-14);
    abspack::gemm(true, q, q, p, 1.0, f.Q.data(), p, f.Q.data(), p, 0.0, g.data(), q);
    double loss = 0;
    for (Int j = 0; j < q; ++j)
        for (Int i = 0; i < q; ++i) loss = std::max(loss, std::fabs(g[i + j * q] - (i == j)));
    std::ostringstream name;
    name << "huang: orthogonality when columns keep " << keep << " of their length, loss " << loss;
    check(f.rank == q && loss < 1e-13, name.str());
}

int main() {
    for (double keep : {0.72, 0.6, 0.505, 0.3})
        for (bool equal : {false, true}) test_orthogonality(keep, equal);
    test_gemm();
    for (auto [m, n, r] : {std::array<std::size_t, 3>{5, 5, 5}, {100, 100, 100}, {97, 97, 40}, {150, 70, 70},
                           {150, 70, 33}, {60, 140, 60}, {60, 140, 31}, {1, 9, 1}}) {
        test_lx(m, n, r);
        test_huang(m, n, r);
    }
    test_nearly_dependent();
    return finish();
}
