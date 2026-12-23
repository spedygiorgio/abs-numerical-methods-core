// test_normal_equations.cpp - A A^T x = b solved through  A y = b,  A^T x = y  (normal_equations.hpp).
//
// Checked: the factors A = L Q^T; agreement with an independent dense LU on A A^T; full rank, wide and
// square shapes; redundant rows (minimum-norm x); incompatible systems; ill-conditioned systems on which
// A A^T is numerically singular; the sequence of scaled systems of interior point methods.
#include "testing.hpp"
using namespace absla;
using namespace testing;

// Relative residual of the ORIGINAL problem, || A (A^T x) - b || / || b ||.
static double relative_residual(const Matrix& A, const Vector& x, const Vector& b) {
    return residual_norm(A, matTvec(A, x), b) / norm(b);
}

int main() {
    const struct { SecondStage s; const char* name; } stages[] = {{SecondStage::ReuseFactors, "reuse factors"},
                                                                  {SecondStage::Huang, "Huang (paper)"}};
    // 1. The factorisation itself, on a matrix with a zero row and a combination of rows.
    {
        Matrix A = random_matrix(7, 12, 1);
        for (std::size_t j = 0; j < 12; ++j) A(2, j) = 0, A(5, j) = 2 * A(0, j) - A(4, j);
        const HuangFactors F = huang_factor(A);
        double orth = 0, fact = 0;
        for (std::size_t i = 0; i < F.rank(); ++i)
            for (std::size_t j = 0; j < F.rank(); ++j) orth = std::max(orth, std::fabs(dot(F.Q[i], F.Q[j]) - (i == j)));
        for (std::size_t i = 0; i < 7; ++i)
            for (std::size_t k = 0; k < 12; ++k) {
                double v = 0;
                for (std::size_t j = 0; j < F.L[i].size(); ++j) v += F.L[i][j] * F.Q[j][k];
                fact = std::max(fact, std::fabs(v - A(i, k)));
            }
        check(F.rank() == 5, "factors: zero row and dependent row recognised (rank 5 of 7)");
        check(F.rows == std::vector<std::size_t>{0, 1, 3, 4, 6}, "factors: the right independent rows");
        check(orth < 1e-14, "factors: Q orthonormal (" + num(orth) + ")");
        check(fact < 1e-14, "factors: A = L Q^T (" + num(fact) + ")");
    }
    // 2. Full rank, wide and square, against LU with partial pivoting on A A^T.
    for (std::size_t n : {std::size_t(20), std::size_t(8)}) {
        const Matrix A = n == 8 ? well_conditioned(8, 3) : random_matrix(8, n, 2);
        const Vector b = random_vector(8, 4), x_lu = ref::lu_solve(matmul(A, transpose(A)), b);
        for (auto& st : stages) {
            NormalEquationsOptions o;
            o.second_stage = st.s;
            const auto r = solve_normal_second_kind(A, b, o);
            const std::string tag = "8x" + std::to_string(n) + ", " + st.name;
            check(r.rank == 8 && r.compatible && r.dependent_rows.empty(), tag + ": full rank");
            check(max_abs_diff(r.x, x_lu) < 1e-11 * (1 + norm(x_lu)), tag + ": x equals LU (" + num(max_abs_diff(r.x, x_lu)) + ")");
            check(max_abs_diff(r.y, matTvec(A, r.x)) < 1e-12 * (1 + norm(r.y)), tag + ": y = A^T x");
        }
    }
    // 3. Redundant rows: infinitely many x; both stages must return the minimum-norm one.
    //    x is of minimum norm exactly when it is orthogonal to Null(A^T), here spanned by u = (2,0,-1,0,-1,0).
    {
        Matrix A = random_matrix(6, 10, 5);
        for (std::size_t j = 0; j < 10; ++j) A(4, j) = 2 * A(0, j) - A(2, j);
        const Vector u{2, 0, -1, 0, -1, 0};
        Vector b = matvec(A, matTvec(A, random_vector(6, 6)));
        for (auto& st : stages) {
            NormalEquationsOptions o;
            o.second_stage = st.s;
            const auto r = solve_normal_second_kind(A, b, o);
            check(r.rank == 5 && r.compatible && r.dependent_rows == std::vector<std::size_t>{4}, std::string("redundant row found, ") + st.name);
            check(relative_residual(A, r.x, b) < 1e-13, std::string("redundant row: residual ") + num(relative_residual(A, r.x, b)));
            check(std::fabs(dot(r.x, u)) < 1e-12 * norm(r.x), std::string("redundant row: x has minimum norm, ") + st.name);
        }
        b[4] += 1.0;
        check(!solve_normal_second_kind(A, b).compatible, "incompatible right-hand side detected");
    }
    // 4. More equations than unknowns (m > n): A A^T is singular by construction.
    {
        const Matrix A = random_matrix(9, 4, 7);
        const Vector b = matvec(A, random_vector(4, 8));
        const auto r = solve_normal_second_kind(A, b);
        check(r.rank == 4 && r.compatible && relative_residual(A, r.x, b) < 1e-13, "tall matrix: rank n, system solved");
    }
    // 5. Laeuchli matrix [1 | eps I] with eps = 1e-9: A has full rank, but A A^T = 1 1^T + eps^2 I rounds to
    //    a matrix of ones, which is singular.  The solution is known in closed form: for b = A A^T x with
    //    x = (1,-1,0,...) (sum zero) b = eps^2 x, exactly representable up to rounding of eps^2.
    {
        const std::size_t m = 6;
        const double eps = 1e-9;
        Matrix A(m, m + 1, 0.0);
        for (std::size_t i = 0; i < m; ++i) A(i, 0) = 1, A(i, i + 1) = eps;
        const Matrix M = matmul(A, transpose(A));
        bool ones = true;
        for (double v : M.data) ones = ones && v == 1.0;
        check(ones, "Laeuchli: A A^T computed in double is exactly the matrix of ones (information lost)");
        Vector x(m, 0.0), b(m, 0.0);
        x[0] = 1, x[1] = -1, b[0] = eps * eps, b[1] = -eps * eps;
        for (auto& st : stages) {
            NormalEquationsOptions o;
            o.second_stage = st.s;
            const auto r = solve_normal_second_kind(A, b, o);
            check(r.rank == m && max_abs_diff(r.x, x) < 1e-6, std::string("Laeuchli: x recovered, ") + st.name + " (" + num(max_abs_diff(r.x, x)) + ")");
        }
    }
    // 6. A sequence of systems with fixed B and changing scaling, as in interior point methods.
    {
        const Matrix B = random_matrix(10, 25, 9);
        ScaledNormalEquations seq(B);
        double worst = 0, worst_fixed = 0;
        for (unsigned it = 0; it < 6; ++it) {
            Vector s = random_vector(25, 20 + it);
            for (double& v : s) v = std::pow(10.0, it * v);         // from 1 to about 10^+-5
            Matrix A = B;
            for (std::size_t i = 0; i < 10; ++i)
                for (std::size_t j = 0; j < 25; ++j) A(i, j) *= s[j];
            const Vector b = matvec(A, matTvec(A, Vector(10, 1.0)));
            worst = std::max(worst, relative_residual(A, seq.solve(s, b).x, b));
            worst_fixed = std::max(worst_fixed, relative_residual(A, seq.solve_fixed_basis(s, b).x, b));
        }
        check(worst < 1e-13, "scaled sequence, reuse factors: worst relative residual " + num(worst));
        check(worst_fixed < 1e-11, "scaled sequence, basis computed once: worst relative residual " + num(worst_fixed));
        bool thrown = false;
        try { seq.solve(Vector(25, 0.0), Vector(10, 1.0)); } catch (const std::invalid_argument&) { thrown = true; }
        check(thrown, "a zero scaling factor is rejected");
    }
    return finish();
}
