// test_incremental.cpp - streaming LX must give exactly what the batch solver gives.
#include "testing.hpp"
using namespace absla;
using namespace testing;
int main() {
    const std::size_t m = 9, n = 14;
    Matrix A = random_matrix(m, n, 5);
    for (std::size_t j = 0; j < n; ++j) A(6, j) = A(1, j) - 2 * A(4, j);   // row 6 is redundant
    Vector xs = random_vector(n, 6), b = matvec(A, xs);
    IncrementalLX s(n);
    bool all_satisfied = true;
    for (std::size_t i = 0; i < m; ++i) {
        auto st = s.add_equation(A.row(i), b[i]);
        if (i == 6 && st != IncrementalLX::Status::Redundant) all_satisfied = false;
        for (std::size_t k = 0; k <= i; ++k)   // x must satisfy EVERY equation added so far
            if (std::fabs(dot(A.row(k), s.x().data(), n) - b[k]) > 1e-9) all_satisfied = false;
    }
    check(all_satisfied, "after each addition x satisfies all equations so far; redundant row detected");
    check(s.rank() == 8, "rank 8 (one redundant row)");
    ImplicitResult batch = solve_implicit(A, b);
    check(max_abs_diff(s.x(), batch.x) < 1e-12, "streaming solution equals batch implicit LX");
    Matrix Z = s.null_space();
    check(Z.cols == n - 8 && norm(matmul(A, Z).data.data(), m * Z.cols) < 1e-10, "null-space basis: A Z = 0");
    Vector bad = random_vector(n, 99);
    check(s.add_equation(Vector(A.row(0), A.row(0) + n), b[0] + 1.0) == IncrementalLX::Status::Incompatible, "contradicting equation detected");
    return finish();
}
