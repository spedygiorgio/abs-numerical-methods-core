// test_blocked.cpp - the blocked LX must reproduce the plain compact LX (same pivots, same x).
#include "testing.hpp"
using namespace absla;
using namespace testing;
int main() {
    for (std::size_t block : {1u, 4u, 7u, 32u, 100u}) {
        Matrix A = well_conditioned(60, 3);
        Vector b = random_vector(60, 4);
        ImplicitResult p = solve_implicit(A, b), q = solve_implicit_blocked(A, b, {}, block);
        check(p.pivots == q.pivots && max_abs_diff(p.x, q.x) < 1e-10 && residual_norm(A, q.x, b) < 1e-10,
              "square, block " + std::to_string(block) + ": same pivots and solution");
    }
    {   // underdetermined with a redundant row and a null space
        Matrix A = random_matrix(12, 30, 5);
        for (std::size_t j = 0; j < 30; ++j) A(9, j) = A(2, j) + 3 * A(5, j);
        Vector b = matvec(A, random_vector(30, 6));
        ImplicitOptions o; o.null_space = true;
        ImplicitResult p = solve_implicit(A, b, o), q = solve_implicit_blocked(A, b, o, 5);
        check(q.rank == 11 && q.dependent_rows == p.dependent_rows && max_abs_diff(p.x, q.x) < 1e-10, "underdetermined, redundant row detected");
        check(q.Z.cols == 19 && norm(matmul(A, q.Z).data.data(), 12 * 19) < 1e-9, "null space from blocked LX: A Z = 0");
    }
    {   // overdetermined consistent and incompatible
        Matrix A = random_matrix(40, 10, 8);
        Vector b = matvec(A, random_vector(10, 9));
        check(max_abs_diff(solve_implicit_blocked(A, b, {}, 6).x, solve_implicit(A, b).x) < 1e-9, "overdetermined consistent system");
        b[30] += 1;
        check(!solve_implicit_blocked(A, b, {}, 6).compatible, "incompatible system detected");
    }
    return finish();
}
