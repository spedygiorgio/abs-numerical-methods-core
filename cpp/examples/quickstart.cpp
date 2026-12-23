// quickstart.cpp - the shortest useful tour of the library (also shown on the project web site).
//
// Two equations in three unknowns have infinitely many solutions.  The ABS methods return one of
// them together with a description of all the others, and accept further equations later.
// Build by hand:  g++ -std=c++17 -O2 -I cpp/include cpp/examples/quickstart.cpp -o quickstart
#include <cstdio>
#include "absla/absla.hpp"

int main() {
    absla::Matrix A(2, 3);            // 2 equations, 3 unknowns, every entry 0
    A(0, 0) = 1; A(0, 1) = 2; A(0, 2) = 2;
    A(1, 0) = 2; A(1, 1) = 1; A(1, 2) = -2;
    absla::Vector b = {9, 9};

    // Modified Huang: the solution of minimum Euclidean norm, and the numerical rank.
    auto r = absla::solve(A, b, absla::Method::ModifiedHuang);
    std::printf("rank %zu, x = %.3f %.3f %.3f\n", r.rank, r.x[0], r.x[1], r.x[2]);

    // The same system one equation at a time.  After each call x() satisfies all equations so far.
    absla::IncrementalLx lx(3);
    lx.add_equation({1, 2, 2}, 9);
    lx.add_equation({2, 1, -2}, 9);
    lx.add_equation({0, 0, 1}, 1);    // a new equation arrives: one more step, nothing is redone
    std::printf("rank %zu, x = %.3f %.3f %.3f\n", lx.rank(), lx.x()[0], lx.x()[1], lx.x()[2]);
}
