// Minimal self-checking tests for absla.hpp (no external framework).
#include "absla/absla.hpp"
#include <cstdio>
#include <random>
#include <string>

static int failures = 0;
#define CHECK(cond, msg)                                              \
    do {                                                              \
        if (!(cond)) { ++failures; std::printf("FAIL: %s\n", msg); } \
        else std::printf("ok:   %s\n", msg);                          \
    } while (0)

static const absla::Method all_methods[] = {absla::Method::ImplicitLU, absla::Method::ImplicitLUColPivot,
                                          absla::Method::Huang, absla::Method::ModifiedHuang};
static const char* name(absla::Method m) {
    switch (m) {
        case absla::Method::ImplicitLU: return "implicit LU";
        case absla::Method::ImplicitLUColPivot: return "implicit LU + col pivot";
        case absla::Method::Huang: return "Huang";
        default: return "modified Huang";
    }
}

static absla::Matrix random_matrix(std::size_t m, std::size_t n, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    absla::Matrix A(m, n);
    for (auto& v : A.data) v = d(g);
    return A;
}

int main() {
    // 1. random square systems with known solution
    for (auto meth : all_methods) {
        const std::size_t n = 200;
        absla::Matrix A = random_matrix(n, n, 42);
        absla::Vector xs(n), b(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) xs[i] = 1.0 + i % 7;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) b[i] += A(i, j) * xs[j];
        auto r = absla::solve(A, b, meth);
        double err = 0;
        for (std::size_t i = 0; i < n; ++i) err = std::max(err, std::fabs(r.x[i] - xs[i]));
        std::string msg = std::string("random 200x200, ") + name(meth) + " err=" + std::to_string(err);
        CHECK(r.compatible && r.rank == n && err < 1e-8, msg.c_str());
    }
    // 2. rank-deficient but compatible: duplicate a row
    for (auto meth : all_methods) {
        absla::Matrix A = random_matrix(5, 5, 7);
        for (std::size_t j = 0; j < 5; ++j) A(3, j) = 2.0 * A(1, j) - A(0, j);
        absla::Vector b = {1, 2, 3, 0, 5};
        b[3] = 2.0 * b[1] - b[0];
        auto r = absla::solve(A, b, meth);
        std::string msg = std::string("dependent compatible row detected, ") + name(meth);
        CHECK(r.compatible && r.rank == 4 && r.dependent_rows.size() == 1 && r.dependent_rows[0] == 3 &&
                  absla::residual_norm(A, r.x, b) < 1e-10,
              msg.c_str());
    }
    // 3. incompatible system
    for (auto meth : all_methods) {
        absla::Matrix A = random_matrix(4, 4, 9);
        for (std::size_t j = 0; j < 4; ++j) A(2, j) = A(0, j);
        absla::Vector b = {1, 2, 3, 4};
        auto r = absla::solve(A, b, meth);
        std::string msg = std::string("incompatible system detected at row 2, ") + name(meth);
        CHECK(!r.compatible && r.failed_row == 2, msg.c_str());
    }
    // 4. underdetermined: Huang gives the minimum-norm solution (x orthogonal to null(A))
    for (auto meth : {absla::Method::Huang, absla::Method::ModifiedHuang}) {
        absla::Matrix A = random_matrix(30, 80, 11);
        absla::Vector b(30, 1.0);
        auto r = absla::solve(A, b, meth);
        double hx = 0;  // ||H x||, H = projector onto null(A)
        for (std::size_t i = 0; i < 80; ++i) {
            double s = 0;
            for (std::size_t j = 0; j < 80; ++j) s += r.H(i, j) * r.x[j];
            hx = std::max(hx, std::fabs(s));
        }
        std::string msg = std::string("underdetermined min-norm, ") + name(meth) + " |Hx|=" + std::to_string(hx);
        CHECK(r.rank == 30 && absla::residual_norm(A, r.x, b) < 1e-10 && hx < 1e-10, msg.c_str());
    }
    std::printf(failures ? "\n%d FAILURE(S)\n" : "\nall tests passed\n", failures);
    return failures ? 1 : 0;
}
