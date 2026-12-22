// benchmark_rank_one.cpp - what a change of rank one costs, how accurate long sequences are, and what
// the choice of the pivot does (rank_one.hpp, IncrementalLX::rank_one_update in incremental.hpp).
// The three tables are discussed in docs/RANK_ONE_UPDATE.md.
#include <chrono>
#include <cstdio>
#include <random>

#include "absla/absla.hpp"
using namespace absla;

static std::mt19937 rng(12345);
static Matrix random_matrix(std::size_t m, std::size_t n) {
    std::uniform_real_distribution<double> d(-1, 1);
    Matrix A(m, n);
    for (double& v : A.data) v = d(rng);
    return A;
}
static Vector random_vector(std::size_t n) { return random_matrix(1, n).data; }
static void add_rank_one(Matrix& A, const Vector& u, const Vector& v) {
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j) A(i, j) += u[i] * v[j];
}
static IncrementalLX build(const Matrix& A, const Vector& b) {
    IncrementalLX lx(A.cols, 1e-10, 1e-8, true);
    for (std::size_t i = 0; i < A.rows; ++i) lx.add_equation(A.row(i), b[i]);
    return lx;
}
template <class F>
static double milliseconds(F f) {      // repeated until the total is long enough to be measured
    using clock = std::chrono::steady_clock;
    const auto start = clock::now();
    double t = 0;
    int calls = 0;
    do { f(); ++calls; t = std::chrono::duration<double>(clock::now() - start).count(); } while (t < 0.2);
    return 1e3 * t / calls;
}

static void table1() {
    std::printf("Table 1. Milliseconds for one change of rank one\n");
    std::printf("    m     n |  LX update  LX rebuild  ratio |  Amini (Huang)  Huang rebuild\n");
    for (std::size_t n : {100, 200, 400, 800})
        for (std::size_t m : {n / 2, n}) {
            const Matrix A = random_matrix(m, n);
            const Vector b = random_vector(m), u = random_vector(m), v = random_vector(n);
            Vector minus_u = u;
            for (double& t : minus_u) t = -t;
            IncrementalLX lx = build(A, b);
            bool plus = true;                          // the change and its opposite, in turn
            const double update = milliseconds([&] { lx.rank_one_update(plus ? u : minus_u, v); plus = !plus; });
            const double rebuild = milliseconds([&] { solve_implicit(A, b); });
            std::printf("%5zu %5zu | %10.3f %11.2f %6.0f |", m, n, update, rebuild, rebuild / update);
            if (n > 200) { std::printf("             -              -\n"); continue; }
            const GenericResult first = solve_generic(A, b, params::huang());
            const double amini = milliseconds([&] { solve_rank_one_revised(A, first, b, u, v); });
            const double huang = milliseconds([&] { solve_generic(A, b, params::huang()); });
            std::printf(" %14.3f %14.1f\n", amini, huang);
        }
}

static void table2() {
    std::printf("\nTable 2. A row replaced k times, m = 50, n = 100 (relative residual |Ax-b| / (|A||x|+|b|))\n");
    std::printf("     k |  x carried along:  |x|   residual |  solve(b):  |x|   residual |  error of B^-1 | rebuilt: residual\n");
    const std::size_t m = 50, n = 100;
    Matrix A = random_matrix(m, n);
    const Vector b = random_vector(m);
    IncrementalLX lx = build(A, b);
    auto relative = [&](const Vector& x) {
        return residual_norm(A, x, b) / (norm(A.data.data(), A.data.size()) * norm(x) + norm(b));
    };
    for (std::size_t k = 1; k <= 3000; ++k) {
        const std::size_t i = rng() % m;
        Vector v = random_vector(n);
        for (std::size_t j = 0; j < n; ++j) v[j] -= A(i, j);
        lx.rank_one_update(unit(m, i), v);
        add_rank_one(A, unit(m, i), v);
        if (k == 1 || k == 10 || k == 100 || k == 1000 || k == 3000) {
            IncrementalLX fresh = lx;
            fresh.solve(b);
            double e = 0;                              // largest entry of A B^{-1} - I
            for (std::size_t c = 0; c < m; ++c) {
                const Vector y = matvec(A, lx.release_direction(c));
                for (std::size_t r = 0; r < m; ++r) e = std::max(e, std::fabs(y[r] - (r == c)));
            }
            std::printf("%6zu | %21.1e %10.1e | %15.1e %10.1e | %14.1e | %17.1e\n", k, norm(lx.x()), relative(lx.x()),
                        norm(fresh.x()), relative(fresh.x()), e, relative(solve_implicit(A, b).x));
        }
    }
}

static void table3() {
    std::printf("\nTable 3. v = A^T w + eps * noise: s = H v is almost zero.  m = 20, n = 40, Huang\n");
    std::printf("    eps |  zero test of the paper: |x|  |Ax-b| |  balanced pivot: |x|  |Ax-b| |  LX update: |x|  |Ax-b|\n");
    const std::size_t m = 20, n = 40;
    const Matrix A = random_matrix(m, n);
    const Vector b = random_vector(m), u = random_vector(m), noise = random_vector(n), base = matTvec(A, random_vector(m));
    const GenericResult first = solve_generic(A, b, params::huang());
    for (double eps : {1e-1, 1e-3, 1e-5, 1e-7, 1e-9}) {
        Vector v = base;
        for (std::size_t j = 0; j < n; ++j) v[j] += eps * noise[j];
        Matrix A1 = A;
        add_rank_one(A1, u, v);
        IncrementalLX lx = build(A, b);
        lx.rank_one_update(u, v);
        const Vector p = solve_rank_one_revised(A, first, b, u, v, RankOnePivot::Paper).x;
        const Vector q = solve_rank_one_revised(A, first, b, u, v).x;
        std::printf("%7.0e | %28.1e %7.0e | %20.1e %7.0e | %15.1e %7.0e\n", eps, norm(p), residual_norm(A1, p, b), norm(q),
                    residual_norm(A1, q, b), norm(lx.x()), residual_norm(A1, lx.x(), b));
    }
}

int main() {
    table1();
    table2();
    table3();
    return 0;
}
