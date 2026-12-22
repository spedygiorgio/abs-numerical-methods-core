// benchmark_active_set.cpp - what it costs to change one constraint, and what the three
// feasible-direction methods do (xia.hpp, incremental.hpp, quadratic_programming.hpp,
// feasible_direction.hpp).
//
//   benchmark_active_set            prints the three tables of docs/XIA_FEASIBLE_DIRECTIONS.md
//   benchmark_active_set DIR        also writes the quadratic programs of table 2, with our
//                                   solutions, in DIR, for scripts/qp_vs_quadprog.py
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <random>

#include "absla/absla.hpp"
using namespace absla;

static std::mt19937 rng(12345);
static double uniform() { return std::uniform_real_distribution<double>(-1, 1)(rng); }
static Matrix random_matrix(std::size_t m, std::size_t n) {
    Matrix A(m, n);
    for (double& v : A.data) v = uniform();
    return A;
}
static Vector random_vector(std::size_t n) { return random_matrix(1, n).data; }

// Seconds for one call of f, repeated until the total is long enough to be measured.
template <class F>
static double seconds(F f) {
    using clock = std::chrono::steady_clock;
    const auto start = clock::now();
    double t = 0;
    int calls = 0;
    do {
        f();
        ++calls;
        t = std::chrono::duration<double>(clock::now() - start).count();
    } while (t < 0.2);
    return t / calls;
}

// G = Q diag(d) Q^T with d logarithmically spaced from 1 to cond; Q = product of three reflections.
static Matrix spd(std::size_t n, double cond) {
    Matrix G(n, n);
    for (std::size_t i = 0; i < n; ++i) G(i, i) = std::pow(cond, double(i) / double(n - 1));
    for (int k = 0; k < 3; ++k) {                       // G <- P G P,  P = I - 2 v v^T
        Vector v = random_vector(n);
        const double l = norm(v);
        for (double& t : v) t /= l;
        const Vector Gv = matvec(G, v);
        const double vGv = dot(v, Gv);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) G(i, j) += 4 * vGv * v[i] * v[j] - 2 * (v[i] * Gv[j] + Gv[i] * v[j]);
    }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) G(i, j) = G(j, i);
    return G;
}

static void table1() {
    std::printf("Table 1. Milliseconds to change one row, n/2 rows held (removal: first row, the worst case)\n");
    std::printf("%6s | %9s %9s %9s | %9s %9s %9s\n", "n", "Xia add", "remove", "rebuild", "LX add", "remove", "rebuild");
    for (std::size_t n : {100, 200, 400, 800}) {
        const std::size_t m = n / 2;
        const Matrix A = random_matrix(m, n);
        XiaAbaffian xia(n);
        IncrementalLX lx(n, 1e-10, 1e-8, true);
        const double all_xia = seconds([&] {
            xia = XiaAbaffian(n);
            for (std::size_t i = 0; i < m; ++i) xia.add_row(A.row(i));
        });
        const double all_lx = seconds([&] {             // rebuilding does not need B^{-1}
            IncrementalLX s(n);
            for (std::size_t i = 0; i < m; ++i) s.add_equation(A.row(i), 0.0);
        });
        for (std::size_t i = 0; i < m; ++i) lx.add_equation(A.row(i), 0.0);
        // Remove the first row and add it again at the end, separating the two times.
        double t[4] = {0, 0, 0, 0};
        const int reps = 60;
        using clock = std::chrono::steady_clock;
        for (int r = 0; r < reps; ++r) {
            const double* row = A.row(std::size_t(r) % m);
            const auto a = clock::now();
            xia.remove_row(0);
            const auto b = clock::now();
            xia.add_row(row);
            const auto c = clock::now();
            lx.remove_equation(0);
            const auto d = clock::now();
            lx.add_equation(row, 0.0);
            const auto e = clock::now();
            t[0] += std::chrono::duration<double>(b - a).count();
            t[1] += std::chrono::duration<double>(c - b).count();
            t[2] += std::chrono::duration<double>(d - c).count();
            t[3] += std::chrono::duration<double>(e - d).count();
        }
        for (double& v : t) v *= 1e3 / reps;
        std::printf("%6zu | %9.3f %9.3f %9.1f | %9.3f %9.3f %9.1f\n", n, t[1], t[0], 1e3 * all_xia, t[3], t[2], 1e3 * all_lx);
    }
}

static void write(std::ofstream& f, const Vector& v) {
    f.write(reinterpret_cast<const char*>(v.data()), std::streamsize(v.size() * sizeof(double)));
}

static void table2(const char* dir) {
    std::printf("\nTable 2. Quadratic programs with 3n inequalities (errors relative to the size of the terms)\n");
    std::printf("%5s %7s | %7s %6s %8s | %9s %10s %10s\n", "n", "cond G", "active", "steps", "removals", "ms", "gradient", "violation");
    const struct { std::size_t n; double cond; } cases[] = {{50, 1e2}, {100, 1e2}, {200, 1e2}, {400, 1e2}, {100, 1e6}, {100, 1e10}};
    int number = 0;
    for (const auto& k : cases) {
        const std::size_t n = k.n, m = 3 * n;
        const Matrix G = spd(n, k.cond);
        LinearConstraints c{random_matrix(m, n), Vector(m), 0};
        const Vector inside = random_vector(n), v = matvec(c.A, inside);
        for (std::size_t i = 0; i < m; ++i) c.b[i] = v[i] - 0.5 * std::fabs(uniform());   // feasible set not empty
        Vector g = random_vector(n);
        for (double& t : g) t *= 20 * std::sqrt(k.cond);
        QpResult r;
        const double t = seconds([&] { r = solve_qp(G, g, c); });
        // |G x + g - A^T lambda| / (|G x| + |g| + |A^T lambda|)
        const Vector Gx = matvec(G, r.x), Al = matTvec(c.A, r.lambda);
        double e = 0, violation = 0;
        for (std::size_t j = 0; j < n; ++j) e = std::max(e, std::fabs(Gx[j] + g[j] - Al[j]));
        e /= detail::max_abs(Gx) + detail::max_abs(g) + detail::max_abs(Al);
        for (std::size_t i = 0; i < m; ++i) violation = std::max(violation, c.b[i] - dot(c.A.row(i), r.x.data(), n));
        std::printf("%5zu %7.0e | %7zu %6zu %8zu | %9.2f %10.1e %10.1e%s\n", n, k.cond, r.active.size(), r.iterations,
                    r.removals, 1e3 * t, e, violation, r.ok() ? "" : "  NOT SOLVED");
        if (dir) {                                      // n, m, time, then G, g, A, b, x in double precision
            std::ofstream f(std::string(dir) + "/qp" + std::to_string(number++) + ".bin", std::ios::binary);
            write(f, {double(n), double(m), t});
            write(f, G.data), write(f, g), write(f, c.A.data), write(f, c.b), write(f, r.x);
        }
    }
}

static void table3() {
    std::printf("\nTable 3. Feasible directions: iterations (evaluations of f and gradient), n = 50, 100 inequalities,\n"
                "f = 1/2 x^T G x + g^T x + sum of 0.1 x_j^4, tolerance 1e-6, limit 20000 iterations\n");
    std::printf("%7s | %18s %18s %18s\n", "cond G", "Wolfe", "Rosen", "Xia (BFGS)");
    for (double cond : {1e1, 1e2, 1e3, 1e4}) {
        const std::size_t n = 50, m = 100;
        const Matrix G = spd(n, cond);
        LinearConstraints c{random_matrix(m, n), Vector(m, -1.0), 0};
        Vector g = random_vector(n);
        for (double& t : g) t *= 5 * std::sqrt(cond);
        const Objective f = [&](const Vector& x, Vector& grad) {
            grad = matvec(G, x);
            double value = 0.5 * dot(x, grad) + dot(g, x);
            for (std::size_t j = 0; j < n; ++j) {
                value += 0.1 * x[j] * x[j] * x[j] * x[j];
                grad[j] += g[j] + 0.4 * x[j] * x[j] * x[j];
            }
            return value;
        };
        std::printf("%7.0e |", cond);
        for (FeasibleDirection method : {FeasibleDirection::Wolfe, FeasibleDirection::Rosen, FeasibleDirection::Xia}) {
            FeasibleDirectionOptions o;
            o.method = method;
            o.tol = 1e-6;
            o.max_iter = 20000;
            const FeasibleDirectionResult r = minimize_linear_constraints(f, c, Vector(n, 0.0), o);
            std::printf(" %7zu (%6zu)%s ", r.iterations, r.evaluations, r.ok() ? " " : "*");
        }
        std::printf("\n");
    }
    std::printf("* = stopped before reaching the tolerance\n");
}

int main(int argc, char** argv) {
    table1();
    table2(argc > 1 ? argv[1] : nullptr);
    table3();
    return 0;
}
