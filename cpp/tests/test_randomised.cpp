// test_randomised.cpp - randomised ABS methods (randomised.hpp): same iterates as the ABS engine with the explicit Abaffian, finite
// termination for every choice of the scaling vectors, and the known methods at the two ends (Kaczmarz, Craig).
#include "testing.hpp"
using namespace absla;
using namespace testing;

namespace {

double distance(const Vector& a, const Vector& b) {
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += (a[i] - b[i]) * (a[i] - b[i]);
    return std::sqrt(s);
}
struct Choice { const char* name; Sketch sketch; };
const Choice choices[] = {{"row", Sketch::Row}, {"greedy row", Sketch::GreedyRow},
                          {"residual block", Sketch::ResidualBlock}, {"Gaussian block", Sketch::GaussianBlock}};

// What the solver did, step by step.
struct Trace { std::vector<Vector> v, x; };
RandomisedResult run(const Matrix& A, const Vector& b, Sketch s, RandomisedOptions o, Trace& t) {
    o.observer = [&](const Vector& v, const Vector& x) { t.v.push_back(v), t.x.push_back(x); };
    return solve_randomised(A, b, s, o);
}
// The solution of minimum norm, by an independent method: x = A^+ b from the ABS least-squares code would not be independent of ABS,
// so the systems are built from x* = A^T t, which is the solution of minimum norm by construction.
struct System { Matrix A; Vector x, b; };
System compatible(Matrix A, unsigned seed) {
    System s;
    s.x = matTvec(A, random_vector(A.rows, seed));
    s.b = matvec(A, s.x);
    s.A = std::move(A);
    return s;
}

}  // namespace

int main() {
    // ---- the ABS engine, with the same v_k and z = w = A^T v, gives the same x_k -------------------------------------
    for (const Choice& c : choices) {
        const System s = compatible(random_matrix(12, 9, 3), 4);
        RandomisedOptions o;
        o.memory = 9, o.block = 4, o.tol = 1e-11;
        Trace t;
        run(s.A, s.b, c.sketch, o, t);
        Parameters prm;
        prm.v = [&](const State& st) { return t.v[std::min(st.executed, t.v.size() - 1)]; };
        prm.z = [&](const State& st) { return matTvec(s.A, t.v[std::min(st.executed, t.v.size() - 1)]); };
        double worst = 0;
        for (std::size_t k = 1; k <= std::min<std::size_t>(8, t.x.size()); ++k) {
            const Vector x = solve_generic(s.A, s.b, prm, {}, {}, k).x;               // stopped after k steps
            worst = std::max(worst, distance(x, t.x[k - 1]) / norm(s.x));
        }
        check(t.x.size() >= 8 && worst < 1e-10, std::string("same iterates as the scaled ABS class, ") + c.name + ": " + num(worst));
    }
    // ---- finite termination, any shape and rank ------------------------------------------------------------------------
    {
        Matrix low = matmul(random_matrix(40, 7, 5), random_matrix(7, 25, 6));
        const struct { const char* name; Matrix A; std::size_t rank; } cases[] = {
            {"60 x 20", random_matrix(60, 20, 1), 20}, {"20 x 60", random_matrix(20, 60, 2), 20},
            {"30 x 30", well_conditioned(30, 3), 30}, {"40 x 25 of rank 7", low, 7}};
        for (const auto& k : cases)
            for (const Choice& c : choices) {
                const System s = compatible(k.A, 8);
                RandomisedOptions o;
                o.memory = 100, o.tol = 1e-10;
                const RandomisedResult r = solve_randomised(s.A, s.b, c.sketch, o);
                // A few steps more are allowed, for the correction of rounding errors after the end.
                check(r.converged && r.steps <= k.rank + 2 && distance(r.x, s.x) < 1e-7 * norm(s.x),
                      std::string(k.name) + ", " + c.name + ": " + std::to_string(r.steps) + " steps, error " + num(distance(r.x, s.x) / norm(s.x)));
            }
    }
    // ---- the error never increases, whatever the memory -------------------------------------------------------------------
    for (const Choice& c : choices) {
        bool monotone = true;
        const System s = compatible(random_matrix(50, 20, 9), 10);
        for (std::size_t memory : {1, 2, 5, 12}) {
            RandomisedOptions o;
            o.memory = memory, o.max_passes = 30, o.block = 8;
            Trace t;
            run(s.A, s.b, c.sketch, o, t);
            double before = norm(s.x);
            for (const Vector& x : t.x) {
                const double e = distance(x, s.x);
                monotone = monotone && e <= before * (1 + 1e-12) + 1e-13;
                before = e;
            }
        }
        check(monotone, std::string("the distance from the solution never increases, ") + c.name);
    }
    // ---- memory 1, one row: textbook Kaczmarz step on the row drawn, and rows drawn in proportion to ||a_i||^2 ---------------
    {
        Matrix A = random_matrix(6, 4, 11);
        for (std::size_t j = 0; j < 4; ++j) A(2, j) *= 5;
        const System s = compatible(A, 12);
        RandomisedOptions o;
        o.max_passes = 4000, o.tol = 0;
        Trace t;
        run(s.A, s.b, Sketch::Row, o, t);
        Vector x(4, 0.0);
        double worst = 0, total = 0;
        std::vector<double> count(6, 0.0), weight(6);
        for (std::size_t i = 0; i < 6; ++i) weight[i] = std::pow(norm(A.row(i), 4), 2), total += weight[i];
        for (std::size_t k = 0; k < t.x.size(); ++k) {
            const std::size_t i = std::size_t(std::find(t.v[k].begin(), t.v[k].end(), 1.0) - t.v[k].begin());
            ++count[i];
            const double c = (s.b[i] - dot(A.row(i), x.data(), 4)) / weight[i];
            for (std::size_t j = 0; j < 4; ++j) x[j] += c * A(i, j);
            worst = std::max(worst, distance(x, t.x[k]));
        }
        double chi2 = 0;
        for (std::size_t i = 0; i < 6; ++i) {
            const double expected = double(t.x.size()) * weight[i] / total;
            chi2 += std::pow(count[i] - expected, 2) / expected;
        }
        check(t.x.size() > 1000 && worst < 1e-12, "memory 1, row = randomised Kaczmarz: " + num(worst));
        check(chi2 < 20.5, "rows drawn in proportion to ||a_i||^2: chi2 (5 degrees of freedom) = " + num(chi2));    // 0.1% level
    }
    // ---- all the rows, residual, memory 2 = Craig = full memory -------------------------------------------------------------
    {
        const System s = compatible(random_matrix(30, 45, 13), 14);
        RandomisedOptions o;
        o.block = 30, o.scale_rows = false, o.memory = 2, o.tol = 1e-13, o.max_passes = 20;
        Trace two, full;
        run(s.A, s.b, Sketch::ResidualBlock, o, two);
        o.memory = 50;
        run(s.A, s.b, Sketch::ResidualBlock, o, full);
        double worst = 0, against_craig = 0;
        for (std::size_t k = 0; k < std::min<std::size_t>({8, two.x.size(), full.x.size()}); ++k) {
            IterativeOptions io;
            io.max_iter = k + 1, io.tol = 1e-15;
            worst = std::max(worst, distance(two.x[k], full.x[k]) / norm(s.x));
            against_craig = std::max(against_craig, distance(two.x[k], craig(s.A, s.b, io).x) / norm(s.x));
        }
        check(two.x.size() >= 8 && against_craig < 1e-11, "all the rows, memory 2 = Craig: " + num(against_craig));
        check(worst < 1e-11, "all the rows: memory 2 = full memory: " + num(worst));
    }
    // ---- options and special cases ------------------------------------------------------------------------------------------
    {
        const System s = compatible(random_matrix(200, 20, 15), 16);
        RandomisedOptions o;
        o.memory = 5;
        const RandomisedResult a = solve_randomised(s.A, s.b, Sketch::ResidualBlock, o), b = solve_randomised(s.A, s.b, Sketch::ResidualBlock, o);
        o.seed = 2;
        const RandomisedResult c = solve_randomised(s.A, s.b, Sketch::ResidualBlock, o);
        check(a.converged && a.x == b.x && a.x != c.x, "the same seed gives the same run, another seed another one");
        double res = 0;
        const Vector Ax = matvec(s.A, a.x);
        for (std::size_t i = 0; i < 200; ++i) res += std::pow(Ax[i] - s.b[i], 2);
        check(std::fabs(std::sqrt(res) / norm(s.b) - a.residual) < 1e-12 && a.residual <= 1e-8, "the residual returned is the true one");
        const RandomisedResult again = solve_randomised(s.A, s.b, Sketch::Row, {}, a.x);
        check(again.converged && again.steps == 0, "x0 already a solution: no step");

        Matrix Z = s.A;
        for (std::size_t j = 0; j < 20; ++j) Z(7, j) = 0;
        Vector bz = s.b;
        bz[7] = 0;
        bool good = true;
        for (const Choice& k : choices) good = good && solve_randomised(Z, bz, k.sketch).converged;
        check(good, "a row of zeros is ignored");
        check(solve_randomised(Matrix(3, 2), Vector(3, 0.0)).converged && !solve_randomised(Matrix(3, 2), Vector(3, 1.0)).converged,
              "zero matrix: solved only if b = 0");
        Vector wrong = s.b;
        wrong[0] += 10;
        o.max_passes = 50;
        good = true;
        for (const Choice& k : choices) {
            const RandomisedResult r = solve_randomised(s.A, wrong, k.sketch, o);
            good = good && !r.converged && std::isfinite(r.residual);
        }
        check(good, "incompatible system: reported as not converged");
        int refused = 0;
        o.memory = 0;
        try { solve_randomised(s.A, s.b, Sketch::Row, o); } catch (const std::invalid_argument&) { ++refused; }
        o.memory = 1, o.block = 201;
        try { solve_randomised(s.A, s.b, Sketch::Row, o); } catch (const std::invalid_argument&) { ++refused; }
        try { solve_randomised(s.A, Vector(3), Sketch::Row); } catch (const std::invalid_argument&) { ++refused; }
        check(refused == 3, "wrong options are refused");
    }
    return finish();
}
