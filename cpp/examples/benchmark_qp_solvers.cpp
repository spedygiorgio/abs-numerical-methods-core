// benchmark_qp_solvers.cpp - absla::solve_qp against three active-set solvers of common use: quadprog, DAQP, qpOASES.
// The question: is there a class of quadratic programs for which the ABS code is the one to choose?
//
//      minimise 1/2 x^T G x + g^T x   subject to   lo <= A x <= up,   xl <= x <= xu,      G positive definite
//
//   Table 1   random programs with a known solution, each solved from scratch
//   Table 2   model predictive control: a sequence of programs with the same G and A, where g and the bounds change
//             at every step.  Here a solver can start from the constraints active at the step before
//   Table 3   difficult programs: redundant equations, repeated inequalities, more active constraints than unknowns,
//             ill-conditioned G, programs without solution
//
//   scripts/get_qp_solvers.sh DIR;  cmake ... -DQP_SOLVERS_DIR=DIR      downloads and compiles the other solvers
//   benchmark_qp_solvers [FILE.csv [TABLES]]     all the timings of tables 1 and 2 in the file; TABLES is for example 13
//
// Each solver receives the program in its natural form.  absla and quadprog know only a^T x >= b, so a constraint with
// two sides is two rows for them; DAQP and qpOASES treat both sides, and the bounds on x, directly.  The conversion is
// not timed.  Everything runs on one core.
#include <cstring>
#include <memory>

#include "absla/absla.hpp"
#include "benchmark_timing.hpp"
#ifdef HAVE_QP_SOLVERS
#include <qpOASES.hpp>
extern "C" {
#include "daqp/api.h"
#include "daqp/utils.h"
int qpgen2_(double* G, double* av, int n, double* xv, double* lagr, double* obj, double* C, double* bv, int q, int meq,
            int* iact, int* nact, int* iter, double* work, int factorized);
}
#endif
using namespace absla;

static std::mt19937 rng(20261225);
static double normal() { return std::normal_distribution<double>()(rng); }
static double uniform(double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }
static Matrix random_matrix(std::size_t m, std::size_t n) {
    Matrix A(m, n);
    for (double& v : A.data) v = normal();
    return A;
}
constexpr double kInf = 1e30;                  // "no bound", the convention of DAQP

struct Problem {
    Matrix G;
    Vector g;
    Matrix A;
    Vector lo, up;                             // one per row of A; lo == up for an equation (equations come first)
    std::size_t equalities = 0;
    Vector xl, xu;                             // empty if x has no bounds
    Vector solution;                           // empty if there is none, or if it is not known
    bool feasible = true;
    std::size_t n() const { return g.size(); }
};

// The same program as rows a^T x >= b, for absla and quadprog.  update() refreshes b only.
struct OneSided {
    LinearConstraints c;
    std::vector<std::pair<std::size_t, bool>> from;   // (index, upper side); index >= A.rows is a bound on x
    explicit OneSided(const Problem& p) {
        const std::size_t m = p.A.rows, n = p.n();
        c.equalities = p.equalities;
        for (std::size_t i = 0; i < p.equalities; ++i) from.push_back({i, false});
        for (std::size_t i = p.equalities; i < m; ++i) {
            if (p.lo[i] > -kInf) from.push_back({i, false});
            if (p.up[i] < kInf) from.push_back({i, true});
        }
        for (std::size_t j = 0; j < p.xl.size(); ++j) from.push_back({m + j, false}), from.push_back({m + j, true});
        c.A = Matrix(from.size(), n);
        c.b.resize(from.size());
        for (std::size_t r = 0; r < from.size(); ++r) {
            const auto [i, upper] = from[r];
            const double s = upper ? -1.0 : 1.0;
            if (i >= m) c.A(r, i - m) = s;
            else for (std::size_t j = 0; j < n; ++j) c.A(r, j) = s * p.A(i, j);
        }
        update(p);
    }
    void update(const Problem& p) {
        const std::size_t m = p.A.rows;
        for (std::size_t r = 0; r < from.size(); ++r) {
            const auto [i, upper] = from[r];
            c.b[r] = i < m ? (upper ? -p.up[i] : p.lo[i]) : (upper ? -p.xu[i - m] : p.xl[i - m]);
        }
    }
};

enum class Outcome { Solved, NoSolution, Failed };
struct Answer {
    Outcome outcome = Outcome::Failed;
    Vector x;
};

// One solver.  first() solves a program from scratch, next() another one with the same G and A.
struct Solver {
    std::string name;
    explicit Solver(std::string s) : name(std::move(s)) {}
    virtual ~Solver() = default;
    virtual void load(const Problem&) {}                 // conversion of the data, not timed
    virtual Answer first(const Problem&) = 0;
    virtual void load_next(const Problem&) {}
    virtual Answer next(const Problem& p) { return first(p); }
};

static Answer answer(const QpResult& r) {
    return {r.ok() ? Outcome::Solved : r.status == QpResult::Status::Infeasible ? Outcome::NoSolution : Outcome::Failed, r.x};
}

struct AbsSolver : Solver {
    AbsSolver() : Solver("absla") {}
    std::unique_ptr<OneSided> rows;
    void load(const Problem& p) override { rows = std::make_unique<OneSided>(p); }
    void load_next(const Problem& p) override { rows->update(p); }
    Answer first(const Problem& p) override { return answer(solve_qp(p.G, p.g, rows->c)); }
};

// PROTOTYPE, not in the library: solve_qp started from the constraints active in the program before.
// The Abaffian (J and R of xia.hpp) of those rows does not depend on g and b, so it is still valid.  The point and the
// multipliers for the new data are explicit:
//      y = R^{-T} b_W,    x = P y - H g,    lambda = R^{-1} (y + P^T g)
// If a multiplier is negative its row is removed, O(n^2), and they are computed again.  When none is left, x solves the
// program restricted to the rows held: this is all that the Goldfarb-Idnani method needs to go on from there.
struct WarmAbsSolver : Solver {
    WarmAbsSolver() : Solver("absla warm") {}
    std::unique_ptr<OneSided> rows;
    std::unique_ptr<detail::UnitRows> unit;
    std::unique_ptr<XiaAbaffian> xia;
    std::vector<std::size_t> held;                       // inequalities only: enough for the sequences of table 2
    std::vector<char> in;
    void load(const Problem& p) override { rows = std::make_unique<OneSided>(p); }
    void load_next(const Problem& p) override { rows->update(p); }
    Answer first(const Problem& p) override {
        unit = std::make_unique<detail::UnitRows>(rows->c, p.n());
        xia = std::make_unique<XiaAbaffian>(p.G);
        held.clear();
        in.assign(unit->A.rows, 0);
        return go(p.g);
    }
    Answer next(const Problem& p) override {
        for (std::size_t i = 0; i < unit->b.size(); ++i) unit->b[i] = rows->c.b[i] / unit->length[i];
        return go(p.g);
    }
    void drop(std::size_t j) {
        in[held[j]] = 0;
        xia->remove_row(j);
        held.erase(held.begin() + std::ptrdiff_t(j));
    }
    Answer go(const Vector& g) {
        const std::size_t n = g.size(), m = unit->A.rows;
        const double tol = 1e-10, dep_tol = 1e-10;
        Vector x, u;
        for (;;) {                                       // the point and the multipliers for the rows held
            const std::size_t k = held.size();
            Vector d = xia->apply_JT(g.data()), b(k);
            for (std::size_t j = 0; j < k; ++j) b[j] = unit->b[held[j]];
            const Vector y = xia->solve_RT(b);
            Vector w(n);
            for (std::size_t j = 0; j < n; ++j) w[j] = j < k ? y[j] : -d[j];
            x = xia->apply_J(w);
            for (std::size_t j = 0; j < k; ++j) d[j] += y[j];
            u = xia->solve_R(d.data());
            const auto worst = std::min_element(u.begin(), u.end());
            if (worst == u.end() || *worst >= 0) break;
            drop(std::size_t(worst - u.begin()));
        }
        for (std::size_t steps = 0; steps < 50 + 20 * (m + n);) {
            const Vector slack = unit->slacks(x);
            std::size_t p = m;
            double most = 0;
            const double size = detail::max_abs(x);
            for (std::size_t i = 0; i < m; ++i)
                if (!in[i] && -slack[i] > most && -slack[i] > tol * (std::fabs(unit->b[i]) + size)) most = -slack[i], p = i;
            if (p == m) return {Outcome::Solved, x};
            const double* a = unit->A.row(p);
            for (double up = 0;; ++steps) {              // as in dual_active_set, without equations
                Vector d = xia->apply_JT(a);
                const std::size_t k = held.size();
                const double part = norm(d.data() + k, n - k);
                const bool dependent = k == n || !(part > dep_tol * norm(d));
                const Vector r = xia->solve_R(d.data());
                double t1 = std::numeric_limits<double>::infinity();
                std::size_t out = 0;
                for (std::size_t j = 0; j < k; ++j)
                    if (r[j] > 1e-13 && u[j] / r[j] < t1) t1 = u[j] / r[j], out = j;
                const double t2 = dependent ? std::numeric_limits<double>::infinity()
                                            : std::max(0.0, -unit->slack(p, x)) / (part * part);
                const double t = std::min(t1, t2);
                if (std::isinf(t)) return {Outcome::NoSolution, x};
                if (!dependent) {
                    std::fill(d.begin(), d.begin() + std::ptrdiff_t(k), 0.0);
                    const Vector z = xia->apply_J(d);
                    for (std::size_t j = 0; j < n; ++j) x[j] += t * z[j];
                }
                for (std::size_t j = 0; j < k; ++j) u[j] -= t * r[j];
                up += t;
                if (t2 <= t1) {
                    if (!xia->add_row(a, dep_tol)) return {Outcome::Failed, x};
                    held.push_back(p), u.push_back(up), in[p] = 1;
                    break;
                }
                drop(out);
                u.erase(u.begin() + std::ptrdiff_t(out));
            }
            ++steps;
        }
        return {Outcome::Failed, x};
    }
};

#ifdef HAVE_QP_SOLVERS
// quadprog destroys G and g: copying them is part of its cost.  For the programs after the first it accepts the inverse
// of the Cholesky factor, which it leaves in place of G only if no constraint was added: we compute it ourselves.
struct Quadprog : Solver {
    Quadprog() : Solver("quadprog") {}
    std::unique_ptr<OneSided> rows;
    Matrix factor;                                       // R^{-1} by columns = (R^{-1})^T by rows
    Vector G, a, C, b, x, lagr, work;
    std::vector<int> iact;
    void load(const Problem& p) override {
        rows = std::make_unique<OneSided>(p);
        factor = Matrix();
        const std::size_t n = p.n(), q = rows->c.A.rows, r = std::min(n, q);
        C = rows->c.A.data;                              // C is n x q by columns = A by rows
        x.resize(n), lagr.resize(q), iact.resize(std::max(n, q)), work.resize(2 * n + 2 * q + r * (r + 5) / 2 + 10);
    }
    void load_next(const Problem& p) override {
        rows->update(p);
        if (!factor.rows) factor = transpose(detail::inverse_cholesky_transposed(p.G));
    }
    Answer run(const Problem& p, const Vector& matrix, int factorized) {
        G = matrix;
        a = p.g;
        for (double& v : a) v = -v;
        b = rows->c.b;
        double value;
        int count = 0, iter[2];
        const int code = qpgen2_(G.data(), a.data(), int(p.n()), x.data(), lagr.data(), &value, C.data(), b.data(),
                                 int(b.size()), int(p.equalities), iact.data(), &count, iter, work.data(), factorized);
        return {code == 0 ? Outcome::Solved : code == 1 ? Outcome::NoSolution : Outcome::Failed, x};
    }
    Answer first(const Problem& p) override { return run(p, p.G.data, 0); }
    Answer next(const Problem& p) override { return run(p, factor.data, 1); }
};

struct Daqp : Solver {
    bool tight;                                          // primal tolerance 1e-10 (as absla) instead of 1e-6
    explicit Daqp(bool t = false) : Solver(t ? "DAQP 1e-10" : "DAQP"), tight(t) {}
    ~Daqp() override { release(); }
    DAQPWorkspace work{};
    DAQPProblem qp{};
    DAQPSettings settings{};
    Vector lo, up, x, lambda;
    std::vector<int> sense;
    bool ready = false;
    void release() {
        if (!ready) return;
        work.settings = nullptr;                         // ours, not to be freed
        free_daqp_workspace(&work);
        free_daqp_ldp(&work);
        ready = false;
    }
    void load(const Problem& p) override {
        const std::size_t n = p.n(), m = p.A.rows + p.xl.size();
        lo.resize(m), up.resize(m), x.resize(n), lambda.resize(m);
        sense.assign(m, 0);
        for (std::size_t i = 0; i < p.equalities; ++i) sense[p.xl.size() + i] = DAQP_ACTIVE + DAQP_IMMUTABLE;
        daqp_default_settings(&settings);
        if (tight) settings.primal_tol = 1e-10;
        load_next(p);
        qp = DAQPProblem{};
        qp.n = int(n), qp.m = int(m), qp.ms = int(p.xl.size());
        qp.H = p.G.data.data(), qp.f = p.g.data(), qp.A = p.A.data.data();
        qp.bupper = up.data(), qp.blower = lo.data(), qp.sense = sense.data();
    }
    void load_next(const Problem& p) override {
        std::copy(p.xl.begin(), p.xl.end(), lo.begin());
        std::copy(p.xu.begin(), p.xu.end(), up.begin());
        std::copy(p.lo.begin(), p.lo.end(), lo.begin() + std::ptrdiff_t(p.xl.size()));
        std::copy(p.up.begin(), p.up.end(), up.begin() + std::ptrdiff_t(p.xl.size()));
        qp.f = p.g.data();
    }
    Answer result() {
        DAQPResult r{};
        r.x = x.data(), r.lam = lambda.data();
        daqp_solve(&r, &work);
        return {r.exitflag > 0 ? Outcome::Solved : r.exitflag == DAQP_EXIT_INFEASIBLE ? Outcome::NoSolution : Outcome::Failed, x};
    }
    Answer first(const Problem&) override {
        release();
        work = DAQPWorkspace{};
        work.settings = &settings;
        const int code = setup_daqp(&qp, &work, nullptr);
        if (code < 0) return {code == DAQP_EXIT_INFEASIBLE ? Outcome::NoSolution : Outcome::Failed, x};
        ready = true;
        return result();
    }
    Answer next(const Problem&) override {
        if (daqp_update_ldp(DAQP_UPDATE_v + DAQP_UPDATE_d, &work, &qp) < 0) return {};
        return result();
    }
};

struct QpOases : Solver {
    bool mpc;                                            // its fast options, meant for control, or its default ones
    explicit QpOases(bool fast) : Solver(fast ? "qpOASES MPC" : "qpOASES"), mpc(fast) {}
    std::unique_ptr<qpOASES::QProblem> qp;
    const double* bounds(const Vector& v) const { return v.empty() ? nullptr : v.data(); }
    Answer result(qpOASES::returnValue code, std::size_t n) {
        Answer a;
        a.x.resize(n);
        qp->getPrimalSolution(a.x.data());
        a.outcome = code == qpOASES::SUCCESSFUL_RETURN ? Outcome::Solved
                    : qp->isInfeasible()               ? Outcome::NoSolution
                                                       : Outcome::Failed;
        return a;
    }
    Answer first(const Problem& p) override {
        qp = std::make_unique<qpOASES::QProblem>(int(p.n()), int(p.A.rows), qpOASES::HST_POSDEF);
        qpOASES::Options o;
        if (mpc) o.setToMPC();
        if (p.equalities) o.enableEqualities = qpOASES::BT_TRUE;
        o.printLevel = qpOASES::PL_NONE;
        qp->setOptions(o);
        qpOASES::int_t steps = 100000;
        return result(qp->init(p.G.data.data(), p.g.data(), p.A.data.data(), bounds(p.xl), bounds(p.xu), p.lo.data(),
                               p.up.data(), steps), p.n());
    }
    Answer next(const Problem& p) override {
        qpOASES::int_t steps = 100000;
        return result(qp->hotstart(p.g.data(), bounds(p.xl), bounds(p.xu), p.lo.data(), p.up.data(), steps), p.n());
    }
};
#endif

static std::vector<std::unique_ptr<Solver>> all_solvers(bool sequence) {
    std::vector<std::unique_ptr<Solver>> s;
    s.push_back(std::make_unique<AbsSolver>());
    if (sequence) s.push_back(std::make_unique<WarmAbsSolver>());
#ifdef HAVE_QP_SOLVERS
    s.push_back(std::make_unique<Quadprog>());
    s.push_back(std::make_unique<Daqp>());
    if (!sequence) s.push_back(std::make_unique<Daqp>(true));
    s.push_back(std::make_unique<QpOases>(false));
    s.push_back(std::make_unique<QpOases>(true));
#endif
    return s;
}

static double error(const Vector& x, const Vector& y) {
    double e = 0;
    for (std::size_t j = 0; j < x.size(); ++j) e = std::max(e, std::fabs(x[j] - y[j]));
    return e / std::max(1.0, detail::max_abs(y));         // the solutions of all the tables are of order 1
}

// G = M diag(d) M^T with M orthogonal (product of reflections), d from 1 to cond in geometric progression.
static Matrix spd(std::size_t n, double cond) {
    Matrix B(n, n);
    for (std::size_t i = 0; i < n; ++i) B(i, i) = std::pow(cond, n > 1 ? 0.5 * double(i) / double(n - 1) : 0.0);
    for (int k = 0; k < 4; ++k) {                        // B <- (I - 2 v v^T) B
        Vector v = random_matrix(1, n).data;
        const double l = norm(v);
        for (double& t : v) t /= l;
        const Vector w = matTvec(B, v);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) B(i, j) -= 2 * v[i] * w[j];
    }
    Matrix G(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= i; ++j) G(i, j) = G(j, i) = dot(B.row(i), B.row(j), n);
    return G;
}

// A program with a chosen solution: x and the multipliers are drawn, then g and the bounds that make them optimal.
// `active` inequalities a^T x >= lo hold with equality.
static Problem known_solution(std::size_t n, std::size_t m, std::size_t equalities, std::size_t active, double cond) {
    Problem p;
    p.G = spd(n, cond);
    p.A = random_matrix(m, n);
    p.solution = random_matrix(1, n).data;
    p.equalities = equalities;
    p.lo = matvec(p.A, p.solution);
    p.up.assign(m, kInf);
    Vector lambda(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
        if (i < equalities) p.up[i] = p.lo[i], lambda[i] = normal();
        else if (i < equalities + active) lambda[i] = uniform(0.1, 2);
        else p.lo[i] -= uniform(0.01, 3);
    }
    p.g = matTvec(p.A, lambda);
    const Vector Gx = matvec(p.G, p.solution);
    for (std::size_t j = 0; j < n; ++j) p.g[j] -= Gx[j];
    return p;
}

static void header(const std::vector<std::unique_ptr<Solver>>& s, const char* first) {
    std::printf("%s", first);
    for (const auto& q : s) std::printf(" %12s", q->name.c_str());
    std::printf("\n");
}

static void table1(std::FILE* csv) {
    std::printf("Table 1. Random programs, from scratch: microseconds (median of 10 programs, 5 for n = 200), then the largest error\n"
                "of x in brackets.  4n inequalities, n/2 of them active, cond(G) = 100\n");
    auto solvers = all_solvers(false);
    header(solvers, "    n");
    for (std::size_t n : {5, 10, 20, 50, 100, 200}) {
        std::vector<Vector> times(solvers.size());
        Vector worst(solvers.size(), 0.0);
        for (int k = 0; k < (n > 100 ? 5 : 10); ++k) {
            const Problem p = known_solution(n, 4 * n, 0, n / 2, 100);
            std::vector<timing::Method> methods;
            for (std::size_t s = 0; s < solvers.size(); ++s) {
                Solver* q = solvers[s].get();
                q->load(p);
                const Answer a = q->first(p);
                worst[s] = std::max(worst[s], a.outcome == Outcome::Solved ? error(a.x, p.solution) : INFINITY);
                methods.push_back({q->name, [q, &p] { q->first(p); }});
            }
            const auto samples = timing::compare(methods, n >= 100 ? 5 : 9, 5e-4);
            for (std::size_t s = 0; s < samples.size(); ++s) times[s].push_back(timing::quantile(samples[s].seconds, 0.5));
            if (csv) timing::write_csv(csv, "random" + std::to_string(k), int(4 * n), int(n), samples);
        }
        std::printf("%5zu", n);
        for (const Vector& t : times) std::printf(" %12.1f", 1e6 * timing::quantile(t, 0.5));
        std::printf("\n     ");
        for (double e : worst) std::printf("    [%7.0e]", e);
        std::printf("\n");
    }
}

// Control of a chain of masses joined by springs, a usual test of model predictive control.  States: positions and
// velocities; a force on each of the first `inputs` masses, |force| <= 1; positions kept within +-limit.  The states are
// eliminated, so the unknowns are the forces over the horizon.  Between two steps a random push hits the masses.
static std::vector<Problem> control_sequence(std::size_t masses, std::size_t inputs, std::size_t horizon, int steps) {
    const std::size_t nx = 2 * masses, n = inputs * horizon;
    const double h = 0.25;
    Matrix F = Matrix::identity(nx), B(nx, inputs);      // semi-implicit Euler step: v += h (spring + u), z += h v
    for (std::size_t i = 0; i < masses; ++i) {
        for (std::size_t j = 0; j < masses; ++j) {
            const double k = i == j ? -2.0 : (i + 1 == j || j + 1 == i) ? 1.0 : 0.0;
            F(masses + i, j) += h * k;
            F(i, j) += h * h * k;
        }
        F(i, masses + i) += h;
        if (i < inputs) B(masses + i, i) = h, B(i, i) = h * h;
    }
    // Phi (powers of F) and Gamma: the states over the horizon are Phi x0 + Gamma u.
    Matrix Phi(nx * horizon, nx), Gamma(nx * horizon, n);
    Matrix power = Matrix::identity(nx), response = B;
    auto product = [](const Matrix& X, const Matrix& Y) {
        Matrix Z(X.rows, Y.cols);
        for (std::size_t i = 0; i < X.rows; ++i)
            for (std::size_t k = 0; k < X.cols; ++k)
                for (std::size_t j = 0; j < Y.cols; ++j) Z(i, j) += X(i, k) * Y(k, j);
        return Z;
    };
    for (std::size_t t = 0; t < horizon; ++t) {
        power = product(F, power);
        for (std::size_t i = 0; i < nx; ++i) {
            for (std::size_t j = 0; j < nx; ++j) Phi(t * nx + i, j) = power(i, j);
            for (std::size_t s = t; s < horizon; ++s)
                for (std::size_t j = 0; j < inputs; ++j) Gamma(s * nx + i, (s - t) * inputs + j) = response(i, j);
        }
        response = product(F, response);
    }
    Problem p;
    p.G = product(transpose(Gamma), Gamma);              // cost: |states|^2 + 0.1 |forces|^2
    for (std::size_t j = 0; j < n; ++j) p.G(j, j) += 0.1;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j) p.G(i, j) = p.G(j, i);
    p.xl.assign(n, -1.0), p.xu.assign(n, 1.0);
    p.A = Matrix(masses * horizon, n);                   // the positions
    for (std::size_t t = 0; t < horizon; ++t)
        for (std::size_t i = 0; i < masses; ++i) std::copy(Gamma.row(t * nx + i), Gamma.row(t * nx + i) + n, p.A.row(t * masses + i));
    const double limit = 2.0;
    std::vector<Problem> sequence;
    Vector state(nx, 0.0);
    for (std::size_t i = 0; i < masses; ++i) state[masses + i] = uniform(-0.5, 0.5);
    Vector calm = state;                                 // the state before the last push
    double strength = 0.5;
    while (int(sequence.size()) < steps) {
        const Vector free = matvec(Phi, state);
        p.g = matTvec(Gamma, free);
        p.lo.resize(p.A.rows), p.up.resize(p.A.rows);
        for (std::size_t t = 0; t < horizon; ++t)
            for (std::size_t i = 0; i < masses; ++i) {
                p.lo[t * masses + i] = -limit - free[t * nx + i];
                p.up[t * masses + i] = limit - free[t * nx + i];
            }
        const QpResult r = solve_qp(p.G, p.g, OneSided(p).c);
        if (!r.ok()) {                                   // too strong a push for the limits: a weaker one instead
            state = calm;
            strength /= 2;
            for (std::size_t i = 0; i < masses; ++i) state[masses + i] += strength * normal();
            continue;
        }
        p.solution = r.x;                                // reference; the solvers are compared with each other
        sequence.push_back(p);
        const Vector moved = matvec(F, state), forced = matvec(B, Vector(r.x.begin(), r.x.begin() + std::ptrdiff_t(inputs)));
        for (std::size_t i = 0; i < nx; ++i) state[i] = moved[i] + forced[i];
        calm = state;
        strength = 0.5;
        for (std::size_t i = 0; i < masses; ++i) state[masses + i] += strength * normal();
    }
    return sequence;
}

static void table2(std::FILE* csv) {
    std::printf("\nTable 2. Control of a chain of masses, 100 programs in sequence: microseconds per program (median), then\n"
                "the slowest program of the sequence, then the largest difference of x from absla from scratch\n");
    auto solvers = all_solvers(true);
    header(solvers, "    n  rows active");
    const struct { std::size_t masses, inputs, horizon; } cases[] = {{2, 1, 10}, {3, 2, 10}, {4, 2, 20}, {6, 3, 30}, {6, 6, 30}};
    for (const auto& k : cases) {
        const auto sequence = control_sequence(k.masses, k.inputs, k.horizon, 100);
        const std::size_t n = sequence[0].n(), rows = sequence[0].A.rows;
        Vector active;
        for (const Problem& p : sequence) active.push_back(double(solve_qp(p.G, p.g, OneSided(p).c).active.size()));
        // Whole passes over the sequence, the solvers in turn; for every program the median over the passes.
        const int passes = 9;
        std::vector<std::vector<Vector>> t(solvers.size(), std::vector<Vector>(sequence.size()));
        Vector worst(solvers.size(), 0.0);
        for (int pass = 0; pass < passes; ++pass)
            for (std::size_t s = 0; s < solvers.size(); ++s) {
                Solver& q = *solvers[s];
                q.load(sequence[0]);
                for (std::size_t i = 0; i < sequence.size(); ++i) {
                    if (i) q.load_next(sequence[i]);
                    const auto start = std::chrono::steady_clock::now();
                    const Answer a = i ? q.next(sequence[i]) : q.first(sequence[i]);
                    t[s][i].push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
                    worst[s] = std::max(worst[s], a.outcome == Outcome::Solved ? error(a.x, sequence[i].solution) : INFINITY);
                }
            }
        std::printf("%5zu %5zu %6.0f", n, rows, timing::quantile(active, 0.5));
        std::vector<Vector> each(solvers.size());
        for (std::size_t s = 0; s < solvers.size(); ++s) {
            for (std::size_t i = 1; i < sequence.size(); ++i) each[s].push_back(timing::quantile(t[s][i], 0.5));
            std::printf(" %12.1f", 1e6 * timing::quantile(each[s], 0.5));
            if (csv) timing::write_csv(csv, "control", int(rows), int(n), {{solvers[s]->name, each[s]}});
        }
        std::printf("\n%18s", "slowest");
        for (const Vector& e : each) std::printf(" %12.1f", 1e6 * timing::quantile(e, 1));
        std::printf("\n%18s", "difference");
        for (double e : worst) std::printf("    [%7.0e]", e);
        std::printf("\n");
    }
}

static void table3() {
    std::printf("\nTable 3. Difficult programs, n = 20, 200 of each kind: how many are answered correctly.  Correct = the known\n"
                "solution with an error of 1e-5 at most, or 'no solution' where there is none.  In brackets: wrong answers\n"
                "given as good, 'no solution' included (the others are failures that the solver reports)\n");
    auto solvers = all_solvers(false);
    header(solvers, "                                  ");
    const std::size_t n = 20;
    auto copy_row = [](Problem& p, std::size_t to, std::size_t from, double f) {
        for (std::size_t j = 0; j < p.n(); ++j) p.A(to, j) = f * p.A(from, j);
    };
    // a program whose multipliers are zero on the rows to be changed: the solution does not depend on them
    const struct { const char* name; std::function<Problem()> make; } kinds[] = {
        {"regular", [&] { return known_solution(n, 60, 5, 8, 100); }},
        {"cond(G) = 1e8", [&] { return known_solution(n, 60, 5, 8, 1e8); }},
        {"cond(G) = 1e12", [&] { return known_solution(n, 60, 5, 8, 1e12); }},
        {"redundant equations",
         [&] {                                           // equations 5..9 are combinations of 0..4
             Problem p = known_solution(n, 60, 10, 8, 100);
             const Vector Gx = matvec(p.G, p.solution);
             for (std::size_t i = 5; i < 10; ++i) {
                 for (std::size_t j = 0; j < n; ++j) p.A(i, j) = 0;
                 for (std::size_t k = 0; k < 5; ++k) {
                     const double f = normal();
                     for (std::size_t j = 0; j < n; ++j) p.A(i, j) += f * p.A(k, j);
                 }
                 p.lo[i] = p.up[i] = dot(p.A.row(i), p.solution.data(), n);
             }
             Vector l(60, 0.0);
             for (std::size_t i = 0; i < 18; ++i) l[i] = i < 10 ? normal() : uniform(0.1, 2);
             p.g = matTvec(p.A, l);
             for (std::size_t j = 0; j < n; ++j) p.g[j] -= Gx[j];
             return p;
         }},
        {"active inequalities repeated",
         [&] {                                           // each of the 8 active rows three times, with other lengths
             Problem p = known_solution(n, 60, 5, 8, 100);
             for (std::size_t i = 0; i < 16; ++i) {
                 const double f = uniform(0.1, 10);
                 copy_row(p, 13 + i, 5 + i % 8, f), p.lo[13 + i] = dot(p.A.row(13 + i), p.solution.data(), n);
             }
             return p;
         }},
        {"40 active inequalities (vertex)",
         [&] { return known_solution(n, 60, 0, 40, 100); }},
        {"nearly parallel rows (1e-7)",
         [&] {
             Problem p = known_solution(n, 60, 5, 8, 100);
             for (std::size_t i = 0; i < 8; ++i) {
                 copy_row(p, 13 + i, 5 + i, 1);
                 for (std::size_t j = 0; j < n; ++j) p.A(13 + i, j) += 1e-7 * normal();
                 p.lo[13 + i] = dot(p.A.row(13 + i), p.solution.data(), n);
             }
             return p;
         }},
        {"incompatible equations",
         [&] {                                           // the last equation contradicts the others
             Problem p = known_solution(n, 60, 6, 8, 100);
             for (std::size_t j = 0; j < n; ++j) p.A(5, j) = 0;
             double b = 0;
             for (std::size_t k = 0; k < 5; ++k) {
                 const double f = normal();
                 for (std::size_t j = 0; j < n; ++j) p.A(5, j) += f * p.A(k, j);
                 b += f * p.lo[k];
             }
             p.lo[5] = p.up[5] = b + 0.01;
             p.feasible = false;
             return p;
         }},
        {"incompatible inequalities",
         [&] {                                           // row 59 = -(positive combination of rows 5..14), too large
             Problem p = known_solution(n, 60, 5, 8, 100);
             for (std::size_t j = 0; j < n; ++j) p.A(59, j) = 0;
             double b = 0;
             for (std::size_t k = 5; k < 15; ++k) {
                 const double f = uniform(0.1, 1);
                 for (std::size_t j = 0; j < n; ++j) p.A(59, j) -= f * p.A(k, j);
                 b -= f * p.lo[k];
             }
             p.lo[59] = b + 0.01;
             p.feasible = false;
             return p;
         }},
    };
    for (const auto& kind : kinds) {
        std::vector<int> right(solvers.size(), 0), wrong(solvers.size(), 0);
        for (int k = 0; k < 200; ++k) {
            const Problem p = kind.make();
            for (std::size_t s = 0; s < solvers.size(); ++s) {
                solvers[s]->load(p);
                const Answer a = solvers[s]->first(p);
                const bool good = p.feasible ? a.outcome == Outcome::Solved && error(a.x, p.solution) <= 1e-5
                                             : a.outcome == Outcome::NoSolution;
                if (good) ++right[s];
                else if (a.outcome == Outcome::Solved || (p.feasible && a.outcome == Outcome::NoSolution)) ++wrong[s];
            }
        }
        std::printf("%-34s", kind.name);
        for (std::size_t s = 0; s < solvers.size(); ++s) std::printf("   %3d [%3d]", right[s], wrong[s]);
        std::printf("\n");
    }
}

int main(int argc, char** argv) {
#ifndef HAVE_QP_SOLVERS
    std::printf("Without the other solvers: see scripts/get_qp_solvers.sh\n");
#endif
    std::FILE* csv = argc > 1 ? std::fopen(argv[1], "w") : nullptr;
    if (csv) std::fputs(timing::csv_header, csv);
    const std::string which = argc > 2 ? argv[2] : "123";
    if (which.find('1') != std::string::npos) table1(csv);
    if (which.find('2') != std::string::npos) table2(csv);
    if (which.find('3') != std::string::npos) table3();
    if (csv) std::fclose(csv);
    return 0;
}
