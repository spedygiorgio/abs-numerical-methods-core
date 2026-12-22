// test_lp.cpp - interior point method for linear programming (linear_programming.hpp) and MPS reader (mps.hpp).
#include <sstream>

#include "absla/mps.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

static const struct { LpLinearSolver s; const char* name; } solvers[] = {{LpLinearSolver::Cholesky, "Cholesky"},
                                                                         {LpLinearSolver::CholeskyPatched, "patched Cholesky"},
                                                                         {LpLinearSolver::CholeskyRefined, "refined Cholesky"},
                                                                         {LpLinearSolver::AbsNormal, "ABS normal"},
                                                                         {LpLinearSolver::AbsHuang, "ABS Huang"}};

// A random LP with a known, unique, non-degenerate solution xs.  Some variables sit at their upper bound.
// It is built backwards from the optimality conditions: choose x, y, z, w first, then b and c.
static StandardLp known_lp(std::size_t m, std::size_t n, unsigned seed, Vector& xs, bool upper) {
    StandardLp lp;
    lp.A = random_matrix(m, n, seed);
    const Vector y = random_vector(m, seed + 1), r = random_vector(n, seed + 2);
    xs.assign(n, 0.0);
    if (upper) lp.u.assign(n, std::numeric_limits<double>::infinity());
    Vector reduced(n, 0.0);                                  // z - w
    for (std::size_t j = 0; j < n; ++j) {
        const double v = 1 + 0.5 * r[j];
        if (j < m) {                                         // strictly between the bounds
            xs[j] = v;
            if (upper && j % 2) lp.u[j] = v + 1;
        } else if (upper && j % 3 == 0) {                    // at the upper bound
            xs[j] = lp.u[j] = v;
            reduced[j] = -1;
        } else reduced[j] = v;                               // at zero
    }
    lp.b = matvec(lp.A, xs);
    lp.c = matTvec(lp.A, y);
    for (std::size_t j = 0; j < n; ++j) lp.c[j] += reduced[j];
    return lp;
}

static LpResult run(const StandardLp& lp, LpLinearSolver s, double tol = 1e-8) {
    LpOptions o;
    o.solver = s;
    o.tol = tol;
    return solve_lp(lp, o);
}

int main() {
    // 1. Known solutions, with and without upper bounds, for every linear solver.
    for (bool upper : {false, true}) {
        Vector xs;
        const StandardLp lp = known_lp(12, 30, 11, xs, upper);
        for (auto& s : solvers) {
            const LpResult r = run(lp, s.s, 1e-10);
            check(r.status == LpStatus::Optimal && max_abs_diff(r.x, xs) < 1e-7,
                  std::string(upper ? "upper bounds, " : "no upper bounds, ") + s.name + ": known solution found in " +
                      std::to_string(r.iterations) + " iterations (" + num(max_abs_diff(r.x, xs)) + ")");
        }
        const LpResult r = run(lp, LpLinearSolver::AbsHuang, 1e-10);
        // Weak duality in the original units: every reduced cost of an interior variable is zero.
        const Vector Aty = matTvec(lp.A, r.y);
        double d = 0;
        for (std::size_t j = 0; j < 12; ++j) d = std::max(d, std::fabs(lp.c[j] - Aty[j]));
        check(d < 1e-7, "multipliers y: zero reduced costs of the interior variables (" + num(d) + ")");
    }
    // 2. A redundant equation: plain Cholesky stops, the ABS solvers skip it.
    {
        Vector xs;
        StandardLp lp = known_lp(8, 20, 21, xs, false);
        const std::size_t n = 20;
        lp.A.data.insert(lp.A.data.end(), n, 0.0);           // new row = row 0 + row 1
        lp.A.rows = 9;
        for (std::size_t j = 0; j < n; ++j) lp.A(8, j) = lp.A(0, j) + lp.A(1, j);
        lp.b.push_back(lp.b[0] + lp.b[1]);
        for (LpLinearSolver s : {LpLinearSolver::AbsNormal, LpLinearSolver::AbsHuang, LpLinearSolver::CholeskyPatched}) {
            const LpResult r = run(lp, s);
            check(r.status == LpStatus::Optimal && max_abs_diff(r.x, xs) < 1e-5, "redundant equation: solved");
        }
        check(run(lp, LpLinearSolver::AbsHuang).min_rank == 8, "redundant equation: rank 8 of 9 reported");
    }
    // 3. Nearly dependent equations (relative difference 1e-8): the reason to use ABS here.
    {
        Vector xs;
        StandardLp lp = known_lp(10, 30, 31, xs, false);
        for (std::size_t j = 0; j < 30; ++j)
            for (std::size_t i = 1; i < 10; i += 2) lp.A(i, j) = lp.A(i - 1, j) + 1e-8 * lp.A(i, j);
        const Vector y = random_vector(10, 5);
        lp.b = matvec(lp.A, xs);
        lp.c = matTvec(lp.A, y);
        for (std::size_t j = 10; j < 30; ++j) lp.c[j] += 1;
        const LpResult r = run(lp, LpLinearSolver::AbsHuang, 1e-12);
        check(r.status == LpStatus::Optimal && max_abs_diff(r.x, xs) < 1e-4,
              "nearly dependent equations: ABS Huang reaches 1e-12 (x error " + num(max_abs_diff(r.x, xs)) + ")");
        check(run(lp, LpLinearSolver::CholeskyRefined, 1e-12).status != LpStatus::Optimal,
              "nearly dependent equations: Cholesky on A D^2 A^T does not, even with refinement");
    }
    // 4. The MPS reader: every row type, a range, every kind of bound, an objective constant.
    //    minimise  x1 + 2 x2 - x3 + x4 + 5 x5 + x6 + 10
    //      R1:  x1 + x2 + x3 <= 10             R2:  x1 - x4 >= -2         R3:  x2 + x4 + x5 = 4
    //      R4:  1 <= x3 + x6 <= 3  (L row, rhs 3, range 2)
    //      0 <= x1 <= 4,  x2 >= 1,  x3 free,  x4 <= 3 with no lower bound,  x5 = 0.5,  -5 <= x6 <= -1
    //    Solution by hand: x5 = 0.5, so x2 + x4 = 3.5; cost 2 x2 + x4 is least for x4 as large as possible:
    //    x4 <= 3, x2 >= 1 gives x4 = 2.5, x2 = 1; R2 then needs x1 >= 0.5; -x3 + x6 with x3 + x6 <= 3:
    //    x6 = -5, x3 = 8, and R1: 0.5 + 1 + 8 = 9.5 <= 10.  Objective 0.5 + 2 - 8 + 2.5 + 2.5 - 5 + 10 = 4.5.
    {
        std::istringstream f(R"(* a comment
NAME          SMALL
ROWS
 N  COST
 L  R1
 G  R2
 E  R3
 L  R4
 N  UNUSED
COLUMNS
    X1        COST       1.0   R1         1.0
    X1        R2         1.0   UNUSED     7.0
    X2        COST       2.0   R1         1.0
    X2        R3         1.0
    X3        COST      -1.0   R1         1.0
    X3        R4         1.0
    X4        COST       1.0   R2        -1.0
    X4        R3         1.0
    X5        COST       5.0   R3         1.0
    X6        COST       1.0   R4         1.0
RHS
    RHS       R1        10.0   R2        -2.0
    RHS       R3         4.0   R4         3.0
    RHS       COST     -10.0
RANGES
    RNG       R4         2.0
BOUNDS
 UP BND       X1         4.0
 LO BND       X2         1.0
 FR BND       X3
 MI BND       X4
 UP BND       X4         3.0
 FX BND       X5         0.5
 LO BND       X6        -5.0
 UP BND       X6        -1.0
ENDATA
)");
        const StandardLp lp = read_mps(f);
        check(lp.A.rows == 4 && lp.A.cols == 6 + 3, "MPS: 4 rows, 6 variables (x3 split, x5 removed) and 3 slacks");
        for (auto& s : solvers) {
            const LpResult r = run(lp, s.s);
            check(r.status == LpStatus::Optimal && std::fabs(r.objective - 4.5) < 1e-6,
                  std::string("MPS: optimal value 4.5, ") + s.name + " (" + num(std::fabs(r.objective - 4.5)) + ")");
        }
        std::istringstream broken("NAME X\nROWS\n N C\n E R\nCOLUMNS\n    X1 NOROW 1.0\nENDATA\n");
        bool thrown = false;
        try { read_mps(broken); } catch (const std::runtime_error&) { thrown = true; }
        check(thrown, "MPS: unknown row reported");
    }
    // 5. An infeasible LP must not be declared optimal:  x1 + x2 = -1, x >= 0.
    {
        StandardLp lp;
        lp.A = Matrix(1, 2, 1.0);
        lp.b = {-1};
        lp.c = {1, 1};
        for (auto& s : solvers) check(run(lp, s.s).status != LpStatus::Optimal, std::string("infeasible LP not declared optimal, ") + s.name);
    }
    return finish();
}
