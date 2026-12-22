// test_two_step.cpp - ABS methods with two equations per step (two_step.hpp).
//
// Checked: (1) after step i the first 2i equations hold, ceil(m/2) steps are done and the general
// solution is right, for every variant, even and odd m; (2) AMP04 with sequential pivots = ASA17;
// (3) both are members of the scaled ABS class (same iterates as solve_generic); (4) with the Huang
// parameters the iterates are those of block Huang with block = 2; (5) zero residuals, including
// the case where the algorithm printed in ASA17 loses two equations; (6) redundant, incompatible
// and dependent rows; (7) the operation count of ASA17; (8) the residual scaling of the papers
// loses accuracy when one residual is much smaller than the other, the rotation does not.
#include "absla/two_step.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

struct Case { const char* name; TwoStepOptions opt; };

static std::vector<Case> all_cases() {
    std::vector<Case> v;
    for (PairScaling s : {PairScaling::Rotation, PairScaling::Residuals}) {
        const bool rot = s == PairScaling::Rotation;
        TwoStepOptions o;
        o.scaling = s;
        o.null_space = o.keep_iterates = true;
        v.push_back({rot ? "ASA17 rotation" : "ASA17 paper scaling", o});
        o.variant = TwoStepVariant::RankTwo;
        v.push_back({rot ? "AMP04 rotation" : "AMP04 paper scaling", o});
        o.pivot = TwoStepPivot::MaxMinor;
        v.push_back({rot ? "AMP04 rotation, max minor" : "AMP04 paper scaling, max minor", o});
    }
    return v;
}

// Largest violation of the first k equations.
static double violation(const Matrix& A, const Vector& x, const Vector& b, std::size_t k) {
    double e = 0;
    for (std::size_t i = 0; i < k; ++i) e = std::max(e, std::fabs(dot(A.row(i), x.data(), A.cols) - b[i]));
    return e;
}

int main() {
    // ---- (1) invariants, even and odd m, square and underdetermined -------------------------------
    for (auto [m, n] : {std::pair<std::size_t, std::size_t>{12, 20}, {13, 20}, {20, 20}, {1, 4}, {2, 2}}) {
        const Matrix A = random_matrix(m, n, 10 + unsigned(m));
        const Vector b = random_vector(m, 30), x0 = random_vector(n, 31);
        for (const Case& c : all_cases()) {
            const TwoStepResult R = solve_two_step(A, b, c.opt, x0);
            double e = 0;
            for (std::size_t i = 0; i < R.iterates.size(); ++i)
                e = std::max(e, violation(A, R.iterates[i], b, std::min(m, 2 * i + 2)));
            const Vector y = R.general_solution(random_vector(n - R.rank, 32));
            check(R.rank == m && R.steps == (m + 1) / 2 && R.Z.cols == n - m && e < 1e-9 && violation(A, y, b, m) < 1e-9,
                  std::string(c.name) + " " + std::to_string(m) + "x" + std::to_string(n) +
                      ": step i solves 2i equations (" + num(e) + "), general solution (" + num(violation(A, y, b, m)) + ")");
        }
    }
    // ---- (2) AMP04 with sequential pivots has the pivots and the iterates of ASA17 ----------------
    {
        const Matrix A = random_matrix(30, 40, 1);
        const Vector b = random_vector(30, 2);
        TwoStepOptions o;
        o.keep_iterates = true;
        const TwoStepResult R1 = solve_two_step(A, b, o);
        o.variant = TwoStepVariant::RankTwo;
        const TwoStepResult R2 = solve_two_step(A, b, o);
        double e = 0;
        for (std::size_t i = 0; i < R1.steps; ++i) e = std::max(e, max_abs_diff(R1.iterates[i], R2.iterates[i]));
        check(R1.pivots == R2.pivots && e < 1e-10, "AMP04 (sequential pivots) = ASA17, iterate by iterate (" + num(e) + ")");
    }
    // ---- (3) member of the scaled ABS class; (4) Huang parameters = block Huang, block 2 ----------
    {
        const std::size_t m = 11, n = 18;
        const Matrix A = random_matrix(m, n, 3);
        const Vector b = random_vector(m, 4);
        TwoStepOptions o;
        o.keep_iterates = true;
        const TwoStepResult R = solve_two_step(A, b, o);
        double e = 0, h = 0, h2 = 0;
        for (std::size_t i = 0; i < R.steps; ++i) {
            const std::size_t k = std::min(m, 2 * i + 2);
            e = std::max(e, max_abs_diff(R.iterates[i], solve_generic(A, b, params::two_step(), {}, {}, k).x));
            Matrix Ak(k, n);                               // the first k equations
            std::copy(A.data.begin(), A.data.begin() + std::ptrdiff_t(k * n), Ak.data.begin());
            BlockHuangOptions bo;
            bo.block = 2;
            const Vector xh = solve_block_huang(Ak, Vector(b.begin(), b.begin() + std::ptrdiff_t(k)), bo).x;
            h = std::max(h, max_abs_diff(xh, solve_generic(A, b, params::two_step(true), {}, {}, k).x));
            h2 = std::max(h2, max_abs_diff(xh, solve_generic(A, b, params::two_step(true, PairScaling::Residuals), {}, {}, k).x));
        }
        check(e < 1e-10, "two-step = scaled ABS class with one-equation steps (" + num(e) + ")");
        check(h < 1e-10 && h2 < 1e-9, "Huang parameters: iterates of block Huang with block 2 (" + num(h) + ", paper scaling " + num(h2) + ")");
    }
    // ---- (5) zero residuals: one, the other, both -------------------------------------------------
    {
        const std::size_t n = 10;
        const Matrix A = well_conditioned(n, 5);
        // From x0 = 0 the residuals are -b.  The first pair is satisfied at the start: the algorithm
        // printed in ASA17 skips the update of H there, and the next steps would violate equations 0, 1.
        for (int zeros = 0; zeros < 4; ++zeros) {
            Vector b = random_vector(n, 6);
            if (zeros & 1) b[0] = 0;
            if (zeros & 2) b[1] = 0;
            const Vector xs = ref::lu_solve(A, b);
            for (const Case& c : all_cases()) {
                const Vector x = solve_two_step(A, b, c.opt).x;
                check(max_abs_diff(x, xs) < 1e-10, std::string(c.name) + ": zero residuals, case " + std::to_string(zeros) +
                                                       " (" + num(max_abs_diff(x, xs)) + ")");
            }
        }
    }
    // ---- (6) dependent rows -----------------------------------------------------------------------
    {
        const std::size_t n = 10;
        // The dependent rows are placed so that they fall first, second, or both in their pair.
        Matrix A = random_matrix(12, n, 7);
        for (std::size_t c = 0; c < n; ++c) {
            A(3, c) = A(0, c) - A(1, c);          // second of its pair
            A(6, c) = 2 * A(4, c);                // both of the pair (6, 7)
            A(7, c) = A(0, c) + A(5, c);
        }
        Vector b = matvec(A, random_vector(n, 8));
        const TwoStepResult R = solve_two_step(A, b);
        check(R.compatible && R.rank == 9 && R.redundant == 3 && residual_norm(A, R.x, b) < 1e-10,
              "three redundant rows skipped, rank 9, residual " + num(residual_norm(A, R.x, b)));
        for (std::size_t bad : {3, 6, 7}) {
            Vector bb = b;
            bb[bad] += 1;
            const TwoStepResult I = solve_two_step(A, bb);
            check(!I.compatible && I.failed_row == bad - bad % 2, "incompatible row " + std::to_string(bad) + " detected in its pair");
        }
        TwoStepOptions o;
        o.variant = TwoStepVariant::RankTwo;
        check(solve_two_step(A, b, o).breakdown, "rank-two variant: dependent rows reported as breakdown");
        o.pivot = TwoStepPivot::MaxMinor;
        check(solve_two_step(A, b, o).breakdown, "the same with the maximum minor");
        // more equations than unknowns, compatible
        const Matrix T = random_matrix(15, 6, 9);
        const Vector xs = random_vector(6, 10);
        const TwoStepResult O = solve_two_step(T, matvec(T, xs));
        check(O.compatible && O.rank == 6 && max_abs_diff(O.x, xs) < 1e-10, "15 x 6 compatible system");
    }
    // ---- (7) operation count: n m^2 - 2/3 m^3 + lower order (ASA17, Remark 5.1) -------------------
    {
        const std::size_t n = 200;
        const Matrix A = random_matrix(n, n, 11);
        TwoStepOptions o;
        for (TwoStepVariant v : {TwoStepVariant::TwoRankOne, TwoStepVariant::RankTwo}) {
            o.variant = v;
            const double N = solve_two_step(A, random_vector(n, 12), o).multiplications / (double(n) * n * n);
            check(N > 1.0 / 3 && N < 1.0 / 3 + 0.05, "n = 200: " + num(N) + " n^3 multiplications (theory 1/3 + O(1/n))");
        }
    }
    // ---- (8) one residual much smaller than the other: scaling against rotation -------------------
    {
        const std::size_t n = 30;
        const Matrix A = well_conditioned(n, 13);
        for (std::size_t small : {0, 1}) {             // which equation of the first pair is nearly satisfied
            Vector b = random_vector(n, 14);
            b[small] = 1e-10;
            const Vector xs = ref::lu_solve(A, b);
            TwoStepOptions o;
            o.variant = small == 0 ? TwoStepVariant::RankTwo : TwoStepVariant::TwoRankOne;
            const double rot = max_abs_diff(solve_two_step(A, b, o).x, xs);
            o.scaling = PairScaling::Residuals;
            const double sca = max_abs_diff(solve_two_step(A, b, o).x, xs);
            check(rot < 1e-12 && sca > 1e3 * rot, std::string(small == 0 ? "AMP04" : "ASA17") +
                      ", residual ratio 1e-10: error " + num(sca) + " with the scaling of the paper, " + num(rot) + " with the rotation");
        }
    }
    return finish();
}
