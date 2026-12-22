// test_linear_inequalities.cpp - systems A x = b, C x <= d (MCM07).  No reference solver is needed:
// a "feasible" answer is checked by substituting x, an "infeasible" one by checking the certificate.
#include "testing.hpp"
using namespace absla;
using namespace testing;
using Status = InequalityResult::Status;
using Stage = InequalityOptions::StageTwo;

// The error of a certificate:  |A^T y + C^T lambda|, relative to the largest of its terms.  The value
// b^T y + d^T lambda is compared with rounding too, because a "proof" with value -1e-17 proves nothing.
static bool proves(const InequalityResult& r, const Matrix& A, const Vector& b, const Matrix& C, const Vector& d) {
    if (r.y.size() != A.rows || r.lambda.size() != C.rows) return false;
    const std::size_t n = std::max(A.cols, C.cols);
    Vector sum(n, 0.0), size(n, 0.0);
    double value = 0, terms = 0;
    auto take = [&](const double* row, double rhs, double w) {
        for (std::size_t j = 0; j < n; ++j) sum[j] += w * row[j], size[j] += std::fabs(w * row[j]);
        value += w * rhs, terms += std::fabs(w * rhs);
    };
    for (std::size_t i = 0; i < A.rows; ++i) take(A.row(i), b[i], r.y[i]);
    for (std::size_t i = 0; i < C.rows; ++i) {
        if (r.lambda[i] < 0) return false;
        take(C.row(i), d[i], r.lambda[i]);
    }
    // One scale for all the columns: a column may contain only weights that are rounding errors.
    const double scale = *std::max_element(size.begin(), size.end());
    for (std::size_t j = 0; j < n; ++j) if (std::fabs(sum[j]) > 1e-12 * scale) return false;
    return value < -1e-9 * terms;
}
static bool solves(const InequalityResult& r, const Matrix& A, const Vector& b, const Matrix& C, const Vector& d) {
    if (r.x.size() != std::max(A.cols, C.cols)) return false;
    double e = 0, s = 1;
    for (double v : r.x) s = std::max(s, std::fabs(v));
    for (std::size_t i = 0; i < A.rows; ++i) e = std::max(e, std::fabs(dot(A.row(i), r.x.data(), A.cols) - b[i]));
    for (std::size_t i = 0; i < C.rows; ++i) e = std::max(e, dot(C.row(i), r.x.data(), C.cols) - d[i]);
    return e <= 1e-8 * s;
}
// Both variants of stage two must give the expected status, with its proof.
static void both(const std::string& name, const Matrix& A, const Vector& b, const Matrix& C, const Vector& d, Status expected) {
    for (Stage stage : {Stage::ActiveSet, Stage::ParallelBlocks}) {
        InequalityOptions opt;
        opt.stage_two = stage;
        const InequalityResult r = solve_linear_inequalities(A, b, C, d, opt);
        const bool good = r.status == expected && (expected == Status::Feasible ? solves(r, A, b, C, d) : proves(r, A, b, C, d));
        check(good, name + (stage == Stage::ActiveSet ? ", active set (" : ", blocks (") + std::to_string(r.steps) + " steps)");
    }
}
static Matrix rows(std::size_t n, const std::vector<double>& v) {
    Matrix M(v.size() / n, n);
    M.data = v;
    return M;
}

int main() {
    const Matrix none2(0, 2), none3(0, 3);

    // 1. The Huang Abaffian with rows added and removed is the projector on the null space of the rows.
    {
        const std::size_t n = 8;
        const Matrix A = random_matrix(40, n, 1);
        detail::HuangRows h(n);
        std::vector<std::size_t> held;
        double worst = 0;
        std::mt19937 rng(2);
        for (std::size_t s = 0; s < 400; ++s) {
            if (held.size() == n || (!held.empty() && rng() % 2)) {
                const std::size_t r = rng() % held.size();
                h.remove(r);
                held.erase(held.begin() + static_cast<std::ptrdiff_t>(r));
            } else {
                const std::size_t i = rng() % A.rows;
                if (std::find(held.begin(), held.end(), i) != held.end()) continue;
                if (h.add(A.row(i), 1e-10)) held.push_back(i);
            }
            Vector v = random_vector(n, 1000 + static_cast<unsigned>(s)), c;
            const Vector v0 = v;
            h.project(v, c);
            for (std::size_t i : held) worst = std::max(worst, std::fabs(dot(A.row(i), v.data(), n)));   // A H v = 0
            const Vector mu = h.combination(c);              // v0 - H v = A^T mu
            for (std::size_t j = 0; j < n; ++j) {
                double t = v0[j] - v[j], size = 1;
                for (std::size_t i = 0; i < held.size(); ++i)
                    t -= mu[i] * A(held[i], j), size = std::max(size, std::fabs(mu[i]));
                worst = std::max(worst, std::fabs(t) / size);
            }
        }
        check(worst < 1e-10, "Huang Abaffian after 400 random additions and removals (" + num(worst) + ")");
    }

    // 2. The counterexample to the published stopping rule (see the header).
    {
        const Matrix C = rows(2, {2, -1, -1, 2});
        const Vector d = {-1, -1};
        // At q = 0 both coordinates separately are at a minimum of f, with f = 1 > 0 ...
        const Vector values = {1, 1};
        bool stuck = true;
        for (std::size_t j = 0; j < 2; ++j) {
            Matrix g(2, 1);
            g(0, 0) = C(0, j), g(1, 0) = C(1, j);
            const detail::MinimaxResult r = detail::minimize_max(g, values, 100);
            stuck = stuck && r.status == detail::MinimaxResult::Status::Minimum && r.value == 1.0;
        }
        check(stuck, "counterexample: q = 0 is a minimum along each coordinate, with f = 1");
        // ... yet the system has solutions.
        both("counterexample: solved", none2, {}, C, d, Status::Feasible);
    }

    // 3. Small cases with a known answer.
    both("x <= 1 and x >= 1: a set without interior", none2, {}, rows(2, {1, 0, -1, 0}), {1, -1}, Status::Feasible);
    both("x <= 1 and x >= 1.001", none2, {}, rows(2, {1, 0, -1, 0}), {1, -1.001}, Status::Infeasible);
    both("incompatible equations", rows(2, {1, 1, 2, 2}), {1, 3}, rows(2, {1, 0}), {0}, Status::Infeasible);
    both("equations that fix an inequality, violated", rows(3, {1, 1, 0}), {2}, rows(3, {0, 0, 1, 3, 3, 0}), {5, 5}, Status::Infeasible);
    both("equations that fix an inequality, satisfied", rows(3, {1, 1, 0}), {2}, rows(3, {0, 0, 1, 3, 3, 0}), {-5, 6}, Status::Feasible);
    both("one point only, satisfied", rows(2, {1, 0, 0, 1}), {1, 2}, rows(2, {1, 1}), {3}, Status::Feasible);
    both("one point only, violated", rows(2, {1, 0, 0, 1}), {1, 2}, rows(2, {1, 1}), {2.9}, Status::Infeasible);
    both("no inequalities", rows(2, {1, 1}), {1}, none2, {}, Status::Feasible);
    both("a zero row, satisfied", none2, {}, rows(2, {0, 0, 1, 1}), {0, -4}, Status::Feasible);
    both("a zero row, impossible", none2, {}, rows(2, {0, 0, 1, 1}), {-1, 4}, Status::Infeasible);
    // Two almost opposite gradients: the solutions exist, but only far away (x2 <= -2e7).
    both("almost opposite inequalities", none2, {}, rows(2, {1, 0, -1, 1e-7}), {-1, -1}, Status::Feasible);
    both("rows of very different size", none2, {}, rows(2, {1e6, 0, -1e-6, 0, 0, 1e3}), {1e6, -1e-7, -1}, Status::Feasible);

    // 4. Random systems with more inequalities than unknowns, equations and a redundant equation.
    for (unsigned seed = 0; seed < 6; ++seed) {
        const std::size_t n = 12 + 6 * seed, m = 2 + seed, k = 4 * n;
        Matrix A = random_matrix(m + 1, n, 100 + seed), C = random_matrix(k, n, 200 + seed);
        for (std::size_t j = 0; j < n; ++j) A(m, j) = A(0, j) - 2 * A(1, j);
        Vector x = random_vector(n, 300 + seed), b = matvec(A, x), d = matvec(C, x);
        const Vector room = random_vector(k, 400 + seed);
        for (std::size_t i = 0; i < k; ++i) d[i] += 0.05 * std::max(0.0, room[i]);   // half of the slacks are 0
        const std::string tag = "random n=" + std::to_string(n);
        both(tag + ", feasible", A, b, C, d, Status::Feasible);
        // The last inequality becomes minus a positive combination of others: slightly impossible.
        double rhs = -1e-3;
        for (std::size_t j = 0; j < n; ++j) C(k - 1, j) = A(1, j) - C(0, j) - 2 * C(1, j) - C(2, j);
        rhs += b[1] - d[0] - 2 * d[1] - d[2];
        d[k - 1] = rhs;
        both(tag + ", infeasible by 1e-3", A, b, C, d, Status::Infeasible);
    }

    // 5. Small integer data: very degenerate, with ties and repeated rows.  The answer is not known in
    //    advance, but each one comes with its proof, and the two variants must agree.
    {
        std::mt19937 rng(7);
        std::size_t proved = 0, feasible = 0, agree = 0;
        const std::size_t cases = 3000;
        for (std::size_t t = 0; t < cases; ++t) {
            const std::size_t n = 2 + rng() % 5, k = 1 + rng() % 16, m = rng() % 3;
            Matrix A(m, n), C(k, n);
            Vector b(m), d(k);
            for (double& v : A.data) v = static_cast<double>(rng() % 5) - 2;
            for (double& v : C.data) v = static_cast<double>(rng() % 5) - 2;
            for (double& v : b) v = static_cast<double>(rng() % 5) - 2;
            for (double& v : d) v = static_cast<double>(rng() % 5) - 2;
            Status s[2];
            for (int stage = 0; stage < 2; ++stage) {
                InequalityOptions opt;
                opt.stage_two = stage ? Stage::ParallelBlocks : Stage::ActiveSet;
                opt.blocks = 2;
                const InequalityResult r = solve_linear_inequalities(A, b, C, d, opt);
                s[stage] = r.status;
                proved += r.ok() ? solves(r, A, b, C, d) : r.status == Status::Infeasible && proves(r, A, b, C, d);
            }
            agree += s[0] == s[1];
            feasible += s[0] == Status::Feasible;
        }
        check(proved == 2 * cases, "3000 integer systems: every answer is proved (" + std::to_string(proved) + " of 6000)");
        check(agree == cases, "3000 integer systems: the two variants agree");
        check(feasible > cases / 5 && feasible < 4 * cases / 5, "3000 integer systems: both answers occur (" + std::to_string(feasible) + " feasible)");
    }

    // 6. A x = b, x >= 0.
    {
        const Matrix A = random_matrix(8, 30, 51);
        Vector x = random_vector(30, 52);
        for (double& v : x) v = std::max(v, 0.0);
        const Vector b = matvec(A, x);
        const InequalityResult r = find_nonnegative_solution(A, b);
        check(r.ok() && *std::min_element(r.x.begin(), r.x.end()) > -1e-9 && residual_norm(A, r.x, b) < 1e-9, "A x = b, x >= 0: solution found");
        Matrix B = A;
        for (std::size_t j = 0; j < 30; ++j) B(0, j) = std::fabs(B(0, j));   // positive row, negative right-hand side
        Vector bb = b;
        bb[0] = -0.01;
        const InequalityResult s = find_nonnegative_solution(B, bb);
        bool farkas = s.status == Status::Infeasible && dot(bb, s.y) < 0;
        if (farkas) for (double v : matTvec(B, s.y)) farkas = farkas && v > -1e-9;
        check(farkas, "A x = b, x >= 0 impossible: A^T y >= 0 and b^T y < 0");
    }

    // 7. Where both apply, the point is described by the explicit solution (ESM04).
    {
        const Matrix C = random_matrix(6, 9, 61);
        const Vector d = random_vector(6, 62);
        const InequalityResult r = solve_linear_inequalities(C, d);
        const ExplicitPolyhedron s = explicit_solution(C, d);
        Vector gamma = matvec(C, r.x);
        for (std::size_t i = 0; i < 6; ++i) gamma[i] = d[i] - gamma[i];
        const Vector p = s.point(gamma);
        Vector diff(9);
        for (std::size_t j = 0; j < 9; ++j) diff[j] = r.x[j] - p[j];
        check(r.ok() && norm(matvec(C, diff)) < 1e-11, "the point found is in the explicit description");
    }
    return finish();
}
