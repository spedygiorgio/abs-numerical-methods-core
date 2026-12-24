// test_sparse_secant.cpp - quasi-Newton updates with sparsity and symmetry (Spedicato, Zhao 1993) and the sparse minimiser.
#include "absla/sparse_secant.hpp"
#include "testing.hpp"

using namespace absla;
using namespace testing;

namespace {

std::mt19937 rng(1993);
double uniform(double lo = -1, double hi = 1) { return std::uniform_real_distribution<double>(lo, hi)(rng); }

// Random symmetric pattern with the diagonal, and random values.  Values may be zero: they are stored all the same.
SparseMatrix random_symmetric(std::size_t n, double density) {
    Matrix A(n, n);
    std::vector<char> in(n * n, 0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= i; ++j)
            if (i == j || uniform(0, 1) < density) in[i * n + j] = in[j * n + i] = 1, A(i, j) = A(j, i) = uniform();
    SparseMatrix S;
    S.rows = S.cols = n;
    S.row_ptr.assign(1, 0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j)
            if (in[i * n + j]) S.col.push_back(j), S.val.push_back(A(i, j));
        S.row_ptr.push_back(S.col.size());
    }
    return S;
}
SparseMatrix tridiagonal(std::size_t n) {
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    for (std::size_t i = 0; i < n; ++i) {
        t.emplace_back(i, i, 1.0);
        if (i) t.emplace_back(i, i - 1, 1.0), t.emplace_back(i - 1, i, 1.0);
    }
    return SparseMatrix::from_triplets(n, n, t);
}
// A step with some elements equal to zero.
Vector random_step(std::size_t n, double zeros) {
    Vector d(n);
    for (double& t : d) t = uniform(0, 1) < zeros ? 0.0 : uniform();
    return d;
}
double error(const SparseMatrix& B, const Vector& d, const Vector& y) {
    const Vector r = matvec(B, d);
    double e = 0;
    for (std::size_t i = 0; i < y.size(); ++i) e = std::max(e, std::fabs(r[i] - y[i]));
    return e;
}
double change(const SparseMatrix& A, const SparseMatrix& B) {
    double s = 0;
    for (std::size_t q = 0; q < A.nnz(); ++q) s += (A.val[q] - B.val[q]) * (A.val[q] - B.val[q]);
    return std::sqrt(s);
}
// Dense Cholesky on the rows not in `without`: an independent test of positive definiteness.
bool definite(const SparseMatrix& S, const std::vector<std::size_t>& without = {}) {
    const Matrix F = S.to_dense();
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < S.rows; ++i)
        if (std::find(without.begin(), without.end(), i) == without.end()) keep.push_back(i);
    const std::size_t n = keep.size();
    Matrix L(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            double v = F(keep[i], keep[j]);
            for (std::size_t k = 0; k < j; ++k) v -= L(i, k) * L(j, k);
            if (i == j && !(v > 0)) return false;
            L(i, j) = i == j ? std::sqrt(v) : v / L(j, j);
        }
    return true;
}

// (13) and (14): the row computed by the Huang algorithm on the equations "element = value", then d^T b = y.
void test_huang() {
    double worst = 0, projector = 0;
    for (int trial = 0; trial < 100; ++trial) {
        const std::size_t n = 2 + trial % 8;
        SparseMatrix J = SparseMatrix::from_dense(random_matrix(1, n, 100 + trial));
        const Vector start = J.val, d = random_step(n, 0.2), y{uniform()};
        SecantOptions opt;
        opt.fixed.assign(n, 0);
        std::vector<Vector> rows;
        Vector rhs;
        for (std::size_t j = 0; j < n; ++j)
            if (uniform() < 0) {
                opt.fixed[j] = 1;
                Vector e(n, 0.0);
                e[j] = 1;
                rows.push_back(e);
                J.val[j] = uniform();
                rhs.push_back(J.val[j]);
            }
        rows.push_back(d);
        rhs.push_back(y[0]);
        double free = 0;
        for (std::size_t j = 0; j < n; ++j) free += opt.fixed[j] ? 0 : d[j] * d[j];
        if (free == 0) continue;
        Matrix A(rows.size(), n);
        for (std::size_t i = 0; i < rows.size(); ++i) std::copy(rows[i].begin(), rows[i].end(), A.row(i));
        const Result h = solve(A, rhs, Method::Huang, {}, start);
        const SecantResult u = secant_update(J, d, y, opt);
        for (std::size_t j = 0; j < n; ++j) {
            worst = std::max(worst, std::fabs(h.x[j] - u.B.val[j]));
            for (std::size_t k = 0; k < n; ++k) {
                const double e = j == k && !opt.fixed[j], dd = opt.fixed[j] || opt.fixed[k] ? 0 : d[j] * d[k] / free;
                projector = std::max(projector, std::fabs(h.H(j, k) - (e - dd)));
            }
        }
    }
    check(worst < 1e-12, "formula (13) = the Huang algorithm on the conditions of a row, " + num(worst));
    check(projector < 1e-12, "formula (14) = its Abaffian, " + num(projector));
}

void test_general() {
    bool compatible = true, kept = true;
    double worst = 0, all = 0;
    for (int trial = 0; trial < 100; ++trial) {
        const std::size_t m = 1 + trial % 12, n = 1 + trial % 7;
        const SparseMatrix J = SparseMatrix::from_dense(random_matrix(m, n, trial), 0.4),
                           T = [&] { SparseMatrix t = J; for (double& v : t.val) v = uniform(); return t; }();
        const Vector d = random_step(n, 0.3), y = matvec(T, d);          // compatible: T is a solution
        SecantOptions opt;
        SparseMatrix start = J;
        for (std::size_t q = 0; q < J.nnz(); ++q) {
            opt.fixed.push_back(uniform() < -0.5);
            if (opt.fixed[q]) start.val[q] = T.val[q];
        }
        const SecantResult u = secant_update(start, d, y, opt);
        compatible = compatible && u.compatible;
        worst = std::max(worst, error(u.B, d, y));
        for (std::size_t q = 0; q < J.nnz(); ++q) kept = kept && (!opt.fixed[q] || u.B.val[q] == T.val[q]);
        // All the solutions are reached: from a solution the formula does not move.
        all = std::max(all, change(secant_update(T, d, y, opt).B, T));
    }
    check(compatible && worst < 1e-12 && kept, "general matrix: secant equation, prescribed elements, " + num(worst));
    check(all < 1e-12, "  every solution comes from some starting matrix");
    // The counterexample to Theorem 1.
    SparseMatrix J;
    J.rows = 1, J.cols = 2, J.row_ptr = {0, 1}, J.col = {0}, J.val = {5.0};
    const SecantResult u = secant_update(J, {0, 1}, {1});
    check(!u.compatible && u.failed_rows == std::vector<std::size_t>{0}, "  d* = 0 and y_i != 0: no solution, reported");
    check(secant_update(J, {0, 1}, {0}).compatible, "  d* = 0 and y_i = 0: nothing to do");
}

void test_symmetric() {
    bool symmetric = true, compatible = true, exact_failures = true, both = true, least = true;
    double worst = 0, reference = 0;
    int natural_fails = 0, impossible = 0;
    for (int trial = 0; trial < 300; ++trial) {
        const std::size_t n = 1 + trial % 12;
        const SparseMatrix B = random_symmetric(n, 0.3);
        SparseMatrix T = B;
        const std::vector<std::size_t> back = detail::transposed_entries(B);
        for (std::size_t q = 0; q < T.nnz(); ++q) T.val[q] = q <= back[q] ? uniform() : T.val[back[q]];
        const Vector d = random_step(n, 0.5);
        Vector y = matvec(T, d);
        const SecantResult u = symmetric_secant_update(B, d, y), v = least_change_secant_update(B, d, y);
        compatible = compatible && u.compatible && v.compatible;
        worst = std::max({worst, error(u.B, d, y), error(v.B, d, y)});
        for (std::size_t q = 0; q < B.nnz(); ++q) symmetric = symmetric && u.B.val[q] == u.B.val[back[q]] && v.B.val[q] == v.B.val[back[q]];
        least = least && change(v.B, B) <= change(u.B, B) * (1 + 1e-9) + 1e-12;
        SecantOptions given;
        given.order = SecantOrder::Given;
        natural_fails += !symmetric_secant_update(B, d, y, given).compatible;
        // The least change, computed by a dense method: unknowns b_ij (i <= j), weight sqrt 2 off the diagonal, minimum norm.
        std::vector<std::size_t> unknown;
        std::vector<std::size_t> row_of(B.nnz());
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t q = B.row_ptr[i]; q < B.row_ptr[i + 1]; ++q) {
                row_of[q] = i;
                if (i <= B.col[q]) unknown.push_back(q);
            }
        Matrix A(n, unknown.size());
        for (std::size_t k = 0; k < unknown.size(); ++k) {
            const std::size_t q = unknown[k], i = row_of[q], j = B.col[q];
            const double w = i == j ? 1.0 : std::sqrt(0.5);
            A(i, k) += w * d[j];
            if (i != j) A(j, k) += w * d[i];
        }
        Vector r = matvec(B, d);
        for (std::size_t i = 0; i < n; ++i) r[i] = y[i] - r[i];
        const Result h = solve(A, r, Method::ModifiedHuang);
        reference = std::max(reference, std::fabs(norm(h.x) - change(v.B, B)));
        // A row that sees only zeros of d, with y_i != 0: the one case without solution.
        std::vector<std::size_t> expected;
        for (std::size_t i = 0; i < n; ++i) {
            bool sees = false;
            for (std::size_t q = B.row_ptr[i]; q < B.row_ptr[i + 1]; ++q) sees = sees || d[B.col[q]] != 0;
            if (!sees && uniform() < 0) y[i] = 1, expected.push_back(i);
        }
        impossible += !expected.empty();
        SecantResult w = symmetric_secant_update(B, d, y);
        std::sort(w.failed_rows.begin(), w.failed_rows.end());
        exact_failures = exact_failures && w.failed_rows == expected;
        both = both && least_change_secant_update(B, d, y).failed_rows.size() == expected.size();
    }
    check(compatible && worst < 1e-9, "symmetric: a solution whenever there is one, " + num(worst));
    check(symmetric, "  exactly symmetric");
    check(natural_fails > 20, "  in the natural order it is missed in " + std::to_string(natural_fails) + " cases of 300");
    check(exact_failures && both && impossible > 20, "  impossible rows reported, " + std::to_string(impossible) + " cases");
    check(least && reference < 1e-8, "least change: the minimum norm computed by modified Huang, " + num(reference));
    // The 2 x 2 example of the header.
    const SparseMatrix F = SparseMatrix::from_triplets(2, 2, {{0, 0, 1.0}, {0, 1, 2.0}, {1, 0, 2.0}, {1, 1, 1.0}});
    SecantOptions given;
    given.order = SecantOrder::Given;
    check(!symmetric_secant_update(F, {1, 0}, {1, 1}, given).compatible && symmetric_secant_update(F, {1, 0}, {1, 1}).compatible,
          "  d = (1,0), y = (1,1)");
    bool thrown = false;
    SparseMatrix G = F;
    G.row_ptr = {0, 2, 3}, G.col = {0, 1, 1}, G.val = {1, 1, 1};
    try {
        symmetric_secant_update(G, {1, 1}, {1, 1});
    } catch (const std::invalid_argument&) {
        thrown = true;
    }
    check(thrown, "  pattern not symmetric: refused");
    check(symmetric_secant_update(SparseMatrix{}, {}, {}).compatible && least_change_secant_update(F, {0, 0}, {0, 0}).compatible,
          "  no unknowns, zero step");
}

void test_definite() {
    // The example of the paper, (19): b_33 = -3 whatever the free elements are.
    std::vector<std::tuple<std::size_t, std::size_t, double>> t{{0, 0, 1.}, {0, 1, 1.}, {1, 0, 1.}, {1, 1, 1.}, {2, 2, 1.}, {3, 3, 1.}};
    SparseMatrix E = SparseMatrix::from_triplets(4, 4, t);
    const Vector d{1, 1, 1, 4}, y{3, 2, -3, 20};
    const SecantResult e = symmetric_secant_update(E, d, y);
    const Matrix M = e.B.to_dense();
    check(std::fabs(M(0, 0) + M(0, 1) - 3) + std::fabs(M(1, 1) + M(0, 1) - 2) + std::fabs(M(2, 2) + 3) + std::fabs(M(3, 3) - 5) < 1e-13,
          "example (19) of the paper");
    SparseMatrix copy = e.B;
    check(!make_definite(copy, d), "  it cannot be made positive definite");

    // The quasi definite update: one row to leave out at most, on connected patterns with d_i != 0.
    bool one = true, rest = true, secant = true, made = true;
    int indefinite = 0, corrected = 0;
    for (int trial = 0; trial < 200; ++trial) {
        const std::size_t n = 2 + trial % 6;                 // few unknowns: the elements grow exponentially with n
        SparseMatrix B = tridiagonal(n);
        const std::vector<std::size_t> back = detail::transposed_entries(B);
        for (std::size_t q = 0; q < B.nnz(); ++q) B.val[q] = q <= back[q] ? uniform() : B.val[back[q]];
        Vector s(n), z(n);
        for (double& v : s) v = uniform(0.1, 1) * (uniform() < 0 ? -1 : 1);
        for (double& v : z) v = uniform();
        SecantOptions opt;
        opt.quasi_definite = true;
        opt.order = SecantOrder::Tree;
        const SecantResult q = symmetric_secant_update(B, s, z, opt);
        one = one && q.compatible && q.indefinite_rows.size() <= 1;
        rest = rest && definite(q.B, q.indefinite_rows);
        double size = 1;
        for (double v : q.B.val) size = std::max(size, std::fabs(v));
        secant = secant && error(q.B, s, z) < 1e-12 * size;
        indefinite += !q.indefinite_rows.empty();
        // With d^T y > 0 the whole matrix can be made definite.
        if (dot(s, z) < 0)
            for (double& v : z) v = -v;
        SparseMatrix W = symmetric_secant_update(B, s, z).B;
        corrected += !definite(W);
        // The size needed grows like |y|^2 / (d^T y): leave out the extreme cases.
        if (dot(s, z) < 0.05 * norm(s) * norm(z)) continue;
        made = made && make_definite(W, s) && definite(W);
        size = 1;
        for (double v : W.val) size = std::max(size, std::fabs(v));
        made = made && error(W, s, z) < 1e-12 * size;
    }
    check(one && secant, "quasi definite: secant equation, one row at most left out");
    check(rest && indefinite > 20, "  without it the matrix is positive definite (" + std::to_string(indefinite) + " cases)");
    check(made && corrected > 50, "make_definite: definite, same secant equation (" + std::to_string(corrected) + " cases)");

    // The growing factorization solves a system, with fill.
    SparseMatrix P = random_symmetric(40, 0.1);
    for (std::size_t i = 0; i < 40; ++i)
        for (std::size_t q = P.row_ptr[i]; q < P.row_ptr[i + 1]; ++q)
            if (P.col[q] == i) P.val[q] = 40;
    GrowingCholesky L(40);
    for (std::size_t k = 0; k < 40; ++k) {
        const std::size_t i = (k * 7) % 40;                 // any order of the rows
        L.accept(40 - L.start(P, i));
    }
    const Vector b = random_vector(40, 5);
    check(error(P, L.solve(b), b) < 1e-13 && is_positive_definite(P), "Cholesky one row at a time");
}

// f = sum 100 (x_{i+1} - x_i^2)^2 + (1 - x_i)^2.
double rosenbrock(const Vector& x, Vector& g) {
    double f = 0;
    std::fill(g.begin(), g.end(), 0.0);
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        const double a = x[i + 1] - x[i] * x[i], b = 1 - x[i];
        f += 100 * a * a + b * b;
        g[i + 1] += 200 * a;
        g[i] += -400 * a * x[i] - 2 * b;
    }
    return f;
}

void test_minimize() {
    for (const SparseHessian h : {SparseHessian::Differences, SparseHessian::LeastChange, SparseHessian::Explicit})
        for (const bool differences : {true, false}) {
            if (h == SparseHessian::Differences && !differences) continue;
            SparseMinimizeOptions opt;
            opt.hessian = h;
            opt.start_from_differences = differences;
            const SparseMinimizeResult r = minimize_sparse(rosenbrock, tridiagonal(30), Vector(30, -1.0), opt);
            double e = 0;
            for (double v : r.x) e = std::max(e, std::fabs(v - 1));
            check(r.status == SparseMinimizeStatus::Converged && e < 1e-3 && r.groups == 3,
                  "chained Rosenbrock, n = 30, method " + std::to_string(int(h)) + (differences ? "" : ", B = I") + ": " +
                      std::to_string(r.evaluations) + " evaluations");
        }
    // Quadratic functions: the exact Hessian, one or two steps.
    SparseMinimizeOptions opt;
    opt.hessian = SparseHessian::Differences;
    const auto quadratic = [](const Vector& x, Vector& g) {
        double f = 0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            g[i] = 4 * x[i] - 1 - (i ? x[i - 1] : 0) - (i + 1 < x.size() ? x[i + 1] : 0);
            f += 0.5 * x[i] * (g[i] - 1);
        }
        return f;
    };
    const SparseMinimizeResult q = minimize_sparse(quadratic, tridiagonal(50), Vector(50, 0.0), opt);
    check(q.status == SparseMinimizeStatus::Converged && q.iterations <= 6, "quadratic: " + std::to_string(q.iterations) + " iterations");
    // Not bounded below, not defined somewhere, not defined at the start.
    const auto linear = [](const Vector& x, Vector& g) { return g[0] = 1, x[0]; };
    opt.max_iter = 50;
    check(minimize_sparse(linear, tridiagonal(1), {0.0}, opt).status == SparseMinimizeStatus::IterationLimit, "no minimum: iteration limit");
    const auto barrier = [](const Vector& x, Vector& g) { return g[0] = 1 - 1 / x[0], x[0] - std::log(x[0]); };
    const SparseMinimizeResult b = minimize_sparse(barrier, tridiagonal(1), {20.0});
    check(b.status == SparseMinimizeStatus::Converged && std::fabs(b.x[0] - 1) < 1e-6, "x - log x from 20: the points outside are refused");
    check(minimize_sparse(barrier, tridiagonal(1), {-1.0}).status == SparseMinimizeStatus::Undefined, "  from -1: undefined");
}

}  // namespace

int main() {
    test_huang();
    test_general();
    test_symmetric();
    test_definite();
    test_minimize();
    return finish();
}
