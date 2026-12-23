// test_truncated.cpp - truncated ABS methods (truncated.hpp): the classical iterative methods at one end of the scale, the
// direct ABS methods at the other.
#include "testing.hpp"
using namespace absla;
using namespace testing;
using namespace absla::params;
using absla::problems::poisson2d;

namespace {

double distance(const Vector& a, const Vector& b) {
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s = std::max(s, std::fabs(a[i] - b[i]));
    return s;
}
// One sweep of the classical methods, written from their textbook definition.
void gauss_seidel(const Matrix& A, const Vector& b, Vector& x) {
    for (std::size_t i = 0; i < A.rows; ++i) {
        double s = b[i];
        for (std::size_t j = 0; j < A.cols; ++j)
            if (j != i) s -= A(i, j) * x[j];
        x[i] = s / A(i, i);
    }
}
void kaczmarz(const Matrix& A, const Vector& b, Vector& x) {
    for (std::size_t i = 0; i < A.rows; ++i) {
        double s = b[i], q = 0;
        for (std::size_t j = 0; j < A.cols; ++j) s -= A(i, j) * x[j], q += A(i, j) * A(i, j);
        for (std::size_t j = 0; j < A.cols; ++j) x[j] += s / q * A(i, j);
    }
}
void de_la_garza(const Matrix& A, const Vector& b, Vector& x) {     // minimises ||A x - b|| along one unknown at a time
    for (std::size_t j = 0; j < A.cols; ++j) {
        double s = 0, q = 0;
        for (std::size_t i = 0; i < A.rows; ++i) {
            double r = b[i];
            for (std::size_t k = 0; k < A.cols; ++k) r -= A(i, k) * x[k];
            s += A(i, j) * r, q += A(i, j) * A(i, j);
        }
        x[j] += s / q;
    }
}

struct Member {
    const char* name;
    TruncatedMember member;
    void (*classical)(const Matrix&, const Vector&, Vector&);
    Parameters direct;
};
const Member members[] = {{"implicit LU", TruncatedMember::ImplicitLu, gauss_seidel, implicit_lu()},
                          {"Huang", TruncatedMember::Huang, kaczmarz, huang()},
                          {"Huang unscaled", TruncatedMember::HuangUnscaled, kaczmarz, huang()},
                          {"implicit QR", TruncatedMember::ImplicitQr, de_la_garza, implicit_qr()}};

Matrix dominant(std::size_t m, std::size_t n, unsigned seed) {
    Matrix A = random_matrix(m, n, seed);
    for (std::size_t i = 0; i < std::min(m, n); ++i) A(i, i) += 4;
    return A;
}

void test_extremes() {
    for (const Member& M : members) {
        const std::size_t n = 12, m = M.member == TruncatedMember::ImplicitLu ? n : M.member == TruncatedMember::ImplicitQr ? 17 : 9;
        const Matrix A = dominant(m, n, 3);
        const Vector b = random_vector(m, 4), start = random_vector(n, 5);
        TruncatedOptions o;
        o.tol = 0;
        double worst = 0;
        Vector x = start;
        for (o.max_sweeps = 1; o.max_sweeps <= 10; ++o.max_sweeps) {
            M.classical(A, b, x);
            worst = std::max(worst, distance(solve_truncated(A, b, M.member, o, start).x, x));
        }
        check(worst < 1e-13, std::string(M.name) + ", memory 1: the classical method, difference " + num(worst));

        o.max_sweeps = 1;
        o.memory = 100;
        const GenericResult full = solve_generic(A, b, M.direct, {}, start, M.member == TruncatedMember::ImplicitQr ? n : 0);
        const TruncatedResult r = solve_truncated(A, b, M.member, o, start);
        check(distance(r.x, full.x) < 1e-12, std::string(M.name) + ", full memory: the direct method after one sweep, difference " + num(distance(r.x, full.x)));
    }
}

// After a step with memory K the last K equations are satisfied (LU and Huang unscaled).
void test_window() {
    const std::size_t n = 20, K = 6;
    const Matrix A = dominant(n, n, 7);
    const Vector b = random_vector(n, 8);
    for (int k : {0, 2}) {
        TruncatedOptions o;
        o.memory = K;
        o.max_sweeps = 1;
        const Vector r = matvec(A, solve_truncated(A, b, members[k].member, o).x);
        double inside = 0, outside = 0;
        for (std::size_t i = 0; i < n; ++i) (i + K >= n ? inside : outside) = std::max(i + K >= n ? inside : outside, std::fabs(r[i] - b[i]));
        check(inside < 1e-13 && outside > 1e-6, std::string(members[k].name) + ", memory 6: the last 6 equations are satisfied, not the others");
    }
}

void test_convergence() {
    const SparseMatrix P = poisson2d(12);
    const Vector x = random_vector(P.cols, 9), b = matvec(P, x);
    for (const Member& M : members) {
        if (M.member == TruncatedMember::HuangUnscaled) continue;
        for (bool restart : {false, true}) {
            std::size_t before = 0;
            bool all = true;
            std::string text;
            for (std::size_t K : {1u, 4u, 16u, 64u}) {
                TruncatedOptions o;
                o.memory = K;
                o.restart = restart;
                const TruncatedResult r = solve_truncated(P, b, M.member, o);
                all = all && r.converged && distance(r.x, x) < 1e-3 && (before == 0 || r.sweeps <= before);
                before = r.sweeps;
                text += " " + std::to_string(r.sweeps);
            }
            check(all, std::string(M.name) + (restart ? ", restart" : ", truncation") + ", Poisson: sweeps with memory 1, 4, 16, 64:" + text);
        }
    }
    // The two forms of Huang are different for intermediate K: one reduces the error at every sweep, the other diverges.
    TruncatedOptions o;
    o.memory = 16;
    double previous = norm(x);
    bool monotone = true;
    for (o.max_sweeps = 1; o.max_sweeps <= 30; ++o.max_sweeps) {
        Vector e = solve_truncated(P, b, TruncatedMember::Huang, o).x;
        for (std::size_t i = 0; i < e.size(); ++i) e[i] -= x[i];
        monotone = monotone && norm(e) <= previous * (1 + 1e-12);
        previous = norm(e);
    }
    const TruncatedResult u = solve_truncated(P, b, TruncatedMember::HuangUnscaled, o);
    check(monotone && u.history.back() > 1, "memory 16: Huang reduces the error at every sweep, the unscaled form diverges");
}

void test_special_cases() {
    // Redundant equations: Huang with a large memory skips them and finds the solution of minimum norm.
    Matrix A = random_matrix(8, 10, 11);
    for (std::size_t j = 0; j < 10; ++j) A(5, j) = A(1, j) + 2 * A(3, j);
    const Vector b = matvec(A, random_vector(10, 12));
    TruncatedOptions o;
    o.memory = 30;
    const TruncatedResult r = solve_truncated(A, b, TruncatedMember::Huang, o);
    check(r.converged && r.sweeps == 1 && r.skipped == 1 && distance(r.x, least_squares_min_norm(A, b).x) < 1e-12, "redundant equation skipped, minimum norm");
    // Least squares with a residual that is not zero.
    const Matrix T = random_matrix(30, 6, 13);
    const Vector c = random_vector(30, 14);
    o.memory = 3;
    const TruncatedResult q = solve_truncated(T, c, TruncatedMember::ImplicitQr, o);
    check(q.converged && distance(q.x, least_squares_min_norm(T, c).x) < 1e-7, "implicit QR, incompatible system: least-squares solution");
    // A zero on the diagonal: Gauss-Seidel cannot use that equation.
    Matrix Z(2, 2);
    Z(0, 1) = Z(1, 0) = 1;
    o.memory = 1;
    const TruncatedResult z = solve_truncated(Z, {1, 2}, TruncatedMember::ImplicitLu, o);
    check(!z.converged && z.skipped == 2, "zero denominators: no convergence, and it says so");
    check(solve_truncated(A, Vector(8, 0.0), TruncatedMember::Huang).converged, "b = 0");
    int refused = 0;
    try { solve_truncated(A, b, TruncatedMember::ImplicitLu); } catch (const std::invalid_argument&) { ++refused; }
    o.memory = 0;
    try { solve_truncated(A, b, TruncatedMember::Huang, o); } catch (const std::invalid_argument&) { ++refused; }
    check(refused == 2, "wrong arguments refused");
}

}  // namespace

int main() {
    test_extremes();
    test_window();
    test_convergence();
    test_special_cases();
    return finish();
}
