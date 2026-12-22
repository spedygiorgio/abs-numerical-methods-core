// test_xia.cpp - Xia's symmetric ABS algorithm (xia.hpp) and the removal of an equation from the
// compact implicit LX (incremental.hpp).  Every formula used in the code is compared with its
// definition computed in an independent way.
#include "testing.hpp"
using namespace absla;
using namespace testing;

static double max_diff(const Matrix& A, const Matrix& B) { return max_abs_diff(A.data, B.data); }

static Matrix inverse(const Matrix& G) {
    Matrix X(G.rows, G.rows);
    for (std::size_t j = 0; j < G.rows; ++j) {
        const Vector c = ref::lu_solve(G, unit(G.rows, j));
        for (std::size_t i = 0; i < G.rows; ++i) X(i, j) = c[i];
    }
    return X;
}
// (8.7):  G^{-1} - G^{-1} A^T (A G^{-1} A^T)^{-1} A G^{-1}, from its definition.
static Matrix definition(const Matrix& G, const Matrix& A) {
    Matrix H = inverse(G);
    if (A.rows == 0) return H;
    const Matrix GA = matmul(H, transpose(A));
    const Matrix C = matmul(matmul(GA, inverse(matmul(A, GA))), transpose(GA));
    for (std::size_t i = 0; i < H.data.size(); ++i) H.data[i] -= C.data[i];
    return H;
}
static Matrix without_row(const Matrix& A, std::size_t k) {
    Matrix B(A.rows - 1, A.cols);
    for (std::size_t i = 0, r = 0; i < A.rows; ++i)
        if (i != k) std::copy(A.row(i), A.row(i) + A.cols, B.row(r++));
    return B;
}
static Vector minus(Vector v) {
    for (double& t : v) t = -t;
    return v;
}

static void test_symmetric_algorithm() {
    const std::size_t m = 5, n = 12;
    const Matrix G = spd_matrix(n, 1), A = random_matrix(m, n, 2);
    XiaAbaffian xia(G);
    for (std::size_t i = 0; i < m; ++i) xia.add_row(A.row(i));
    check(xia.rank() == m, "Xia: five independent rows accepted");
    check(max_diff(xia.abaffian(), definition(G, A)) < 1e-12, "Xia: H equals formula (8.7)");

    // The same algorithm in the general engine: H_1 = G^{-1}, z = w = a_i, dense Abaffian.
    const Vector b = random_vector(m, 3);
    const GenericResult gen = solve_generic(A, b, params::weighted_huang(inverse(G)));
    check(max_diff(xia.abaffian(), gen.H) < 1e-12, "Xia: H equals the dense Abaffian of solve_generic");
    double e = 0;
    for (std::size_t t = 0; t < m; ++t) {
        const Vector& p = gen.P[t];
        const double length = std::sqrt(dot(p, matvec(G, p)));   // normalised to p^T G p = 1
        double plus = 0, opposite = 0;
        for (std::size_t i = 0; i < n; ++i) {
            plus = std::max(plus, std::fabs(xia.J()(i, t) - p[i] / length));
            opposite = std::max(opposite, std::fabs(xia.J()(i, t) + p[i] / length));
        }
        e = std::max(e, std::min(plus, opposite));
    }
    check(e < 1e-12, "Xia: the first columns of J are the ABS search vectors, normalised");
    check(max_abs_diff(xia.particular_solution(b), gen.x) < 1e-12, "Xia: solution of least G-norm");
    const Matrix JGJ = matmul(transpose(xia.J()), matmul(G, xia.J()));
    check(max_diff(JGJ, Matrix::identity(n)) < 1e-12, "Xia: search vectors G-conjugate (9.9)");
    const Matrix AJ = matmul(A, xia.J());
    double low = 0;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) low = std::max(low, std::fabs(AJ(i, j) - (j <= i ? xia.R(j, i) : 0.0)));
    check(low < 1e-12, "Xia: A J = [L, 0] with L = R^T");

    Vector dep(n);
    for (std::size_t j = 0; j < n; ++j) dep[j] = 2 * A(0, j) - 3 * A(3, j);
    check(!xia.add_row(dep) && xia.rank() == m, "Xia: dependent row refused");

    XiaAbaffian huang(n);
    for (std::size_t i = 0; i < m; ++i) huang.add_row(A.row(i));
    check(max_diff(huang.abaffian(), solve_generic(A, b, params::huang()).H) < 1e-12, "G = I gives the Huang method");

    Matrix bad = G;
    bad(3, 3) = -1;
    bool thrown = false;
    try { XiaAbaffian no(bad); } catch (const std::domain_error&) { thrown = true; }
    check(thrown, "Xia: G not positive definite is reported");
}

static void test_removal() {
    const std::size_t m = 6, n = 11;
    const Matrix G = spd_matrix(n, 11), A = random_matrix(m, n, 12);
    double direct = 0, rank_one = 0, lagrange = 0, sign = 0;
    const Vector g = random_vector(n, 13);
    for (std::size_t k = 0; k < m; ++k) {
        XiaAbaffian xia(G);
        for (std::size_t i = 0; i < m; ++i) xia.add_row(A.row(i));
        double yy;
        const Vector u = xia.deletion_vector(k, yy);
        const Vector lambda = xia.multipliers(g);
        Matrix H = xia.abaffian();
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) H(i, j) += u[i] * u[j] / yy;
        xia.remove_row(k);
        const Matrix B = without_row(A, k);
        direct = std::max(direct, max_diff(xia.abaffian(), definition(G, B)));
        rank_one = std::max(rank_one, max_diff(H, definition(G, B)));
        const Vector v = matTvec(B, random_vector(m - 1, 14));     // g in the range of B^T
        lagrange = std::max(lagrange, max_abs_diff(xia.multipliers(v), random_vector(m - 1, 14)));
        // a_k^T H_new g = lambda_k / y^T y: the direction -H_new g leaves constraint k on the side
        // given by the sign of its multiplier.
        sign = std::max(sign, std::fabs(dot(A.row(k), xia.apply(g).data(), n) - lambda[k] / yy));
    }
    check(direct < 1e-11, "remove_row: H as if the row had never been there (all positions)");
    check(rank_one < 1e-11, "remove_row: the change of H is the rank-one matrix u u^T / y^T y");
    check(lagrange < 1e-11, "remove_row: multipliers of the other rows still right");
    check(sign < 1e-11, "remove_row: a_k^T H_new g = lambda_k / y^T y");
}

// Thousands of random changes: the errors must not build up.
static void test_long_sequence() {
    const std::size_t n = 20, m = 60;
    const Matrix G = spd_matrix(n, 21), A = random_matrix(m, n, 22);
    XiaAbaffian xia(G);
    IncrementalLX lx(n, 1e-10, 1e-8, true);
    std::vector<std::size_t> held;
    std::mt19937 rng(23);
    std::size_t changes = 0;
    for (int step = 0; step < 5000; ++step) {
        const std::size_t row = rng() % m;
        const bool in = std::find(held.begin(), held.end(), row) != held.end();
        if (!in && held.size() < n - 2) {
            const bool a = xia.add_row(A.row(row));
            const bool b = lx.add_equation(A.row(row), 0.0) == IncrementalLX::Status::Added;
            if (a && b) held.push_back(row), ++changes;
        } else if (!held.empty()) {
            const std::size_t k = rng() % held.size();
            xia.remove_row(k);
            lx.remove_equation(k);
            held.erase(held.begin() + static_cast<std::ptrdiff_t>(k));
            ++changes;
        }
    }
    Matrix W(held.size(), n);
    for (std::size_t i = 0; i < held.size(); ++i) std::copy(A.row(held[i]), A.row(held[i]) + n, W.row(i));
    check(changes > 4000 && xia.rank() == held.size() && lx.rank() == held.size(),
          "long sequence: " + std::to_string(changes) + " changes, " + std::to_string(held.size()) + " rows left");
    const double ex = max_diff(xia.abaffian(), definition(G, W));
    check(ex < 1e-10, "long sequence: Xia, error of H " + num(ex));
    const Matrix Z = lx.null_space();
    const double ez = held.empty() ? 0 : detail::max_abs(matmul(W, Z).data);
    check(Z.cols == n - held.size() && ez < 1e-9, "long sequence: implicit LX, |A Z| = " + num(ez));
}

static void test_lx_removal() {
    const std::size_t m = 7, n = 12;
    const Matrix A = random_matrix(m, n, 31);
    const Vector b = random_vector(m, 32);
    double null = 0, solution = 0, mult = 0, release = 0;
    bool ranks = true;
    for (std::size_t k = 0; k < m; ++k) {
        IncrementalLX s(n, 1e-10, 1e-8, true);
        for (std::size_t i = 0; i < m; ++i) s.add_equation(A.row(i), b[i]);
        const Vector u = s.release_direction(k), Au = matvec(A, u);
        release = std::max(release, max_abs_diff(Au, unit(m, k)));
        s.remove_equation(k);
        const Matrix B = without_row(A, k), Z = s.null_space();
        ranks = ranks && s.rank() == m - 1 && Z.cols == n - m + 1 && solve_implicit(Z, Vector(n, 0.0)).rank == Z.cols;
        null = std::max(null, detail::max_abs(matmul(B, Z).data));
        const Vector l = random_vector(m - 1, 33);
        mult = std::max(mult, max_abs_diff(s.multipliers(matTvec(B, l)), l));
        const Vector g = random_vector(n, 34), q = s.reduce(g);
        null = std::max(null, max_abs_diff(q, matTvec(Z, g)));
        null = std::max(null, max_abs_diff(s.expand(q), matvec(Z, q)));
        // Put another equation in its place: x must satisfy the new set.
        const Vector a = random_vector(n, 35);
        s.add_equation(a, 0.7);
        for (std::size_t i = 0; i < m; ++i)
            if (i != k) solution = std::max(solution, std::fabs(dot(A.row(i), s.x().data(), n) - b[i]));
        solution = std::max(solution, std::fabs(dot(a, s.x()) - 0.7));
    }
    check(ranks, "implicit LX, removal: null space one dimension larger, of full rank");
    check(null < 1e-11, "implicit LX, removal: A Z = 0 for the equations left; reduce and expand agree with Z");
    check(mult < 1e-11, "implicit LX, removal: multipliers of the equations left");
    check(release < 1e-11, "implicit LX: release_direction changes one equation only");
    check(solution < 1e-11, "implicit LX: replacing an equation gives the solution of the new system");
    bool thrown = false;
    IncrementalLX plain(n);
    plain.add_equation(A.row(0), b[0]);
    try { plain.remove_equation(0); } catch (const std::logic_error&) { thrown = true; }
    check(thrown, "implicit LX: removal without removable = true is refused");
}

static void test_bfgs() {
    const std::size_t m = 3, n = 9;
    Matrix G = spd_matrix(n, 41);
    const Matrix A = random_matrix(m, n, 42), T = spd_matrix(n, 43);
    XiaAbaffian xia(G);
    for (std::size_t i = 0; i < m; ++i) xia.add_row(A.row(i));
    for (unsigned it = 0; it < 4; ++it) {
        Vector w = random_vector(n, 50 + it);
        std::fill(w.begin(), w.begin() + m, 0.0);
        const Vector s = xia.apply_J(w), y = matvec(T, s), Gs = matvec(G, s);   // y^T s > 0
        const double sGs = dot(s, Gs), sy = dot(s, y);
        for (std::size_t i = 0; i < n; ++i)                        // textbook BFGS on G itself
            for (std::size_t j = 0; j < n; ++j) G(i, j) += y[i] * y[j] / sy - Gs[i] * Gs[j] / sGs;
        check(xia.bfgs_update(w, y), "BFGS: update accepted");
    }
    check(max_diff(xia.abaffian(), definition(G, A)) < 1e-10, "BFGS: H equals (8.7) with the updated G");
    xia.remove_row(1);                                             // R must still be right
    check(max_diff(xia.abaffian(), definition(G, without_row(A, 1))) < 1e-10, "BFGS: a row can be removed afterwards");
    Vector w(n, 0.0);
    w[n - 1] = 1;
    check(!xia.bfgs_update(w, minus(xia.apply_J(w))), "BFGS: negative curvature refused");
}

// The relations between the formulas of section 8 of the chapter.
static void test_section8() {
    const std::size_t m = 4, n = 10;
    const Matrix G = spd_matrix(n, 61), A = random_matrix(m, n, 62);
    const Vector g = random_vector(n, 63), b(m, 0.0);
    const Matrix H = solve_generic(A, b, params::weighted_huang(inverse(G))).H;
    const Vector p87 = matvec(definition(G, A), g);                // (8.7), Goldfarb-Idnani
    const Vector Hg = matvec(H, g);
    check(max_abs_diff(matTvec(H, Hg), p87) > 1e-3 * norm(p87), "(8.6), Z = I, is NOT (8.7) for Xia");
    check(max_abs_diff(matTvec(H, matvec(G, Hg)), p87) < 1e-12, "(8.8) with Z = G is (8.7) for Xia");
    // (8.19): minimum of the quadratic model over the null space.  U is any basis: here the one of
    // the implicit LX.  The result is again (8.7): the choice of the Abaffian does not matter.
    ImplicitOptions o;
    o.null_space = true;
    const Matrix U = solve_implicit(A, b, o).Z;
    const Vector q = ref::lu_solve(matmul(transpose(U), matmul(G, U)), matTvec(U, g));
    check(max_abs_diff(matvec(U, q), p87) < 1e-11, "(8.19) with the implicit LX basis is (8.7) too");
}

int main() {
    test_symmetric_algorithm();
    test_removal();
    test_long_sequence();
    test_lx_removal();
    test_bfgs();
    test_section8();
    return finish();
}
