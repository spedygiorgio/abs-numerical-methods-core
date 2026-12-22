// test_rank_one.cpp - general solution after a change of rank one of the matrix (Amini 2004):
// rank_one.hpp (any scaled ABS method, one change) and IncrementalLX::rank_one_update (many changes).
#include "testing.hpp"
using namespace absla;
using namespace testing;

using Update = IncrementalLX::UpdateStatus;

static Matrix plus_rank_one(Matrix A, const Vector& u, const Vector& v) {
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j) A(i, j) += u[i] * v[j];
    return A;
}
static Vector scaled(Vector v, double f) {
    for (double& t : v) t *= f;
    return v;
}
static double max_abs(const Matrix& A) {
    double e = 0;
    for (double t : A.data) e = std::max(e, std::fabs(t));
    return e;
}
// Rank by an independent method: Gaussian elimination with complete pivoting.
static std::size_t rank_of(Matrix A, double tol = 1e-9) {
    const double scale = std::max(max_abs(A), 1e-300);
    std::size_t k = 0;
    for (; k < std::min(A.rows, A.cols); ++k) {
        std::size_t p = k, q = k;
        for (std::size_t i = k; i < A.rows; ++i)
            for (std::size_t j = k; j < A.cols; ++j)
                if (std::fabs(A(i, j)) > std::fabs(A(p, q))) p = i, q = j;
        if (std::fabs(A(p, q)) <= tol * scale) break;
        for (std::size_t j = 0; j < A.cols; ++j) std::swap(A(k, j), A(p, j));
        for (std::size_t i = 0; i < A.rows; ++i) std::swap(A(i, k), A(i, q));
        for (std::size_t i = k + 1; i < A.rows; ++i) {
            const double f = A(i, k) / A(k, k);
            for (std::size_t j = k; j < A.cols; ++j) A(i, j) -= f * A(k, j);
        }
    }
    return k;
}
// x solves A1 x = b, the rows of H lie in Null(A1) and span ALL of it.
static bool is_general_solution(const Matrix& A1, const Vector& b, const RankOneSolution& r, double tol = 1e-9) {
    const std::size_t rank = rank_of(A1);
    return residual_norm(A1, r.x, b) < tol && max_abs(matmul(A1, transpose(r.H))) < tol && r.rank == rank &&
           rank_of(r.H) == A1.cols - rank;
}

// ---- rank_one.hpp ------------------------------------------------------------------------------------
static void test_every_method() {
    const std::size_t m = 5, n = 9;
    const Matrix A = random_matrix(m, n, 1);
    const Vector b = random_vector(m, 2), b2 = random_vector(m, 3), w = random_vector(m, 4);
    struct Case { const char* name; Parameters prm; };
    const Case methods[] = {{"implicit LU", params::implicit_lu()},
                            {"implicit LX", params::implicit_lu_pivot()},
                            {"Huang", params::huang()},
                            {"weighted Huang", params::weighted_huang(spd_matrix(n, 5))},
                            {"implicit QR (scaled class)", params::implicit_qr()}};
    for (const Case& c : methods) {
        const GenericResult first = solve_generic(A, b, c.prm);
        bool ok = first.compatible && !first.breakdown;
        for (RankOnePivot pivot : {RankOnePivot::Balanced, RankOnePivot::Paper}) {
            const Vector u = random_vector(m, 6), v = random_vector(n, 7);
            // generic v (case 2), v in the row space (case 1a), a row, a column, another right-hand side
            ok &= is_general_solution(plus_rank_one(A, u, v), b, solve_rank_one_revised(A, first, b, u, v, pivot));
            const Vector vr = matTvec(A, w);
            ok &= is_general_solution(plus_rank_one(A, u, vr), b, solve_rank_one_revised(A, first, b, u, vr, pivot));
            ok &= is_general_solution(plus_rank_one(A, unit(m, 2), v), b, solve_rank_one_revised(A, first, b, unit(m, 2), v, pivot));
            ok &= is_general_solution(plus_rank_one(A, u, unit(n, 3)), b, solve_rank_one_revised(A, first, b, u, unit(n, 3), pivot));
            ok &= is_general_solution(plus_rank_one(A, u, v), b2, solve_rank_one_revised(A, first, b2, u, v, pivot));
        }
        check(ok, std::string("general solution after a rank-one change, ") + c.name);
    }
    // The conjugate direction class needs a square, symmetric positive definite A.
    const Matrix S = spd_matrix(6, 8);
    const Vector c = random_vector(6, 9), u = random_vector(6, 10), v = random_vector(6, 11);
    for (const Parameters& prm : {params::abs_cholesky(), params::hestenes_stiefel()}) {
        const RankOneSolution r = solve_rank_one_revised(S, solve_generic(S, c, prm), c, u, v);
        check(max_abs_diff(r.x, ref::lu_solve(plus_rank_one(S, u, v), c)) < 1e-10, "square system, " + prm.name + ": equals LU");
    }
}

static void test_rank_changes() {
    const std::size_t m = 5, n = 9;
    const Matrix A = random_matrix(m, n, 21);
    const Vector w = random_vector(m, 22), b = random_vector(m, 23);
    // v = A^T w and w^T u = -1 make w^T (A + u v^T) = 0: the rows become dependent.
    const Vector v = matTvec(A, w), u0 = random_vector(m, 24), u = scaled(u0, -1.0 / dot(w, u0));
    const Matrix A1 = plus_rank_one(A, u, v);
    check(rank_of(A1) == m - 1, "(the test matrix loses one unit of rank)");
    GenericResult first = solve_generic(A, b, params::huang());
    check(solve_rank_one_revised(A, first, b, u, v).status == RankOneStatus::Incompatible,
          "case 1(c): no solution, reported");
    const Vector good = matvec(A1, random_vector(n, 25));       // a right-hand side with a solution
    const RankOneSolution r = solve_rank_one_revised(A, first, good, u, v);
    check(r.status == RankOneStatus::RankReduced && is_general_solution(A1, good, r), "case 1(b): rank reduced, n+1 generators");

    // Dependent rows in A: a change with u outside the range of A raises the rank.
    Matrix D = A;
    for (std::size_t j = 0; j < n; ++j) D(4, j) = D(0, j) - 2 * D(1, j);
    const Vector xs = random_vector(n, 26), bd = matvec(D, xs), vd = random_vector(n, 27);
    const GenericResult second = solve_generic(D, bd, params::huang());
    const Matrix D1 = plus_rank_one(D, u, vd);
    check(second.rank == 4 && is_general_solution(D1, bd, solve_rank_one_revised(D, second, bd, u, vd)),
          "dependent rows in A: the rank rises from 4 to 5");
    const Vector other = matvec(D1, xs);                         // solvable for D1, not for D
    check(is_general_solution(D1, other, solve_rank_one_revised(D, second, other, u, vd)),
          "dependent rows in A, right-hand side outside its range");
}

// v almost in the row space of A: s = H v is small but not zero.  A1 is well conditioned.
static void test_almost_dependent() {
    const std::size_t m = 5, n = 9;
    const Matrix A = random_matrix(m, n, 31);
    const Vector b = random_vector(m, 32), u = random_vector(m, 33), noise = random_vector(n, 34);
    Vector v = matTvec(A, random_vector(m, 35));
    for (std::size_t j = 0; j < n; ++j) v[j] += 1e-7 * noise[j];
    const GenericResult first = solve_generic(A, b, params::huang());
    const RankOneSolution paper = solve_rank_one_revised(A, first, b, u, v, RankOnePivot::Paper);
    const RankOneSolution ours = solve_rank_one_revised(A, first, b, u, v);
    const Matrix A1 = plus_rank_one(A, u, v);
    const double ep = residual_norm(A1, paper.x, b), eo = residual_norm(A1, ours.x, b);
    std::printf("      s = 1e-7: ||x|| paper %.1e, balanced %.1e;  residual paper %.1e, balanced %.1e\n",
                norm(paper.x), norm(ours.x), ep, eo);
    check(eo < 1e-13 && ep > 1e3 * eo && norm(paper.x) > 1e4 * norm(ours.x), "balanced pivot: no loss of digits, the zero test loses them");
    check(is_general_solution(A1, b, ours), "balanced pivot: still the general solution");
    IncrementalLX lx(n, 1e-10, 1e-8, true);
    for (std::size_t i = 0; i < m; ++i) lx.add_equation(A.row(i), b[i]);
    lx.rank_one_update(u, v);
    check(residual_norm(A1, lx.x(), b) < 1e-13 && max_abs(matmul(A1, lx.null_space())) < 1e-13,
          "implicit LX: no loss of digits either (" + num(residual_norm(A1, lx.x(), b)) + ")");
}

// ---- IncrementalLX::rank_one_update ---------------------------------------------------------------------
static IncrementalLX build(const Matrix& A, const Vector& b) {
    IncrementalLX lx(A.cols, 1e-10, 1e-8, true);
    for (std::size_t i = 0; i < A.rows; ++i) lx.add_equation(A.row(i), b[i]);
    return lx;
}
// Largest error over everything the class represents: A x = b, A Z = 0, A B^{-1} = I.
static double table_error(const IncrementalLX& lx, const Matrix& A, const Vector& b) {
    double e = residual_norm(A, lx.x(), b);
    const Matrix Z = lx.null_space();
    if (Z.cols) e = std::max(e, max_abs(matmul(A, Z)));
    for (std::size_t i = 0; i < A.rows; ++i)
        e = std::max(e, max_abs_diff(matvec(A, lx.release_direction(i)), unit(A.rows, i)));
    return lx.rank() == A.rows && Z.cols == A.cols - A.rows ? e : 1e300;
}

static void test_lx_updates() {
    for (std::size_t m : {std::size_t(1), std::size_t(5), std::size_t(12)}) {
        const std::size_t n = 12;
        Matrix A = random_matrix(m, n, 41);
        for (std::size_t i = 0; i < m; ++i) A(i, i) += 3;
        const Vector b = random_vector(m, 42);
        IncrementalLX lx = build(A, b);
        double e = 0;
        bool updated = true;
        for (unsigned k = 0; k < 30; ++k) {
            Vector u = random_vector(m, 100 + k), v = random_vector(n, 200 + k);
            if (k % 3 == 1) u = unit(m, k % m);                                  // a row changes
            if (k % 3 == 2) {                                                    // a column is replaced
                v = unit(n, k % n);
                for (std::size_t i = 0; i < m; ++i) u[i] += (i == k % n ? 3 : 0) - A(i, k % n);
            }
            updated &= lx.rank_one_update(u, v).status == Update::Updated;
            A = plus_rank_one(A, u, v);
            e = std::max(e, table_error(lx, A, b));
        }
        check(updated && e < 1e-9, "implicit LX, m = " + std::to_string(m) + " of 12: 30 updates, x, Z and B^-1 right (" + num(e) + ")");
    }
}

static void test_lx_singular_pivots() {
    // The change makes the pivot columns singular (sigma = 0): Sherman-Morrison cannot be used, but A1
    // has full rank, so another set of pivot columns must be found.
    const std::size_t m = 4, n = 7;
    const Matrix A = random_matrix(m, n, 51);
    const Vector b = random_vector(m, 52);
    const Vector w = random_vector(m, 53), u0 = random_vector(m, 54), u = scaled(u0, -1.0 / dot(w, u0));
    const std::vector<std::size_t> pivots = solve_implicit(A, b).pivots;
    const Vector full = matTvec(A, w);
    for (double perturbation : {0.0, 1e-12, 1e-6}) {
        Vector v(n, 0.0);                       // v = A^T w on the pivot columns, something else outside
        for (std::size_t j = 0; j < n; ++j) v[j] = 1.0;
        for (std::size_t t : pivots) v[t] = full[t] * (1 + perturbation);
        IncrementalLX lx = build(A, b);
        const bool ok = lx.rank_one_update(u, v).status == Update::Updated;
        const double e = table_error(lx, plus_rank_one(A, u, v), b);
        check(ok && e < 1e-12, "implicit LX: pivot columns singular to " + num(perturbation) + ", one is exchanged (" + num(e) + ")");
    }
}

static void test_lx_rank_drop() {
    for (std::size_t n : {std::size_t(5), std::size_t(8)}) {                     // square and underdetermined
        const std::size_t m = 5;
        const Matrix A = random_matrix(m, n, 61);
        const Vector w = random_vector(m, 62), v = matTvec(A, w), u0 = random_vector(m, 63), u = scaled(u0, -1.0 / dot(w, u0));
        const Matrix A1 = plus_rank_one(A, u, v);
        const std::string size = std::to_string(m) + " x " + std::to_string(n);

        IncrementalLX bad = build(A, random_vector(m, 64));
        const Vector before = bad.x();
        const auto r = bad.rank_one_update(u, v);
        check(r.status == Update::Incompatible && bad.rank() == m && max_abs_diff(bad.x(), before) == 0 &&
                  table_error(bad, A, random_vector(m, 64)) < 1e-11,
              "implicit LX " + size + ": contradiction detected, state unchanged");

        // A right-hand side for which both systems are solvable: v^T x = 0 at the solution of the first.
        Vector xs = random_vector(n, 65);
        const double f = dot(v, xs) / dot(v, v);
        for (std::size_t j = 0; j < n; ++j) xs[j] -= f * v[j];
        const Vector b = matvec(A, xs);
        IncrementalLX lx = build(A, b);
        const auto s = lx.rank_one_update(u, v);
        Matrix kept(m - 1, n);
        Vector bk;
        for (std::size_t i = 0, k = 0; i < m; ++i)
            if (i != s.equation) {
                for (std::size_t j = 0; j < n; ++j) kept(k, j) = A1(i, j);
                bk.push_back(b[i]), ++k;
            }
        check(s.status == Update::RankReduced && table_error(lx, kept, bk) < 1e-11 &&
                  residual_norm(A1, lx.x(), b) < 1e-11,
              "implicit LX " + size + ": redundant equation removed, the others right");
        check(lx.add_equation(A1.row(s.equation), b[s.equation]) == IncrementalLX::Status::Redundant,
              "implicit LX " + size + ": the removed equation is indeed redundant");
        check(lx.add_equation(random_vector(n, 66), 1.0) == IncrementalLX::Status::Added && lx.rank() == m,
              "implicit LX " + size + ": and a new one can take its place");
    }
}

static void test_lx_long_sequence() {
    // Updates, additions and removals mixed, 3000 operations.  The table must stay accurate.  x is
    // recomputed from it every 50 operations: left alone, its null-space component grows without limit.
    const std::size_t n = 20;
    std::mt19937 g(71);
    Matrix A(0, n);
    Vector b;
    IncrementalLX lx(n, 1e-10, 1e-8, true);
    double e = 0;
    bool ok = true;
    for (unsigned k = 0; k < 3000; ++k) {
        const unsigned choice = g() % 4;
        if (A.rows < 5 || (choice == 0 && A.rows < 16)) {
            const Vector a = random_vector(n, 1000 + k);
            b.push_back(a[0]);
            A.data.insert(A.data.end(), a.begin(), a.end()), ++A.rows;
            ok &= lx.add_equation(a, b.back()) == IncrementalLX::Status::Added;
        } else if (choice == 1) {
            const std::size_t i = g() % A.rows;
            lx.remove_equation(i);
            A.data.erase(A.data.begin() + static_cast<std::ptrdiff_t>(i * n), A.data.begin() + static_cast<std::ptrdiff_t>((i + 1) * n));
            --A.rows;
            b.erase(b.begin() + static_cast<std::ptrdiff_t>(i));
        } else {                                              // replace a row, so that A stays bounded
            const std::size_t i = g() % A.rows;
            Vector v = random_vector(n, 5000 + k);
            for (std::size_t j = 0; j < n; ++j) v[j] -= A(i, j);
            ok &= lx.rank_one_update(unit(A.rows, i), v).status == Update::Updated;
            A = plus_rank_one(A, unit(A.rows, i), v);
        }
        if (k % 50 == 0) lx.solve(b);
        e = std::max(e, table_error(lx, A, b));
    }
    check(ok && e < 1e-9, "implicit LX: 3000 mixed operations, largest error ever " + num(e));
    const Vector b2 = random_vector(A.rows, 72);
    lx.solve(b2);
    check(residual_norm(A, lx.x(), b2) < 1e-11, "implicit LX: solve() with another right-hand side");
    Vector r = matvec(A, lx.x());
    for (std::size_t i = 0; i < A.rows; ++i) r[i] -= b2[i];
    lx.correct(r);
    check(residual_norm(A, lx.x(), b2) < 1e-13, "implicit LX: correct() with the true residual = iterative refinement");
}

static void test_lx_misuse() {
    IncrementalLX plain(3);
    plain.add_equation(unit(3, 0), 1.0);
    bool refused = false, sizes = false;
    try { plain.rank_one_update(Vector(1, 1.0), Vector(3, 1.0)); } catch (const std::logic_error&) { refused = true; }
    IncrementalLX lx(3, 1e-10, 1e-8, true);
    check(lx.rank_one_update({}, Vector(3, 1.0)).status == Update::Updated && lx.rank() == 0, "implicit LX: no equations yet, nothing to do");
    lx.add_equation(unit(3, 0), 1.0);
    try { lx.rank_one_update(Vector(2, 1.0), Vector(3, 1.0)); } catch (const std::invalid_argument&) { sizes = true; }
    check(refused && sizes, "implicit LX: needs removable = true and the right sizes");
    lx.rank_one_update(Vector(1, 0.0), Vector(3, 1.0));
    lx.rank_one_update(Vector(1, 1.0), Vector(3, 0.0));
    check(max_abs_diff(lx.x(), {1, 0, 0}) == 0, "implicit LX: u = 0 or v = 0 changes nothing");
}

int main() {
    test_every_method();
    test_rank_changes();
    test_almost_dependent();
    test_lx_updates();
    test_lx_singular_pivots();
    test_lx_rank_drop();
    test_lx_long_sequence();
    test_lx_misuse();
    return finish();
}
