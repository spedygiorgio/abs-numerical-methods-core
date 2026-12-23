// benchmark_sparse.cpp - Plan part C: the sparse implicit LX against sparse LU codes.
//
// For each test matrix we report, for every solver:
//   time     wall-clock seconds (factorisation + solve)
//   fill     ABS: peak number of entries of the compact Abaffian block C, and nnz(P) = total
//            non-zeros of the search directions (what a reusable factorisation must keep);
//            LU:   nnz(L) + nnz(U)
//   relres   ||A x - b|| / ||b||
//
// Solvers:
//   ABS natural / largest / Markowitz : solve_sparse_lx with the three pivot rules (Markowitz with
//                                       thresholds 0.5 = default and 0.1 = usual in sparse LU)
//   ABS + AMD                         : same, on the symmetrically permuted matrix P A P^T with
//                                       the approximate-minimum-degree ordering of Eigen (the
//                                       classical fill-reducing ordering), Markowitz pivots (0.5)
//   dense LX                          : compact implicit LX on the dense matrix (only n <= 4000)
//   Eigen SparseLU natural / COLAMD   : supernodal sparse LU, without / with fill-reducing ordering
//   UMFPACK                           : SuiteSparse multifrontal LU (state of the art)
// Eigen and UMFPACK are optional (HAVE_EIGEN, HAVE_UMFPACK).
//
// A Matrix Market file can be given on the command line (e.g. from the SuiteSparse collection):
//     ./benchmark_sparse matrix.mtx
#include <chrono>
#include <cstdio>
#include <random>

#include "absla/implicit_lx.hpp"
#include "absla/sparse_lx.hpp"
#ifdef HAVE_EIGEN
#include <Eigen/OrderingMethods>
#include <Eigen/SparseLU>
#endif
#ifdef HAVE_UMFPACK
#include <umfpack.h>
#endif

using namespace absla;
using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

static double relres(const SparseMatrix& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return norm(r) / norm(b);
}
static void row(const char* name, double sec, double fill1, double fill2, double rr, double growth = -1) {
    if (fill2 >= 0)
        std::printf("  %-28s %9.4f s   C peak %10.0f   nnz(P) %12.0f   relres %.1e%s\n", name, sec, fill1, fill2, rr,
                    growth > 1e8 ? "   (GROWTH: max|C| > 1e8)" : "");
    else
        std::printf("  %-28s %9.4f s   nnz(L+U) %10.0f %24s relres %.1e\n", name, sec, fill1, "", rr);
}

#ifdef HAVE_EIGEN
using ESparse = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;
static ESparse to_eigen(const SparseMatrix& A) {
    std::vector<Eigen::Triplet<double>> t;
    t.reserve(A.nnz());
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) t.emplace_back(int(i), int(A.col[q]), A.val[q]);
    ESparse E(int(A.rows), int(A.cols));
    E.setFromTriplets(t.begin(), t.end());
    return E;
}
static SparseMatrix from_eigen(const ESparse& E) {
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    for (int c = 0; c < E.outerSize(); ++c)
        for (ESparse::InnerIterator it(E, c); it; ++it) t.emplace_back(std::size_t(it.row()), std::size_t(it.col()), it.value());
    return SparseMatrix::from_triplets(std::size_t(E.rows()), std::size_t(E.cols()), std::move(t));
}
template <class Ordering>
static void eigen_lu(const char* name, const SparseMatrix& A, const Vector& b) {
    const ESparse E = to_eigen(A);
    const auto t0 = Clock::now();
    Eigen::SparseLU<ESparse, Ordering> lu;
    lu.analyzePattern(E);
    lu.factorize(E);
    Eigen::VectorXd ex = lu.solve(Eigen::Map<const Eigen::VectorXd>(b.data(), long(b.size())));
    const double sec = since(t0);
    Vector x(ex.data(), ex.data() + ex.size());
    row(name, sec, double(lu.nnzL() + lu.nnzU()), -1, relres(A, x, b));
}
#endif

#ifdef HAVE_UMFPACK
static void umfpack(const SparseMatrix& A, const Vector& b) {
    // UMFPACK wants compressed COLUMNS: the CSR arrays of A^T are exactly the CSC arrays of A.
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) t.emplace_back(A.col[q], i, A.val[q]);
    const SparseMatrix AT = SparseMatrix::from_triplets(A.cols, A.rows, std::move(t));
    std::vector<int> Ap(AT.row_ptr.begin(), AT.row_ptr.end()), Ai(AT.col.begin(), AT.col.end());
    const int n = int(A.rows);
    Vector x(A.cols);
    const auto t0 = Clock::now();
    void *Symbolic = nullptr, *Numeric = nullptr;
    umfpack_di_symbolic(n, n, Ap.data(), Ai.data(), AT.val.data(), &Symbolic, nullptr, nullptr);
    umfpack_di_numeric(Ap.data(), Ai.data(), AT.val.data(), Symbolic, &Numeric, nullptr, nullptr);
    umfpack_di_solve(UMFPACK_A, Ap.data(), Ai.data(), AT.val.data(), x.data(), b.data(), Numeric, nullptr, nullptr);
    const double sec = since(t0);
    int lnz = 0, unz = 0, nr, nc, nzud;
    umfpack_di_get_lunz(&lnz, &unz, &nr, &nc, &nzud, Numeric);
    umfpack_di_free_symbolic(&Symbolic);
    umfpack_di_free_numeric(&Numeric);
    row("UMFPACK", sec, double(lnz + unz), -1, relres(A, x, b));
}
#endif

static void run(const char* title, const SparseMatrix& A, bool natural_ok = true) {
    std::printf("\n== %s: n = %zu, nnz(A) = %zu ==\n", title, A.rows, A.nnz());
    std::mt19937 g(1);
    std::uniform_real_distribution<double> U(-1, 1);
    Vector b(A.rows);
    for (double& t : b) t = U(g);

    struct Rule { const char* name; SparsePivoting p; double u; };
    for (Rule r : {Rule{"ABS sparse LX natural", SparsePivoting::Natural, 0}, Rule{"ABS sparse LX largest |s|", SparsePivoting::Largest, 0},
                   Rule{"ABS Markowitz u = 0.5", SparsePivoting::Markowitz, 0.5}, Rule{"ABS Markowitz u = 0.1", SparsePivoting::Markowitz, 0.1}}) {
        if (r.p == SparsePivoting::Natural && !natural_ok) continue;
        SparseLxOptions o;
        o.pivoting = r.p;
        o.threshold = r.u;
        const auto t0 = Clock::now();
        const SparseLxResult R = solve_sparse_lx(A, b, o);
        const double sec = since(t0);
        if (R.breakdown) { std::printf("  %-28s breakdown: %s\n", r.name, R.message.c_str()); continue; }
        row(r.name, sec, double(R.nnz_C_peak), double(R.nnz_P), relres(A, R.x, b), R.growth);
    }
#ifdef HAVE_EIGEN
    {   // AMD symmetric ordering, then ABS with Markowitz pivots on P A P^T (b permuted too)
        const ESparse E = to_eigen(A);
        Eigen::AMDOrdering<int> amd;
        Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int> perm;
        amd(E, perm);
        const auto t0 = Clock::now();
        ESparse EP;                                               // P A P^T
        EP = E.twistedBy(perm.inverse());
        const SparseMatrix B = from_eigen(EP);
        Eigen::VectorXd eb = perm.inverse() * Eigen::Map<const Eigen::VectorXd>(b.data(), long(b.size()));
        const Vector bp(eb.data(), eb.data() + eb.size());
        const SparseLxResult R = solve_sparse_lx(B, bp);
        const double sec = since(t0);
        row("ABS + AMD, Markowitz 0.5", sec, double(R.nnz_C_peak), double(R.nnz_P), relres(B, R.x, bp), R.growth);
    }
#endif
    if (A.rows <= 4000) {
        const Matrix D = A.to_dense();
        const auto t0 = Clock::now();
        const ImplicitResult R = solve_implicit(D, b);
        const double sec = since(t0);
        const double n = double(A.rows);
        row("dense compact LX", sec, n * n / 4, n * n / 2, relres(A, R.x, b));
    }
#ifdef HAVE_EIGEN
    eigen_lu<Eigen::NaturalOrdering<int>>("Eigen SparseLU natural", A, b);
    eigen_lu<Eigen::COLAMDOrdering<int>>("Eigen SparseLU COLAMD", A, b);
#endif
#ifdef HAVE_UMFPACK
    umfpack(A, b);
#endif
}

int main(int argc, char** argv) {
    if (argc > 1) {
        for (int k = 1; k < argc; ++k) run(argv[k], read_matrix_market(argv[k]), false);
        return 0;
    }
    run("tridiagonal (random, diag. dominant)", problems::banded(2000, 1, 1, 4.0));
    run("tridiagonal (random, diag. dominant)", problems::banded(8000, 1, 1, 4.0));
    run("band, half-width 5", problems::banded(4000, 5, 2, 12.0));
    run("2D Poisson 30 x 30", problems::poisson2d(30));
    run("2D Poisson 60 x 60", problems::poisson2d(60));
    run("2D Poisson 100 x 100", problems::poisson2d(100));
    run("2D convection-diffusion 60 x 60, Pe 0.5", problems::convection_diffusion2d(60, 0.5));
    run("random sparse, 4 per row + diagonal", problems::random_sparse(2000, 2000, 4, 3, 3.0), false);
    return 0;
}
