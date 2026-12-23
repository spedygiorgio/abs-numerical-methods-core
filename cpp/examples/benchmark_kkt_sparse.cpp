// benchmark_kkt_sparse.cpp - large sparse equality-constrained QP with few constraints.
//
//   minimise 1/2 p^T G p - g^T p  s.t.  C p = c,  G = 2D Poisson (n = grid^2), C = k random sparse rows.
// Compared:
//   * ABS projected CG (kkt_sparse.hpp): Huang projector in limited memory, with H_1 = I and with H_1 = M^{-1}, M the
//     incomplete Cholesky factorization of G
//   * ABS dense null-space method (kkt.hpp), only for small n
//   * Eigen SparseLU (COLAMD) on the full sparse KKT matrix  [G C^T; C 0]
//   * UMFPACK on the same KKT matrix (state-of-the-art multifrontal LU)
// Usage: benchmark_kkt_sparse                      the Poisson problems
//        benchmark_kkt_sparse k matrix.mtx ...     public symmetric positive definite matrices, k constraints
// Reported: time, max-norm KKT residual, extra memory (ABS: Huang vectors; LU: non-zeros of L+U).
#include <chrono>
#include <cstdio>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
#ifdef HAVE_EIGEN
#include <Eigen/Sparse>
#endif
#ifdef HAVE_UMFPACK
#include <umfpack.h>
#endif
using namespace absla;
using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

static double kkt_res(const SparseMatrix& G, const Vector& g, const SparseMatrix& C, const Vector& c,
                      const Vector& p, const Vector& lam) {
    Vector r1 = matvec(G, p), r2 = matvec(C, p), Ctl = matTvec(C, lam);
    double w = 0;
    for (std::size_t j = 0; j < p.size(); ++j) w = std::max(w, std::fabs(r1[j] + Ctl[j] - g[j]));
    for (std::size_t i = 0; i < c.size(); ++i) w = std::max(w, std::fabs(r2[i] - c[i]));
    return w;
}
// The full KKT matrix [G C^T; C 0] in sparse form.
static SparseMatrix kkt_matrix(const SparseMatrix& G, const SparseMatrix& C) {
    const std::size_t n = G.rows, k = C.rows;
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t q = G.row_ptr[i]; q < G.row_ptr[i + 1]; ++q) t.emplace_back(i, G.col[q], G.val[q]);
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t q = C.row_ptr[i]; q < C.row_ptr[i + 1]; ++q) {
            t.emplace_back(n + i, C.col[q], C.val[q]);
            t.emplace_back(C.col[q], n + i, C.val[q]);
        }
    return SparseMatrix::from_triplets(n + k, n + k, std::move(t));
}

static void compare(const SparseMatrix& G, std::size_t k, const Vector& g, const std::string& name) {
    const std::size_t n = G.rows;
    const SparseMatrix C = problems::random_sparse(k, n, 8, 7);
    const Vector c = testing::random_vector(k, 2);
    std::printf("\n%s: n = %zu, k = %zu constraints\n", name.c_str(), n, k);
    for (bool precondition : {false, true}) {
        ProjectedCgOptions o;
        o.precondition = precondition;
        auto t = Clock::now();
        SparseKktResult r = solve_kkt_projected_cg(G, g, C, c, o);
        std::printf("  %-28s %8.3f s   KKT res %.1e   %4zu CG iter   extra memory %8.0f numbers%s\n",
                    precondition ? "ABS projected CG, H_1 = M^-1" : "ABS projected CG", since(t), r.kkt_residual,
                    r.iterations, r.memory_doubles, r.converged ? "" : "   NOT CONVERGED");
    }
    if (n <= 1000) {
        Matrix Gd(n, n, 0.0), Cd(k, n, 0.0);
        for (std::size_t i = 0; i < n; ++i) for (std::size_t q = G.row_ptr[i]; q < G.row_ptr[i + 1]; ++q) Gd(i, G.col[q]) = G.val[q];
        for (std::size_t i = 0; i < k; ++i) for (std::size_t q = C.row_ptr[i]; q < C.row_ptr[i + 1]; ++q) Cd(i, C.col[q]) = C.val[q];
        auto t = Clock::now();
        KktResult r = solve_kkt_null_space(Gd, g, Cd, c);
        std::printf("  %-28s %8.3f s   KKT res %.1e                  extra memory %8.0f numbers\n",
                    "ABS dense null-space", since(t), kkt_res(G, g, C, c, r.p, r.lambda), double(n) * n);
    }
    const SparseMatrix K = kkt_matrix(G, C);
    Vector rhs = g;
    rhs.insert(rhs.end(), c.begin(), c.end());
#ifdef HAVE_EIGEN
    {
        using ES = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;
        std::vector<Eigen::Triplet<double>> tr;
        for (std::size_t i = 0; i < K.rows; ++i)
            for (std::size_t q = K.row_ptr[i]; q < K.row_ptr[i + 1]; ++q) tr.emplace_back(int(i), int(K.col[q]), K.val[q]);
        ES E(int(K.rows), int(K.cols));
        E.setFromTriplets(tr.begin(), tr.end());
        auto t = Clock::now();
        Eigen::SparseLU<ES, Eigen::COLAMDOrdering<int>> lu;
        lu.analyzePattern(E);
        lu.factorize(E);
        Eigen::VectorXd x = lu.solve(Eigen::Map<const Eigen::VectorXd>(rhs.data(), long(rhs.size())));
        const double sec = since(t);
        Vector p(x.data(), x.data() + n), lam(x.data() + n, x.data() + n + k);
        std::printf("  %-28s %8.3f s   KKT res %.1e                  extra memory %8.0f numbers (L+U)\n",
                    "Eigen SparseLU (COLAMD)", sec, kkt_res(G, g, C, c, p, lam), double(lu.nnzL() + lu.nnzU()));
    }
#endif
#ifdef HAVE_UMFPACK
    {
        // CSC of K = CSR of K^T = CSR of K (K is symmetric)
        std::vector<int> Ap(K.row_ptr.begin(), K.row_ptr.end()), Ai(K.col.begin(), K.col.end());
        const int N = int(K.rows);
        Vector x(K.rows);
        auto t = Clock::now();
        void *Sym = nullptr, *Num = nullptr;
        umfpack_di_symbolic(N, N, Ap.data(), Ai.data(), K.val.data(), &Sym, nullptr, nullptr);
        umfpack_di_numeric(Ap.data(), Ai.data(), K.val.data(), Sym, &Num, nullptr, nullptr);
        umfpack_di_solve(UMFPACK_A, Ap.data(), Ai.data(), K.val.data(), x.data(), rhs.data(), Num, nullptr, nullptr);
        const double sec = since(t);
        int lnz = 0, unz = 0, nr, nc, nzud;
        umfpack_di_get_lunz(&lnz, &unz, &nr, &nc, &nzud, Num);
        umfpack_di_free_symbolic(&Sym);
        umfpack_di_free_numeric(&Num);
        Vector p(x.begin(), x.begin() + n), lam(x.begin() + n, x.end());
        std::printf("  %-28s %8.3f s   KKT res %.1e                  extra memory %8.0f numbers (L+U)\n",
                    "UMFPACK", sec, kkt_res(G, g, C, c, p, lam), double(lnz + unz));
    }
#endif
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    if (argc > 2) {
        for (int a = 2; a < argc; ++a) {
            const SparseMatrix G = read_matrix_market(argv[a]);
            const Vector g = matvec(G, testing::random_vector(G.rows, 1));
            compare(G, std::stoul(argv[1]), g, std::string(argv[a]).substr(std::string(argv[a]).find_last_of('/') + 1));
        }
        return 0;
    }
    struct Case { std::size_t grid, k; };
    for (Case cs : {Case{30, 10}, Case{30, 100}, Case{100, 10}, Case{100, 100}, Case{100, 500}, Case{200, 10}, Case{200, 100},
                    Case{400, 10}}) {
        const SparseMatrix G = problems::poisson2d(cs.grid);
        compare(G, cs.k, testing::random_vector(G.rows, 1), "Poisson " + std::to_string(cs.grid) + " x " + std::to_string(cs.grid));
    }
    return 0;
}
