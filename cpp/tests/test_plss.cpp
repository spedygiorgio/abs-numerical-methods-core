// test_plss.cpp - PLSS (Brust and Saunders, SIAM J. Sci. Comput. 45 (2023) A1012-A1037) is a
// scaled ABS method.  See notes/plss-abs/ for the proof.
//
// Statement checked here, iterate by iterate:
//   PLSS with nested sketches S_k = [s_1, ..., s_k] and weight W, started at x_0,
//   = scaled ABS (absla::solve_generic) with  H_1 = W,  v_i = s_i,  z_i = w_i = A^T v_i,  x_1 = x_0.
//
// Three implementations are compared:
//   (a) absla::solve_generic, the general scaled ABS engine with an explicit Abaffian;
//   (b) PLSS from its definition  p_k = W A^T S_k (S_k^T A W A^T S_k)^{-1} S_k^T (b - A x_{k-1}),
//       written here with a small Cholesky solve;
//   (c) PLSS Algorithm 5.1 of the paper (residual sketches, W = I): the short recursion
//           p_k = beta1 p_{k-1} + beta2 y_k,  y_k = A^T c_k / ||c_k||,  c_k = A x_k - b,
//       which stores only a few vectors.  Written from the formulas in the paper.
// solve_generic returns only its final point, so the k-th ABS iterate is obtained by running it
// with max_steps = k (cheap at these sizes).
#include <algorithm>
#include <cmath>
#include <functional>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "testing.hpp"

using absla::Matrix;
using absla::Vector;
using testing::check;

namespace {

Matrix random_matrix(std::size_t m, std::size_t n, unsigned seed) {
    std::mt19937 g(seed);
    std::normal_distribution<double> d(0.0, 1.0);
    Matrix A(m, n);
    for (auto& v : A.data) v = d(g);
    return A;
}

double rel_diff(const Vector& a, const Vector& b) {
    double num = 0, den = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        num += (a[i] - b[i]) * (a[i] - b[i]);
        den += b[i] * b[i];
    }
    return std::sqrt(num / std::max(den, 1e-300));
}

// A sketch rule: returns s_k (length m) from the step index and the PLSS residual b - A x.
using Sketch = std::function<Vector(std::size_t k, const Vector& r_plss)>;

// (a) k-th iterate of the scaled ABS method with H_1 = diag(W), v_i = sketch, z_i = w_i = A^T v_i.
Vector abs_iterate(const Matrix& A, const Vector& b, const Vector& Wdiag, const Sketch& sketch,
                   std::size_t k) {
    const std::size_t n = A.cols;
    absla::Parameters prm;
    prm.H1 = Matrix(n, n);
    for (std::size_t i = 0; i < n; ++i) prm.H1(i, i) = Wdiag[i];
    // State::r is the ABS residual A x - b; the PLSS residual is its negative.
    auto plss_residual = [](const absla::State& st) {
        Vector r(st.r.size());
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = -st.r[i];
        return r;
    };
    prm.v = [=](const absla::State& st) { return sketch(st.executed, plss_residual(st)); };
    // Huang: z_i = A^T v_i (w_i defaults to z_i).  v_i is recomputed from the same state.
    prm.z = [=, &A](const absla::State& st) {
        return absla::matTvec(A, sketch(st.executed, plss_residual(st)));
    };
    absla::Options opt;
    opt.dep_tol = 1e-13;   // keep every step: the sketches here are independent by construction
    return absla::solve_generic(A, b, prm, opt, {}, k).x;
}

// (b) PLSS iterates from the definition (all of them, steps 1..K).
std::vector<Vector> plss_definition(const Matrix& A, const Vector& b, const Vector& Wdiag,
                                    const Sketch& sketch, std::size_t K) {
    const std::size_t m = A.rows, n = A.cols;
    Vector x(n, 0.0);
    std::vector<Vector> Y;        // y_j = A^T s_j
    std::vector<Vector> S;        // s_j
    std::vector<Vector> out;
    for (std::size_t k = 0; k < K; ++k) {
        Vector r = b;             // r = b - A x
        Vector Ax = absla::matvec(A, x);
        for (std::size_t i = 0; i < m; ++i) r[i] -= Ax[i];
        S.push_back(sketch(k, r));
        Y.push_back(absla::matTvec(A, S.back()));
        const std::size_t q = S.size();
        // G = Y^T W Y  (q x q, symmetric positive definite) and rhs = S^T r
        std::vector<double> G(q * q), c(q);
        for (std::size_t i = 0; i < q; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                double g = 0;
                for (std::size_t t = 0; t < n; ++t) g += Y[i][t] * Wdiag[t] * Y[j][t];
                G[i * q + j] = G[j * q + i] = g;
            }
            c[i] = absla::dot(S[i], r);
        }
        // Cholesky G = L L^T (in place, lower triangle), then solve L L^T c = rhs
        for (std::size_t j = 0; j < q; ++j) {
            double d = G[j * q + j];
            for (std::size_t t = 0; t < j; ++t) d -= G[j * q + t] * G[j * q + t];
            G[j * q + j] = std::sqrt(d);
            for (std::size_t i = j + 1; i < q; ++i) {
                double e = G[i * q + j];
                for (std::size_t t = 0; t < j; ++t) e -= G[i * q + t] * G[j * q + t];
                G[i * q + j] = e / G[j * q + j];
            }
        }
        for (std::size_t i = 0; i < q; ++i) {           // forward substitution
            for (std::size_t t = 0; t < i; ++t) c[i] -= G[i * q + t] * c[t];
            c[i] /= G[i * q + i];
        }
        for (std::size_t i = q; i-- > 0;) {             // backward substitution with L^T
            for (std::size_t t = i + 1; t < q; ++t) c[i] -= G[t * q + i] * c[t];
            c[i] /= G[i * q + i];
        }
        // x <- x + W Y c
        for (std::size_t j = 0; j < q; ++j)
            for (std::size_t t = 0; t < n; ++t) x[t] += Wdiag[t] * Y[j][t] * c[j];
        out.push_back(x);
    }
    return out;
}

// (c) PLSS Algorithm 5.1 (residual sketches, W = I): short recursion, iterates 1..K.
std::vector<Vector> plss_recursive(const Matrix& A, const Vector& b, std::size_t K) {
    const std::size_t m = A.rows, n = A.cols;
    Vector x(n, 0.0), p(n), c(m), y(n);
    std::vector<Vector> out;
    for (std::size_t k = 0; k < K; ++k) {
        Vector Ax = absla::matvec(A, x);
        for (std::size_t i = 0; i < m; ++i) c[i] = Ax[i] - b[i];     // c_k = A x_k - b = -r_k
        const double rho = absla::norm(c);
        Vector cn(m);
        for (std::size_t i = 0; i < m; ++i) cn[i] = c[i] / rho;
        y = absla::matTvec(A, cn);                                    // y_k = A^T c_k / ||c_k||
        if (k == 0) {
            const double yy = absla::dot(y, y);
            for (std::size_t t = 0; t < n; ++t) p[t] = -(rho / yy) * y[t];
        } else {
            const double pp = absla::dot(p, p), py = absla::dot(p, y), yy = absla::dot(y, y);
            const double denom = pp * yy - py * py;                   // > 0 unless converged
            const double beta1 = rho * py / denom, beta2 = -rho * pp / denom;
            for (std::size_t t = 0; t < n; ++t) p[t] = beta1 * p[t] + beta2 * y[t];
        }
        for (std::size_t t = 0; t < n; ++t) x[t] += p[t];
        out.push_back(x);
    }
    return out;
}

}  // namespace

int main() {
    struct Problem { std::size_t m, n; const char* name; };
    const Problem problems[] = {{30, 45, "under-determined 30x45"},
                                {40, 40, "square 40x40"},
                                {60, 35, "over-determined consistent 60x35"}};
    unsigned seed = 11;
    for (const auto& pr : problems) {
        Matrix A = random_matrix(pr.m, pr.n, seed++);
        Matrix xs = random_matrix(pr.n, 1, seed++);
        Vector b = absla::matvec(A, xs.data);                         // consistent system
        const std::size_t rank = std::min(pr.m, pr.n);                // Gaussian: full rank
        const std::string tag = std::string(pr.name) + ": ";

        Vector Wi(pr.n, 1.0), Wd(pr.n);
        for (std::size_t j = 0; j < pr.n; ++j) {                     // diagonal weight 1/(||A e_j||^2 + 1)
            double s = 1.0;
            for (std::size_t i = 0; i < pr.m; ++i) s += A(i, j) * A(i, j);
            Wd[j] = 1.0 / s;
        }
        Matrix G = random_matrix(pr.m, pr.m, seed++);                 // Gaussian sketch columns
        std::vector<std::size_t> perm(pr.m);
        for (std::size_t i = 0; i < pr.m; ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), std::mt19937(seed++));

        const Sketch residual = [](std::size_t, const Vector& r) { return r; };
        const Sketch gaussian = [&](std::size_t k, const Vector&) {
            Vector s(pr.m);
            for (std::size_t i = 0; i < pr.m; ++i) s[i] = G(i, k);
            return s;
        };
        const Sketch kaczmarz = [&](std::size_t k, const Vector&) { return absla::unit(pr.m, perm[k]); };

        struct Case { const char* name; Sketch sk; std::size_t K; };
        const Case cases[] = {{"residual", residual, rank - 1},       // r = 0 after rank steps
                              {"Gaussian", gaussian, rank},
                              {"Kaczmarz", kaczmarz, std::min(pr.m, rank)}};
        for (const auto& weight : {std::make_pair("W=I", Wi), std::make_pair("W=diag", Wd)}) {
            for (const auto& cs : cases) {
                const auto plss = plss_definition(A, b, weight.second, cs.sk, cs.K);
                double worst = 0;
                for (std::size_t k = 1; k <= cs.K; ++k)
                    worst = std::max(worst, rel_diff(abs_iterate(A, b, weight.second, cs.sk, k), plss[k - 1]));
                check(worst < 1e-9, tag + "scaled ABS = PLSS definition, " + cs.name + " sketch, " +
                                        weight.first + ", max rel. diff " + testing::num(worst));
            }
        }

        // PLSS Algorithm 5.1 (short recursion) against the ABS Abaffian, residual sketch, W = I.
        // In exact arithmetic they coincide at every step.  In floating point the short
        // recursion, like CG or Craig, gradually loses the orthogonality of its residuals, so
        // the two agree to rounding level only over the first steps and then drift apart; the
        // explicit Abaffian keeps the projection (that is what the memory buys).  We check the
        // first third of the iterates, and print the whole drift for information.
        const auto rec = plss_recursive(A, b, rank - 1);
        double early = 0;
        for (std::size_t k = 1; k <= rank - 1; ++k) {
            const double d = rel_diff(abs_iterate(A, b, Wi, residual, k), rec[k - 1]);
            if (k <= rank / 3) early = std::max(early, d);
            if (k % 10 == 0 || k == rank - 1)
                std::printf("      info: step %2zu  ||x_ABS - x_PLSS-Alg1|| / ||x|| = %.2e\n", k, d);
        }
        check(early < 1e-12, tag + "scaled ABS = PLSS Algorithm 5.1 (short recursion) on the first " +
                                 std::to_string(rank / 3) + " steps, max rel. diff " + testing::num(early));
    }
    return testing::finish();
}
