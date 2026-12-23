// mp93_family_b.cpp - reproduces the numerical experiment "Family B" of
//   Spedicato & Bodon, "Solution of linear least squares via the ABS algorithm",
//   Math. Programming 58 (1993) 111-136, section 6 (formulas (46)-(51), Tables 1 and 2).
//
// Test problems have a KNOWN integer least-squares solution x+, so the error of every algorithm
// can be measured exactly:
//     A = [ c^T ; S ; R ]   (first row c, then m-n-1 rows S, then an n x n upper triangular R)
//     b' = (-1, b1, b2) orthogonal to the columns of A    (c_j = s_j.b1 + r_j.b2, formula (48))
//     rhs = A x+ + b'   ==> the least-squares solution is exactly x+  (residual -b').
// "Well conditioned" set : 243 problems, n in {5,10,20}, m in {n+1,2n,5n}, k1,k2,k3 in {10,100,1000}.
// "Ill conditioned" set  : 45 problems, k1=k2=k3=10, k in {4,6,8,10,12}: the last column is a combination of the others
//                          except that A_mn = 2^-k, x+_n = 2^k, b'_m = 0; cond(A) grows with k.
//
// The random numbers are NOT the ones of the paper, so only the QUALITATIVE ranking of the
// algorithms can be compared with the paper (Best: A5, QR, A4, A1, A6, A3, A2).
//
// Algorithms:  A1 extended system, A2 Stewart-Huang, A3 Stewart-Cholesky, A4 implicit QR,
//              A5 modified Gram-Schmidt factorisation, A6 implicit-QR factors (no reprojection),
//              QR = Householder (our reference, plays the role of the NAG code F04AUF).
#include <cstdio>
#include <map>
#include <random>

#include "../tests/testing.hpp"
using namespace absla;

struct Problem { Matrix A; Vector rhs, xplus; };

static Problem make_problem(std::size_t n, std::size_t m, int k1, int k2, int k3, int kill, std::mt19937& g) {
    std::uniform_real_distribution<double> U(-1, 1);
    auto I = [&](int k) { return std::floor(k * U(g)); };            // Int(k q), q uniform in [-1,1]
    Matrix A(m, n, 0.0);
    Vector bp(m, 0.0);
    bp[0] = -1;
    for (std::size_t i = 1; i < m; ++i) bp[i] = I(k1);
    if (kill) bp[m - 1] = 0;                                          // ill-conditioned family: last b' element is 0
    const std::size_t ns = m - n - 1;                                 // number of S rows
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < ns; ++i) A(1 + i, j) = I(k2);     // S
        for (std::size_t i = 0; i <= j; ++i) A(1 + ns + i, j) = I(k2);// R upper triangular
        if (A(1 + ns + j, j) == 0) A(1 + ns + j, j) = 1;              // R nonsingular
        double cj = 0;                                                 // formula (48): c_j = s_j.b1 + r_j.b2
        for (std::size_t i = 1; i < m; ++i) cj += A(i, j) * bp[i];
        A(0, j) = cj;
    }
    Vector xp(n);
    for (auto& v : xp) v = I(k3);
    if (kill) {   // last column = integer combination of the others, with the last entry replaced by 2^-k
        for (std::size_t i = 0; i < m; ++i) {
            double s = 0;
            for (std::size_t j = 0; j + 1 < n; ++j) s += A(i, j) * (double)((int)(j % 3) - 1);   // integer coefficients -1, 0, 1, -1, 0, 1, ...
            A(i, n - 1) = s;
        }
        A(m - 1, n - 1) = std::ldexp(1.0, -kill);
        xp[n - 1] = std::ldexp(1.0, kill);
    }
    Problem p{A, matvec(A, xp), xp};
    for (std::size_t i = 0; i < m; ++i) p.rhs[i] += bp[i];
    return p;
}

int main() {
    const char* names[7] = {"A1", "A2", "A3", "A4", "A5", "A6", "QR"};
    for (int ill = 0; ill < 2; ++ill) {
        std::mt19937 g(2024 + ill);
        std::map<int, double> sumlog;           // sum of log10(error) per algorithm
        int best[7] = {0}, total = 0, failed[7] = {0};
        std::vector<int> ks = ill ? std::vector<int>{4, 6, 8, 10, 12} : std::vector<int>{0};
        std::vector<int> kk = ill ? std::vector<int>{10} : std::vector<int>{10, 100, 1000};
        for (int k : ks) for (std::size_t n : {5, 10, 20}) for (double mf : {1.0, 2.0, 5.0})
        for (int k1 : kk) for (int k2 : kk) for (int k3 : kk) {
            if (ill && !(k1 == 10 && k2 == 10 && k3 == 10)) continue;
            std::size_t m = (mf == 1.0) ? n + 1 : (std::size_t)(mf * n);
            Problem p = make_problem(n, m, k1, k2, k3, k, g);
            double e[7];
            auto err = [&](const Vector& x) {
                double v = 0;
                for (std::size_t i = 0; i < n; ++i) v = std::max(v, std::fabs(x[i] - p.xplus[i]));
                return v / testing::max_abs_diff(p.xplus, Vector(n, 0.0));
            };
            try { e[0] = err(least_squares_extended_system(p.A, p.rhs).x); } catch (...) { e[0] = 1e300; }
            try { e[1] = err(least_squares_abs(p.A, p.rhs, LsMethod::StewartHuang).x); } catch (...) { e[1] = 1e300; }
            try { e[2] = err(least_squares_abs(p.A, p.rhs, LsMethod::StewartCholesky).x); } catch (...) { e[2] = 1e300; }
            try { e[3] = err(least_squares_abs(p.A, p.rhs, LsMethod::ImplicitQR).x); } catch (...) { e[3] = 1e300; }
            try { e[4] = err(MgsFactorization(p.A).solve(p.rhs)); } catch (...) { e[4] = 1e300; }
            try {
                GenericResult f = solve_generic(p.A, p.rhs, params::implicit_qr(), {}, {}, n);
                e[5] = err(least_squares_from_qr_factors(f, p.rhs));
            } catch (...) { e[5] = 1e300; }
            e[6] = err(testing::ref::qr_least_squares(p.A, p.rhs));
            double mn = 1e300;
            for (int a = 0; a < 7; ++a) { if (!(e[a] == e[a])) e[a] = 1e300; mn = std::min(mn, e[a]); }
            for (int a = 0; a < 7; ++a) {
                if (e[a] > 1e200) ++failed[a];
                sumlog[a] += std::log10(std::max(e[a], 1e-18));
                if (e[a] <= 10 * mn) ++best[a];   // within one order of magnitude of the best
            }
            ++total;
        }
        std::printf("\n%s problems of Family B: %d problems; relative error in x\n", ill ? "ILL-conditioned" : "Well-conditioned", total);
        std::printf("  alg   mean log10(err)   #times within 10x of the best   #failures\n");
        for (int a = 0; a < 7; ++a)
            std::printf("  %-3s   %10.2f        %6d                       %4d\n", names[a], sumlog[a] / total, best[a], failed[a]);
    }
    return 0;
}
