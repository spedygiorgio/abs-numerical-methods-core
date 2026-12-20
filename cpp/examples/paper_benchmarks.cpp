// Reproduces the deterministic test problems of the Bergamo/Prague ABS experiments
// (Bodon, Del Popolo, Luksan, Spedicato 2000-2001; tables in papers/tex/math_0105056,
// math_0105075, astro-ph_0209241):
//   IDF2: a_ij = |i-j|^2        (exact rank 3)
//   IDF3: a_ij = |i+j-(m+n)/2|  (exact rank 2)
// The paper's random solution x* in [-10,10] cannot be reproduced exactly, so we
// compare the *detected numerical rank* (independent of x*) and the qualitative errors.
//
// Paper values (Huang / modified Huang / LAPACK gqr):
//   IDF2 2000x2000      rank 2000 / 4 / 3
//   IDF3 1050x950       rank  950 / 2 / 2   (overdetermined; huang7, mod.huang7)
//   IDF3 2000x400       rank  400 / 2 / 2
//   IDF2 400x2000       rank  400 / 3 / 3   (underdetermined)
//   IDF3 950x1050       rank  950 / 2 / 2
#include "absla/absla.hpp"
#include <chrono>
#include <cstdio>
#include <random>
#include <string>

static absla::Matrix idf2(std::size_t m, std::size_t n) {
    absla::Matrix A(m, n);
    for (std::size_t i = 1; i <= m; ++i)
        for (std::size_t j = 1; j <= n; ++j) { double d = double(i) - double(j); A(i - 1, j - 1) = d * d; }
    return A;
}
// NOTE: the papers print IDF3 as a_ij = |i+j-(m+n)/2|, but with the absolute value the
// matrix has full rank, while every code in the papers (LAPACK included) found rank 2.
// Without the absolute value the matrix has exact rank 2, so we take that as the intended
// definition (probably a typo or a lost sign in the TeX). Use --abs to test the literal one.
static bool idf3_abs = false;
static absla::Matrix idf3(std::size_t m, std::size_t n) {
    absla::Matrix A(m, n);
    for (std::size_t i = 1; i <= m; ++i)
        for (std::size_t j = 1; j <= n; ++j) {
            double v = double(i + j) - double(m + n) / 2.0;
            A(i - 1, j - 1) = idf3_abs ? std::fabs(v) : v;
        }
    return A;
}

int main(int argc, char** argv) {
    bool small = false;
    for (int k = 1; k < argc; ++k) {
        if (std::string(argv[k]) == "--small") small = true;
        if (std::string(argv[k]) == "--abs") idf3_abs = true;
    }
    struct Prob { const char* name; absla::Matrix A; int paper_huang, paper_mh, paper_gqr; };
    std::vector<Prob> probs;
    if (small) {
        probs.push_back({"IDF2 500x500", idf2(500, 500), -1, -1, 3});
        probs.push_back({"IDF3 300x250", idf3(300, 250), -1, -1, 2});
    } else {
        probs.push_back({"IDF2 2000x2000", idf2(2000, 2000), 2000, 4, 3});
        probs.push_back({"IDF3 1050x950", idf3(1050, 950), 950, 2, 2});
        probs.push_back({"IDF3 2000x400", idf3(2000, 400), 400, 2, 2});
        probs.push_back({"IDF2 400x2000", idf2(400, 2000), 400, 3, 3});
        probs.push_back({"IDF3 950x1050", idf3(950, 1050), 950, 2, 2});
    }
    std::mt19937 g(2001);
    std::uniform_int_distribution<int> d(-10, 10);
    std::printf("%-16s %-16s %6s %6s %12s %10s\n", "problem", "method", "rank", "paper", "||Ax-b||/||b||", "time[s]");
    for (auto& P : probs) {
        absla::Vector xs(P.A.cols), b(P.A.rows, 0.0);
        for (auto& v : xs) v = d(g);
        for (std::size_t i = 0; i < P.A.rows; ++i) b[i] = absla::detail::dot(P.A.row(i), xs.data(), P.A.cols);
        const double nb = absla::detail::norm(b.data(), b.size());
        const struct { absla::Method m; const char* n; int paper; } ms[] = {
            {absla::Method::Huang, "Huang", P.paper_huang},
            {absla::Method::ModifiedHuang, "modified Huang", P.paper_mh},
            {absla::Method::ImplicitLUColPivot, "impl. LU pivot", -1},
        };
        for (auto& M : ms) {
            auto t0 = std::chrono::steady_clock::now();
            auto r = absla::solve(P.A, b, M.m);
            double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            char paper[16] = "-";
            if (M.paper >= 0) std::snprintf(paper, sizeof paper, "%d", M.paper);
            std::printf("%-16s %-16s %6zu %6s %12.2e %10.2f%s\n", P.name, M.n, r.rank, paper,
                        absla::residual_norm(P.A, r.x, b) / nb, t, r.compatible ? "" : "  (declared incompatible)");
        }
        std::printf("%-16s %-16s %6s %6d   (exact rank)\n", "", "LAPACK gqr", "", P.paper_gqr);
    }
}
