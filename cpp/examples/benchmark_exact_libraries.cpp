// benchmark_exact_libraries.cpp - integer systems and Hermite normal form: the integer ABS method (diophantine.hpp)
// against FLINT and PARI, one thread.  Random matrices with entries between -9 and 9.
//   1. ALL the integer solutions of A x = b: one solution x and a basis of the integer null space.
//        ABS     solve_diophantine, with LLL after each equation (default) and without LLL
//        FLINT   Hermite form with its transformation, x by substitution, then LLL on the null space
//        PARI    matsolvemod(A, 0, b, 1)
//   2. Hermite normal form.
//        ABS     hermite_normal_form, L and U
//        FLINT   fmpz_mat_hnf (L only) and fmpz_mat_hnf_transform (L and U)
//        PARI    ZM_hnflll (L and U)
// Time: milliseconds, average over 3 matrices (1 from n = 80 on).  "x" and "basis": bits of the largest entry.
// Every solution is checked exactly, and the Hermite forms of ABS and FLINT must be equal.
#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
#include <string>

#include "absla/absla.hpp"
#ifdef HAVE_FLINT
#include <flint/fmpz.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>
#endif
#ifdef HAVE_PARI
#include <pari/pari.h>
#endif

using absla::BigInt;
using absla::IntegerMatrix;
using absla::IntegerVector;

static IntegerMatrix random_integers(std::size_t m, std::size_t n, std::mt19937& g) {
    IntegerMatrix A(m, n);
    for (BigInt& t : A.data) t = BigInt(int(g() % 19) - 9);
    return A;
}

struct Answer {
    double ms = 0;
    bool exact = true;
    std::size_t x = 0, basis = 0;       // bits
};
struct Clock {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double ms() const { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); }
};

static Answer abs_system(const IntegerMatrix& A, const IntegerVector& b, absla::Reduction reduction) {
    Answer out;
    absla::DiophantineOptions o;
    o.reduction = reduction;
    const Clock c;
    const absla::DiophantineResult r = absla::solve_diophantine(A, b, o);
    out.ms = c.ms();
    out.exact = r.status == absla::DiophantineStatus::Solved && absla::multiply(A, r.x) == b;
    out.x = absla::max_bits(r.x);
    out.basis = absla::max_bits(r.null_space.data);
    return out;
}

#ifdef HAVE_FLINT
// A^T: the Hermite form of FLINT works on rows, ours on columns.
static void to_flint_transposed(fmpz_mat_t M, const IntegerMatrix& A) {
    fmpz_mat_init(M, (slong)A.cols, (slong)A.rows);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j) fmpz_set_si(fmpz_mat_entry(M, j, i), A(i, j).to_int64());
}
static Answer flint_system(const IntegerMatrix& A, const IntegerVector& b) {
    Answer out;
    const auto n = (slong)A.cols, m = (slong)A.rows;
    fmpz_mat_t T, H, U, x, rest;
    to_flint_transposed(T, A);
    fmpz_mat_init(rest, 1, m);
    for (slong i = 0; i < m; ++i) fmpz_set_si(fmpz_mat_entry(rest, 0, i), b[(std::size_t)i].to_int64());
    fmpz_mat_init(H, n, m);
    fmpz_mat_init(U, n, n);
    fmpz_mat_init(x, 1, n);
    const Clock c;
    fmpz_mat_hnf_transform(H, U, T);                 // U A^T = H
    // y^T H = b^T by substitution, x^T = y^T U.
    slong rank = 0;
    fmpz_t y;
    fmpz_init(y);
    for (slong i = 0; i < m && rank < n; ++i) {
        if (fmpz_is_zero(fmpz_mat_entry(H, rank, i))) continue;
        out.exact = out.exact && fmpz_divisible(fmpz_mat_entry(rest, 0, i), fmpz_mat_entry(H, rank, i));
        fmpz_divexact(y, fmpz_mat_entry(rest, 0, i), fmpz_mat_entry(H, rank, i));
        for (slong j = i; j < m; ++j) fmpz_submul(fmpz_mat_entry(rest, 0, j), y, fmpz_mat_entry(H, rank, j));
        for (slong j = 0; j < n; ++j) fmpz_addmul(fmpz_mat_entry(x, 0, j), y, fmpz_mat_entry(U, rank, j));
        ++rank;
    }
    fmpz_clear(y);
    fmpz_mat_t N;
    fmpz_mat_init(N, n - rank, n);
    for (slong i = rank; i < n; ++i)
        for (slong j = 0; j < n; ++j) fmpz_set(fmpz_mat_entry(N, i - rank, j), fmpz_mat_entry(U, i, j));
    if (rank < n) {
        fmpz_lll_t how;
        fmpz_lll_context_init_default(how);
        fmpz_lll(N, nullptr, how);
    }
    out.ms = c.ms();
    out.x = (std::size_t)std::labs(fmpz_mat_max_bits(x));
    out.basis = (std::size_t)std::labs(fmpz_mat_max_bits(N));
    fmpz_mat_t r;                                    // x^T A^T = b^T  and  N A^T = 0
    fmpz_mat_init(r, 1, m);
    fmpz_mat_mul(r, x, T);
    for (slong i = 0; i < m; ++i) out.exact = out.exact && fmpz_equal_si(fmpz_mat_entry(r, 0, i), b[(std::size_t)i].to_int64());
    fmpz_mat_clear(r);
    fmpz_mat_init(r, n - rank, m);
    fmpz_mat_mul(r, N, T);
    out.exact = out.exact && fmpz_mat_is_zero(r);
    for (auto* M : {r, N, T, H, U, x, rest}) fmpz_mat_clear(M);
    return out;
}
#endif

#ifdef HAVE_PARI
static GEN to_pari(const IntegerMatrix& A) {
    GEN M = cgetg((long)A.cols + 1, t_MAT);
    for (std::size_t j = 0; j < A.cols; ++j) {
        GEN c = cgetg((long)A.rows + 1, t_COL);
        for (std::size_t i = 0; i < A.rows; ++i) gel(c, (long)i + 1) = stoi((long)A(i, j).to_int64());
        gel(M, (long)j + 1) = c;
    }
    return M;
}
static std::size_t pari_bits(GEN x) { return lg(x) == 1 ? 0 : (std::size_t)gexpo(x) + 1; }
static Answer pari_system(const IntegerMatrix& A, const IntegerVector& b) {
    Answer out;
    const pari_sp mark = avma;
    IntegerMatrix B(b.size(), 1);
    B.data = b;
    const GEN M = to_pari(A), rhs = gel(to_pari(B), 1);
    const Clock c;
    const GEN r = matsolvemod(M, gen_0, rhs, 1);
    out.ms = c.ms();
    out.exact = typ(r) == t_VEC;
    if (out.exact) {
        const GEN x = gel(r, 1), N = gel(r, 2);
        out.exact = gequal(RgM_RgC_mul(M, x), rhs) && (lg(N) == 1 || gequal0(RgM_mul(M, N)));
        out.x = pari_bits(x);
        out.basis = pari_bits(N);
    }
    set_avma(mark);
    return out;
}
#endif

// The Hermite form by all the methods.
static std::vector<std::pair<std::string, Answer>> hermite(const IntegerMatrix& A, bool with_abs) {
    std::vector<std::pair<std::string, Answer>> all;
    absla::HermiteForm f;
    if (with_abs) {
        Answer a;
        const Clock c;
        f = absla::hermite_normal_form(A);
        a.ms = c.ms();
        a.basis = absla::max_bits(f.U.data);
        const IntegerMatrix AU = absla::multiply(A, f.U);
        for (std::size_t i = 0; i < A.rows; ++i)
            for (std::size_t j = 0; j < A.cols; ++j) a.exact = a.exact && (j < f.rank ? AU(i, j) == f.L(i, j) : AU(i, j).is_zero());
        all.push_back({"ABS, L and U", a});
    }
#ifdef HAVE_FLINT
    fmpz_mat_t T, H, U;
    to_flint_transposed(T, A);
    fmpz_mat_init(H, (slong)A.cols, (slong)A.rows);
    fmpz_mat_init(U, (slong)A.cols, (slong)A.cols);
    for (const bool transform : {true, false}) {
        Answer a;
        const Clock c;
        if (transform) fmpz_mat_hnf_transform(H, U, T);
        else fmpz_mat_hnf(H, T);
        a.ms = c.ms();
        if (transform) a.basis = (std::size_t)std::labs(fmpz_mat_max_bits(U));
        for (std::size_t i = 0; with_abs && i < A.rows; ++i)
            for (std::size_t j = 0; j < f.rank; ++j) {
                char* text = fmpz_get_str(nullptr, 10, fmpz_mat_entry(H, j, i));
                a.exact = a.exact && f.L(i, j).to_string() == text;
                flint_free(text);
            }
        all.push_back({transform ? "FLINT, L and U" : "FLINT, L only", a});
    }
    for (auto* M : {T, H, U}) fmpz_mat_clear(M);
#endif
#ifdef HAVE_PARI
    {
        Answer a;
        const pari_sp mark = avma;
        const GEN M = to_pari(A);
        GEN V;
        const Clock c;
        const GEN L = ZM_hnflll(M, &V, 0);
        a.ms = c.ms();
        a.exact = gequal(ZM_mul(M, V), L);
        a.basis = pari_bits(V);
        set_avma(mark);
        all.push_back({"PARI, L and U", a});
    }
#endif
    return all;
}

int main() {
#ifdef HAVE_PARI
    pari_init(2000000000UL, 2);
#endif
    bool exact = true;
    for (const bool square : {false, true}) {
        std::printf("\n%s\n%4s  %-24s %12s %6s %6s   %-16s %12s %6s\n", square ? "SQUARE, m = n" : "UNDERDETERMINED, m = n/2", "n",
                    "1. all the solutions", "ms", "x", "basis", "2. Hermite form", "ms", "U");
        for (const std::size_t n : {20u, 40u, 80u, 160u}) {
            const bool with_abs = n <= 80;
            const int runs = n < 80 ? 3 : 1;
            std::vector<std::pair<std::string, Answer>> systems, forms;
            const auto add = [&](auto& table, const std::string& name, const Answer& a) {
                exact = exact && a.exact;
                for (auto& [known, total] : table)
                    if (known == name) {
                        total.ms += a.ms / runs;
                        total.x = std::max(total.x, a.x);
                        total.basis = std::max(total.basis, a.basis);
                        return;
                    }
                table.push_back({name, a});
                table.back().second.ms /= runs;
            };
            std::mt19937 g(42);
            for (int run = 0; run < runs; ++run) {
                const IntegerMatrix A = random_integers(square ? n : n / 2, n, g);
                const IntegerVector b = absla::multiply(A, random_integers(n, 1, g).data);
                if (with_abs) {
                    add(systems, "ABS", abs_system(A, b, absla::Reduction::EveryStep));
                    add(systems, "ABS without LLL", abs_system(A, b, absla::Reduction::None));
                }
#ifdef HAVE_FLINT
                add(systems, "FLINT", flint_system(A, b));
#endif
#ifdef HAVE_PARI
                add(systems, "PARI", pari_system(A, b));
#endif
                for (const auto& [name, a] : hermite(A, with_abs)) add(forms, name, a);
            }
            for (std::size_t k = 0; k < std::max(systems.size(), forms.size()); ++k) {
                if (k < systems.size())
                    std::printf("%4zu  %-24s %12.2f %6zu %6zu", n, systems[k].first.c_str(), systems[k].second.ms, systems[k].second.x, systems[k].second.basis);
                else std::printf("%4zu  %-24s %12s %6s %6s", n, "", "", "", "");
                if (k < forms.size()) {
                    std::printf("   %-16s %12.2f", forms[k].first.c_str(), forms[k].second.ms);
                    if (forms[k].second.basis) std::printf(" %6zu", forms[k].second.basis);
                }
                std::printf("\n");
            }
            std::fflush(stdout);
        }
    }
    std::printf("\n%s\n", exact ? "All the results are exact." : "SOME RESULTS ARE WRONG");
    return exact ? 0 : 1;
}
