// benchmark_smith.cpp - Smith normal form: the scaled extended integer ABS algorithm (smith.hpp) against
// FLINT and PARI, one thread.  Random square matrices with entries between -9 and 9.
//        ABS     smith_normal_form, without and with LLL on the two null-space bases (default)
//        FLINT   fmpz_mat_snf (diagonal only: FLINT 3.0 gives no transformation)
//        PARI    matsnf(A, 1) = [U, V, D] with U A V = D
// Time: milliseconds, average over 3 matrices.  "bits": largest entry of the two transformations.
// The diagonals of ABS, FLINT and PARI must be equal; the ABS transformations are checked by smith.hpp.
#include <chrono>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "absla/absla.hpp"
#ifdef HAVE_FLINT
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#endif
#ifdef HAVE_PARI
#include <pari/pari.h>
#endif

using absla::BigInt;
using absla::IntegerMatrix;

static IntegerMatrix random_integers(std::size_t n, std::mt19937& g) {
    IntegerMatrix A(n, n);
    for (BigInt& t : A.data) t = BigInt(int(g() % 19) - 9);
    return A;
}
struct Clock {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    double ms() const { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); }
};

int main() {
#ifdef HAVE_PARI
    pari_init(2000000000UL, 2);
#endif
    std::printf("%4s | %22s | %22s | %10s | %22s | %s\n", "n", "ABS pure: ms (bits)", "ABS + LLL: ms (bits)", "FLINT: ms",
                "PARI: ms (bits)", "same diagonal");
    for (std::size_t n : {5, 10, 15, 20}) {
        std::mt19937 g{unsigned(n)};
        double t_pure = 0, t_lll = 0, t_flint = 0, t_pari = 0;
        std::size_t b_pure = 0, b_lll = 0, b_pari = 0;
        bool same = true;
        const int reps = 3;
        for (int r = 0; r < reps; ++r) {
            const IntegerMatrix A = random_integers(n, g);
            absla::SmithOptions o;
            o.reduction = absla::Reduction::None;
            Clock c1;
            const absla::SmithForm f0 = absla::smith_normal_form(A, o);
            t_pure += c1.ms();
            o.reduction = absla::Reduction::EveryStep;
            Clock c2;
            const absla::SmithForm f1 = absla::smith_normal_form(A, o);
            t_lll += c2.ms();
            b_pure = std::max({b_pure, absla::max_bits(f0.V.data), absla::max_bits(f0.U.data)});
            b_lll = std::max({b_lll, absla::max_bits(f1.V.data), absla::max_bits(f1.U.data)});
            same = same && f0.diagonal == f1.diagonal;
            // The last divisors can exceed 64 bits: compare them as decimal strings.
            std::vector<std::string> reference;
            for (const BigInt& d : f1.diagonal) reference.push_back(d.to_string());
#ifdef HAVE_FLINT
            fmpz_mat_t M, S;
            fmpz_mat_init(M, (slong)n, (slong)n);
            fmpz_mat_init(S, (slong)n, (slong)n);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) fmpz_set_si(fmpz_mat_entry(M, i, j), (slong)A(i, j).to_int64());
            Clock c3;
            fmpz_mat_snf(S, M);
            t_flint += c3.ms();
            for (std::size_t i = 0; i < reference.size(); ++i)
            {
                char* text = fmpz_get_str(nullptr, 10, fmpz_mat_entry(S, i, i));
                same = same && reference[i] == text;
                flint_free(text);
            }
            fmpz_mat_clear(M);
            fmpz_mat_clear(S);
#endif
#ifdef HAVE_PARI
            const pari_sp mark = avma;
            GEN P = cgetg((long)n + 1, t_MAT);
            for (std::size_t j = 0; j < n; ++j) {
                GEN col = cgetg((long)n + 1, t_COL);
                for (std::size_t i = 0; i < n; ++i) gel(col, (long)i + 1) = stoi((long)A(i, j).to_int64());
                gel(P, (long)j + 1) = col;
            }
            Clock c4;
            const GEN res = matsnf0(P, 1);
            t_pari += c4.ms();
            b_pari = std::max(b_pari, (std::size_t)std::max(gexpo(gel(res, 1)), gexpo(gel(res, 2))) + 1);
            // PARI lists the divisors in decreasing order: d_n, ..., d_1.
            const GEN D = gel(res, 3);
            for (std::size_t i = 0; i < reference.size(); ++i)
            {
                char* text = GENtostr(gcoeff(D, (long)(n - i), (long)(n - i)));
                same = same && reference[i] == text;
                pari_free(text);
            }
            set_avma(mark);
#endif
        }
        std::printf("%4zu | %13.2f (%6zu) | %13.2f (%6zu) | %10.3f | %13.3f (%6zu) | %s\n", n, t_pure / reps, b_pure,
                    t_lll / reps, b_lll, t_flint / reps, t_pari / reps, b_pari, same ? "yes" : "NO");
    }
    return 0;
}
