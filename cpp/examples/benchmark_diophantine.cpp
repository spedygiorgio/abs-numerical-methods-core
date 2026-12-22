// benchmark_diophantine.cpp - how large do the numbers of the integer ABS methods become?
//
// Esmaeili, Mahdavi-Amiri and Spedicato (Numer. Math. 90, 2001) and the 2010 review leave the growth
// of the intermediate integers as an open question.  Here it is measured, on random systems with
// entries between -9 and 9 and a known integer solution with entries between -9 and 9:
//   largest   bits of the largest number met in x, in the search directions and in the null-space rows
//             (64 is the limit of ordinary integers)
//   x, basis  bits of the largest entry of the results
//   time      milliseconds, one core
// Every solution is checked exactly.  Averages over three systems.
#include <chrono>
#include <cstdio>
#include <random>

#include "absla/absla.hpp"
using namespace absla;

static IntegerMatrix random_integers(std::size_t m, std::size_t n, std::mt19937& g) {
    IntegerMatrix A(m, n);
    for (BigInt& t : A.data) t = BigInt(int(g() % 19) - 9);
    return A;
}

int main() {
    struct Variant {
        const char* name;
        bool abaffian;  // full n x n Abaffian as printed in the paper
        DiophantineOptions options;
        std::size_t largest_n;  // the growth makes larger cases pointless
    };
    const Variant variants[] = {
        {"NM01, n x n Abaffian, Rosser", true, {GcdRule::Rosser, Reduction::None}, 40},
        {"compact, Blankinship", false, {GcdRule::Blankinship, Reduction::None}, 40},
        {"compact, Rosser", false, {GcdRule::Rosser, Reduction::None}, 80},
        {"compact, Rosser, LLL at the end", false, {GcdRule::Rosser, Reduction::Final}, 40},
        {"compact, Rosser, LLL every step", false, {GcdRule::Rosser, Reduction::EveryStep}, 80},
    };
    bool all_exact = true;
    for (const bool square : {false, true}) {
        std::printf("\n%s\n", square ? "SQUARE SYSTEMS, m = n" : "UNDERDETERMINED SYSTEMS, m = n/2");
        std::printf("%4s  %-34s %9s %6s %6s %10s\n", "n", "method", "largest", "x", "basis", "time (ms)");
        for (std::size_t n : {10u, 20u, 40u, 80u}) {
            for (const Variant& v : variants) {
                if (n > v.largest_n) continue;
                std::mt19937 g(42);
                double largest = 0, x_bits = 0, basis_bits = 0, time = 0;
                const int repeats = 3;
                for (int t = 0; t < repeats; ++t) {
                    const IntegerMatrix A = random_integers(square ? n : n / 2, n, g);
                    const IntegerVector b = multiply(A, random_integers(n, 1, g).data);
                    const auto start = std::chrono::steady_clock::now();
                    const DiophantineResult r = v.abaffian ? solve_diophantine_abaffian(A, b, v.options.gcd_rule)
                                                           : solve_diophantine(A, b, v.options);
                    const std::chrono::duration<double, std::milli> elapsed = std::chrono::steady_clock::now() - start;
                    all_exact = all_exact && r.status == DiophantineStatus::Solved && multiply(A, r.x) == b;
                    largest += double(r.largest_bits) / repeats;
                    x_bits += double(max_bits(r.x)) / repeats;
                    basis_bits += double(max_bits(r.null_space.data)) / repeats;
                    time += elapsed.count() / repeats;
                }
                std::printf("%4zu  %-34s %9.0f %6.0f %6.0f %10.1f\n", n, v.name, largest, x_bits, basis_bits, time);
                std::fflush(stdout);
            }
        }
    }
    std::printf("\n%s\n", all_exact ? "all the solutions are exact" : "ERROR: a solution is wrong");
    return all_exact ? 0 : 1;
}
