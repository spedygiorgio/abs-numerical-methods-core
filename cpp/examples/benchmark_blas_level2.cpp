// benchmark_blas_level2.cpp - time of the functions of the C interface that work one constraint or one equation at a time:
// absp_dlp, absp_dqp, absp_dfeasible, absp_dstochastic and the streams.
//
// Usage:  benchmark_blas_level2 [largest n]           (default 400; set OPENBLAS_NUM_THREADS to choose the threads)
// Every time is the smallest of some repetitions, in milliseconds.  To compare two versions of the library run the
// same program with each of them; the results of the measures are in docs/C_API.md.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>

#include "abspack.h"

using Vec = std::vector<double>;

template <class F> static double best_ms(F f) {
    double best = 1e300, total = 0;
    for (int r = 0; r < 3 || (total < 100 && r < 2000); ++r) {
        const auto t = std::chrono::steady_clock::now();
        f();
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count();
        best = std::min(best, ms), total += ms;
        if (total > 3000) break;                             // slow cases: what we have is enough
    }
    return best;
}

int main(int argc, char** argv) {
    const absp_int largest = argc > 1 ? std::atoll(argv[1]) : 400;
    std::printf("BLAS: %s\n%6s %10s %10s %10s %10s %10s %10s %10s\n", absp_blas(), "n", "lp", "qp", "feasible", "stochastic",
                "basic", "min norm", "editable");
    for (absp_int n : {10, 30, 100, 200, 400, 800}) {
        if (n > largest) break;
        const absp_int m = n / 2, k = 2 * n;
        std::mt19937 gen(static_cast<unsigned>(n));
        std::normal_distribution<double> N;
        auto random = [&](absp_int size) {
            Vec v(static_cast<std::size_t>(size));
            for (double& t : v) t = N(gen);
            return v;
        };
        int bad = 0;                                         // statuses different from success
        Vec A = random(m * n), b(m), c(n), x(n), xs = random(n), y0 = random(m);

        // Linear program with a known feasible point |xs| and bounded: c = A'y0 + something positive.
        for (absp_int j = 0; j < n; ++j) {
            c[j] = 1 + std::fabs(N(gen));
            for (absp_int i = 0; i < m; ++i) b[i] += A[i + j * m] * std::fabs(xs[j]), c[j] += A[i + j * m] * y0[i];
        }
        std::printf("%6lld", static_cast<long long>(n));
        auto show = [](double ms) { std::printf(" %10.3f", ms), std::fflush(stdout); };
        show(best_ms([&] {
            bad += absp_dlp(m, n, A.data(), m, b.data(), c.data(), nullptr, 0, 0, x.data(), nullptr, nullptr, nullptr) != 0;
        }));

        // C x <= C xs + something: feasible, about n/3 constraints active at the optimum.
        const Vec C = random(k * n), g = random(n);
        Vec d(k), G(n * n);
        for (absp_int i = 0; i < k; ++i) d[i] = 0.1 * std::fabs(N(gen));
        for (absp_int j = 0; j < n; ++j)
            for (absp_int i = 0; i < k; ++i) d[i] += C[i + j * k] * xs[j];
        for (absp_int j = 0; j < n; ++j) G[j + j * n] = 1 + j % 7;
        Vec q(n);
        for (absp_int j = 0; j < n; ++j) q[j] = 10 * g[j];
        show(best_ms([&] {
            bad += absp_dqp(n, 0, k, G.data(), n, q.data(), nullptr, 1, nullptr, C.data(), k, d.data(), -1, -1, 0, x.data(), nullptr,
                            nullptr, nullptr) != 0;
        }));
        show(best_ms([&] {
            bad += absp_dfeasible(n, 0, k, nullptr, 1, nullptr, C.data(), k, d.data(), -1, -1, 0, x.data(), nullptr, nullptr,
                                  nullptr) != 0;
        }));

        Vec S(m * m), xc(n * n);
        for (absp_int i = 0; i < m; ++i) S[i + i * m] = 0.01;
        show(best_ms([&] {
            bad += absp_dstochastic(0, m, n, A.data(), m, b.data(), S.data(), m, nullptr, nullptr, n, -1, -1, -1, x.data(), xc.data(),
                                    n, nullptr, n, nullptr) != 0;
        }));

        for (int kind : {0, 1, 2})                           // basic, minimum norm, editable
            show(best_ms([&] {
                absp_dstream* s = nullptr;
                bad += absp_dstream_create(kind, n, -1, -1, &s) != 0;
                for (absp_int i = 0; i < m; ++i) bad += absp_dstream_add(s, &A[i], m, b[i], nullptr) != 0;
                absp_dstream_free(s);
            }));
        std::printf("%s\n", bad ? "   (some calls failed)" : "");
    }
}
