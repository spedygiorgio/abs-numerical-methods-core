// benchmark_timing.hpp - repeated timings with their variability, for the benchmark programs.
//
// One timing says little: the machine does other work, changes its clock frequency, and a cloud machine shares its
// processor.  "Best of three" hides this.  Here the methods to compare run in ROUNDS.  In each round every method
// runs once, in random order, so a slow moment of the machine touches all of them and not always the same one.
//
//   * The time of a method is the MEDIAN over the rounds, given with its quartiles.
//   * Two methods are compared through the ratio of their times in the SAME round.  The result is the median ratio,
//     with a 95% confidence interval that makes no assumption on the distribution of the times: it is made of two
//     order statistics, and the number of ratios below the true median is binomial(rounds, 1/2).
//   * A method much faster than the clock can measure is run several times per round.
//   * Work that must not be counted (LAPACK overwrites its input, which has to be copied again) goes in `prepare`.
//
// The interval describes the noise inside one run of the program.  Two runs can differ by more, because the memory is
// placed differently: scripts/benchmark_summary.py puts together the files written by several runs.
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace timing {

struct Method {
    std::string name;
    std::function<void()> run;
    std::function<void()> prepare = [] {};   // not timed, called before each run
};

struct Samples {
    std::string name;
    std::vector<double> seconds;             // one per round, in the order of the rounds
};

struct Interval {
    double median, low, high;
};

// Value at position q (0 = smallest, 1 = largest), interpolated between neighbours.
inline double quantile(std::vector<double> v, double q) {
    std::sort(v.begin(), v.end());
    const double p = q * double(v.size() - 1);
    const std::size_t i = std::size_t(p);
    return i + 1 < v.size() ? v[i] + (p - double(i)) * (v[i + 1] - v[i]) : v[i];
}

// Median and quartiles: half of the rounds fall between low and high.
inline Interval spread(const std::vector<double>& v) { return {quantile(v, 0.5), quantile(v, 0.25), quantile(v, 0.75)}; }

// Median and its 95% confidence interval.  With fewer than 6 values no pair of order statistics reaches 95%: the
// interval is then the whole range, and its level is lower.
inline Interval median_interval(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const int n = int(v.size());
    double term = std::pow(0.5, n), tail = term;     // tail = P(at most k ratios below the true median)
    int k = 0;
    while (tail + term * (n - k) / (k + 1) <= 0.025) {
        term *= double(n - k) / (k + 1);
        tail += term;
        ++k;
    }
    return {quantile(v, 0.5), v[std::size_t(k)], v[std::size_t(n - 1 - k)]};
}

// Ratio of the times of a and b, round by round.
inline Interval ratio(const Samples& a, const Samples& b) {
    std::vector<double> r(a.seconds.size());
    for (std::size_t i = 0; i < r.size(); ++i) r[i] = a.seconds[i] / b.seconds[i];
    return median_interval(r);
}

// Run the methods for the given number of rounds.  shortest: seconds that one measure should last at least.
inline std::vector<Samples> compare(const std::vector<Method>& methods, int rounds, double shortest = 2e-3) {
    auto once = [](const Method& f) {
        f.prepare();
        const auto t = std::chrono::steady_clock::now();
        f.run();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    };
    std::vector<Samples> out;
    std::vector<int> repeat;
    for (const Method& f : methods) {
        once(f);                             // the first call also pays for new memory and empty caches: thrown away
        const double t = once(f);
        repeat.push_back(std::max(1, int(std::ceil(shortest / std::max(t, 1e-7)))));
        out.push_back({f.name, {}});
    }
    std::vector<std::size_t> order(methods.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    std::mt19937 generator(1);
    for (int r = 0; r < rounds; ++r) {
        std::shuffle(order.begin(), order.end(), generator);
        for (std::size_t i : order) {
            double total = 0;
            for (int k = 0; k < repeat[i]; ++k) total += once(methods[i]);
            out[i].seconds.push_back(total / repeat[i]);
        }
    }
    return out;
}

// One line per round: problem,m,n,method,round,seconds.  The header is written by whoever opens the file.
inline void write_csv(std::FILE* f, const std::string& problem, int m, int n, const std::vector<Samples>& all) {
    for (const Samples& s : all)
        for (std::size_t r = 0; r < s.seconds.size(); ++r)
            std::fprintf(f, "%s,%d,%d,%s,%zu,%.9g\n", problem.c_str(), m, n, s.name.c_str(), r, s.seconds[r]);
    std::fflush(f);
}
constexpr const char* csv_header = "problem,m,n,method,round,seconds\n";

}  // namespace timing
