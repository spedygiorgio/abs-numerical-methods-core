// benchmark_integer_lp.cpp - integer linear programming with at most as many inequalities as unknowns (integer_inequalities.hpp).
//   1. Size of the "cell", the set of points searched by Esmaeili, Mahdavi-Amiri and Spedicato (2001): with the periods of the paper (delta
//      for every inequality) and with the smallest ones.
//   2. Time to find the optimum: shortest path in the group Z^m / Lambda, search one slack at a time, and the default (the search
//      first, then the group).
//
//     benchmark_integer_lp                 both parts
//     benchmark_integer_lp write DIR       writes the problems of part 2 to DIR/problems.txt, for
//                                          scripts/integer_lp_vs_highs.py, with the optimal values found here
#include <chrono>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>

#include "absla/integer_inequalities.hpp"
using namespace absla;

namespace {

double now() { return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

template <class T>
T median(std::vector<T> v) {
    std::sort(v.begin(), v.end());
    return v.empty() ? T() : v[v.size() / 2];
}

IntegerMatrix random_matrix(std::mt19937& g, std::size_t m, std::size_t n, int size) {
    std::uniform_int_distribution<int> d(-size, size);
    IntegerMatrix A(m, n);
    for (BigInt& t : A.data) t = BigInt(d(g));
    return A;
}

struct Problem {
    IntegerMatrix A;
    IntegerVector b, c;
};
// max c'x, A x <= b with c = A'u, u > 0: the only case in which there is something to search.
Problem random_problem(std::mt19937& g, std::size_t m, std::size_t n, int size) {
    std::uniform_int_distribution<int> rhs(-1000, 1000), cost(1, 20);
    Problem p{random_matrix(g, m, n, size), IntegerVector(m), IntegerVector(n)};
    for (std::size_t i = 0; i < m; ++i) {
        p.b[i] = BigInt(rhs(g));
        const BigInt u(cost(g));
        for (std::size_t j = 0; j < n; ++j) p.c[j] += u * p.A(i, j);
    }
    return p;
}

void cells() {
    std::printf("1. Points of the cell, medians of 101 random systems, elements from -5 to 5\n\n");
    std::printf("   m    n         delta   log10 of the points: periods of the paper   smallest periods\n");
    std::mt19937 g(1);
    for (const auto& [m, n] : {std::pair<int, int>{2, 2}, {3, 3}, {4, 4}, {5, 5}, {6, 6}, {8, 8}, {4, 5}, {6, 7}, {6, 9}}) {
        std::vector<double> delta, paper, ours;
        while (delta.size() < 101) {
            const IntegerPolyhedron s = solve_integer_inequalities(random_matrix(g, m, n, 5), IntegerVector(m));
            if (!s.full_rank) continue;
            const double d = std::stod(s.delta.to_string());
            delta.push_back(d);
            paper.push_back((m - 1) * std::log10(d));
            ours.push_back(std::log10(std::stod(s.cell_points.to_string())));
        }
        std::printf("%4d %4d %13.0f %44.1f %18.1f\n", m, n, median(delta), median(paper), median(ours));
    }
}

void optimum(std::FILE* file) {
    if (!file) {
        std::printf("\n2. Time for the optimum (ms), medians of 21 random problems; the search stops after 5 million steps\n\n");
        std::printf("   m    n  elements         delta   optimum < real bound   group: time      steps   search: time      steps  stopped   default: time\n");
    }
    std::mt19937 g(2);
    struct Size { int m, n, size; };
    for (const Size& z : {Size{3, 3, 5}, {4, 4, 5}, {5, 5, 5}, {6, 6, 5}, {7, 7, 5}, {8, 8, 5}, {9, 9, 5}, {4, 4, 20}, {5, 5, 9}, {8, 8, 3}, {10, 12, 2}, {20, 30, 1}}) {
        std::vector<double> delta, group_time, search_time, default_time;
        std::vector<std::int64_t> group_steps, search_steps;
        int gap = 0, stopped = 0, count = 0;
        while (count < 21) {
            const Problem p = random_problem(g, z.m, z.n, z.size);
            const IntegerPolyhedron s = solve_integer_inequalities(p.A, p.b);
            if (!s.full_rank) continue;
            ++count;
            IntegerLpOptions opt;
            double t = now();
            const IntegerLpResult best = solve_integer_lp(p.c, p.A, p.b, opt);
            t = now() - t;
            if (!file) {
                default_time.push_back(t);
                opt.search_first = false;
                t = now();
            }
            const IntegerLpResult r = file ? best : solve_integer_lp(p.c, p.A, p.b, opt);
            if (!file) t = now() - t;
            if (file) {
                std::fprintf(file, "%d %d %d %s\n", z.m, z.n, z.size, r.status == IntegerLpStatus::Optimal ? r.value.to_string().c_str() : "?");
                for (const BigInt& v : p.c) std::fprintf(file, "%s ", v.to_string().c_str());
                for (const BigInt& v : p.A.data) std::fprintf(file, "%s ", v.to_string().c_str());
                for (const BigInt& v : p.b) std::fprintf(file, "%s ", v.to_string().c_str());
                std::fprintf(file, "%.4f\n", t);
                continue;
            }
            delta.push_back(std::stod(s.delta.to_string()));
            gap += r.value < r.bound;
            if (r.by_group) group_time.push_back(t), group_steps.push_back(r.steps);
            opt.max_group = 0;
            t = now();
            const IntegerLpResult q = solve_integer_lp(p.c, p.A, p.b, opt);
            search_time.push_back(now() - t), search_steps.push_back(q.steps);
            stopped += q.status == IntegerLpStatus::StepLimit;
            if (r.by_group && q.status == IntegerLpStatus::Optimal && r.value != q.value) std::printf("THE TWO METHODS DISAGREE\n");
        }
        if (file) continue;
        std::printf("%4d %4d %9d %13.0f %19d/21", z.m, z.n, z.size, median(delta), gap);
        if (group_time.size() > 10) std::printf(" %13.2f %10lld", median(group_time), (long long)median(group_steps));
        else std::printf(" %13s %10s", "-", "-");
        std::printf(" %14.2f %10lld %5d/21 %15.2f\n", median(search_time), (long long)median(search_steps), stopped, median(default_time));
        std::fflush(stdout);
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 3 && !std::strcmp(argv[1], "write")) {
        std::FILE* f = std::fopen((std::string(argv[2]) + "/problems.txt").c_str(), "w");
        if (!f) return std::puts("cannot write there"), 1;
        optimum(f);
        std::fclose(f);
        return 0;
    }
    cells();
    optimum(nullptr);
}
