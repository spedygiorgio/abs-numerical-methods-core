// randomised.hpp - RANDOMISED ABS methods: scaled Huang with random scaling vectors and limited memory.
//
// =============================================================================================
// THE METHOD
// =============================================================================================
// In the scaled ABS class step k does not solve equation k but a combination v_k^T A x = v_k^T b of the equations.
// The v_k are free as long as they are independent, so they may be RANDOM, or built from a random sample of the rows.
// With H_1 = I and z_k = w_k = A^T v_k (scaled Huang) the Abaffian is the orthogonal projector on the complement of the
// previous A^T v_j, and one step is
//        y = A^T v ,        p = y - sum_j (p_j^T y / p_j^T p_j) p_j ,        x <- x + (v^T r / p^T p) p ,     r = b - A x .
// Why v^T r and not the scaling vector that belongs to p: the error e = x* - x is orthogonal to all the p_j kept, therefore
//        p^T e = y^T e - sum c_j p_j^T e = y^T e = v^T A e = v^T r .
// The sum runs over the last `memory` - 1 directions (memory counts the direction of the present step):
//        memory = 1       sketch-and-project (Gower and Richtarik 2015) with one vector: randomised Kaczmarz and its variants
//        memory >= rank   an ABS method: it ends after rank(A) independent steps, whatever the v_k (exact arithmetic)
// Every step is the projection of the error on the complement of span(p_j, y), so ||x - x*|| never increases and a larger
// memory cannot make a single step worse.
//
// THE CHOICES OF v (enum Sketch); S is a random sample of `block` rows, d_i = 1/||a_i||^2 if `scale_rows`, 1 otherwise
//        Row             v = e_i , i drawn with probability ||a_i||^2 / ||A||_F^2.  memory = 1: Strohmer-Vershynin Kaczmarz
//        GreedyRow       v = e_i , i the row of S with the largest |r_i| / ||a_i||
//        ResidualBlock   v = sum over S of d_i r_i e_i.       memory = 1: averaged block Kaczmarz with exact line search
//        GaussianBlock   v = sum over S of d_i^(1/2) g_i e_i , g_i normal random numbers
// Known methods found again in the class:
//        ResidualBlock, all the rows, memory = 2                 Craig's method (CG on A A^T), PLSS (Brust and Saunders 2023)
//        ResidualBlock, some rows, full memory, no scaling       RPLSS-GK (Xiao, Li, Needell, arXiv 2607.06917)
//        ResidualBlock, some rows, limited memory                the methods of Sun, Han, Xie, arXiv 2505.20602
// WHAT IS LOST with a sample: with all the rows the directions satisfy a two-term recurrence, and memory = 2 is as
// good as full memory.  With some of the rows this is no longer true and the previous directions must really be stored.
//
// COST of a step: two products with the rows of S (residual and A^T v), and 2 n multiplications for each direction kept.  A PASS is
// nnz(A) multiplications with the elements of A: one iteration of LSQR makes 2.  `passes` counts all of them, stopping tests included;
// `operations` also counts the work on the vectors.  Which of the two matters depends on nnz(A)/n: see docs/RANDOMISED.md.
//
// STOPPING.  ||b - A x|| costs one pass, more than many steps.  It is estimated for free from the rows sampled, and computed only when the
// estimate is below the tolerance, or after 10 passes without a test.
//
// ONLY FOR COMPATIBLE SYSTEMS.  Otherwise there is no x* and the iterates stay at a distance from the least-squares solution, as
// all the Kaczmarz methods do.  From x0 = 0 the limit is the solution of minimum norm.
// =============================================================================================
#pragma once
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <random>

#include "sparse.hpp"

namespace absla {

enum class Sketch { Row, GreedyRow, ResidualBlock, GaussianBlock };

struct RandomisedOptions {
    std::size_t memory = 1;           // directions in use at each step, the new one included
    std::size_t block = 0;            // rows in the sample S; 0 = min(m, max(10, m / 10)).  Not used by Row
    bool scale_rows = true;           // see the choices of v
    double tol = 1e-8;                // stop when ||b - A x|| <= tol ||b||
    double max_passes = 1000;
    double dep_tol = 1e-10;           // a step is skipped if ||p|| <= dep_tol ||y||
    std::uint64_t seed = 1;           // the same seed gives the same run on every system
    // Called after every step with v (length m) and the new x.  For tests and experiments: building v costs m.
    std::function<void(const Vector& v, const Vector& x)> observer;
};

struct RandomisedResult {
    Vector x;
    bool converged = false;
    std::size_t steps = 0;            // steps that changed x
    std::size_t skipped = 0;          // steps with v^T A dependent on the directions kept
    double passes = 0;                // multiplications with elements of A / nnz(A)
    double operations = 0;            // all the multiplications
    double residual = 1;              // ||b - A x|| / ||b||, computed, at the end
};

namespace detail {
// Random numbers defined by formulas and not by the standard library, whose distributions differ from one compiler to the other.
class SketchRandom {
public:
    explicit SketchRandom(std::uint64_t seed) : generator_(seed) {}
    double uniform() { return double(generator_() >> 11) * 0x1.0p-53; }           // in [0, 1)
    std::size_t below(std::size_t n) { return std::min(n - 1, std::size_t(uniform() * double(n))); }
    double normal() {                                                                // Box and Muller
        const double u = 1.0 - uniform();
        return std::sqrt(-2.0 * std::log(u)) * std::cos(6.283185307179586 * uniform());
    }

private:
    std::mt19937_64 generator_;
};
inline void add_multiple(double a, const Vector& p, Vector& y) {                      // y += a p
    for (std::size_t j = 0; j < p.size(); ++j) y[j] += a * p[j];
}
}  // namespace detail

inline RandomisedResult solve_randomised(const SparseMatrix& A, const Vector& b, Sketch sketch = Sketch::ResidualBlock,
                                         const RandomisedOptions& opt = {}, Vector x0 = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_randomised: size of b != rows of A");
    if (!x0.empty() && x0.size() != n) throw std::invalid_argument("absla::solve_randomised: size of x0 != cols of A");
    if (opt.memory == 0) throw std::invalid_argument("absla::solve_randomised: memory must be at least 1");
    if (opt.block > m) throw std::invalid_argument("absla::solve_randomised: block is larger than the number of rows");
    RandomisedResult res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    Vector& x = res.x;
    const double scale = norm(b), nnz = double(std::max<std::size_t>(A.nnz(), 1));
    detail::SketchRandom random(opt.seed);

    double last_test = 0;
    const auto finished = [&] {                                  // the true residual, one pass
        double s = 0;
        for (std::size_t i = 0; i < m; ++i) s += std::pow(b[i] - A.row_dot(i, x.data()), 2);
        res.passes += double(A.nnz()) / nnz;
        res.operations += double(A.nnz() + m);
        last_test = res.passes;
        res.residual = scale > 0 ? std::sqrt(s) / scale : std::sqrt(s);
        return res.converged = res.residual <= opt.tol;
    };
    if (finished()) return res;

    // Rows of zeros say nothing about x: they never enter a sample.
    std::vector<std::size_t> rows;
    std::vector<double> squared(m), cumulative;                  // ||a_i||^2 and their partial sums over `rows`
    double total = 0;
    for (std::size_t i = 0; i < m; ++i) {
        squared[i] = std::pow(A.row_norm(i), 2);
        if (!(squared[i] > 0)) continue;
        rows.push_back(i);
        cumulative.push_back(total += squared[i]);
    }
    if (rows.empty()) return res;
    const std::size_t block = sketch == Sketch::Row ? 1
        : std::min(rows.size(), opt.block ? opt.block : std::max<std::size_t>(10, m / 10));

    // Samples are consecutive pieces of a random permutation: no row twice in a sample, and all of them used equally often.
    std::size_t position = rows.size();
    std::vector<std::size_t> sample(block);
    const auto draw = [&] {
        if (sketch == Sketch::Row) {
            const auto it = std::upper_bound(cumulative.begin(), cumulative.end(), random.uniform() * total);
            sample[0] = rows[std::min<std::size_t>(std::size_t(it - cumulative.begin()), rows.size() - 1)];
            return;
        }
        if (block == rows.size()) {
            sample = rows;
            return;
        }
        if (position + block > rows.size()) {
            for (std::size_t i = rows.size() - 1; i > 0; --i) std::swap(rows[i], rows[random.below(i + 1)]);
            position = 0;
        }
        std::copy_n(rows.begin() + std::ptrdiff_t(position), block, sample.begin());
        position += block;
    };

    struct Direction { Vector p; double pp; };
    std::deque<Direction> window;
    std::vector<double> r(block), v(block);
    Vector y(n, 0.0);
    std::vector<unsigned char> present(n, 0);
    std::vector<std::size_t> used;                                // where y is not zero
    double sampled = 0;                                           // sum of r_i^2 / probability over the rows seen since the last estimate
    std::size_t seen = 0;
    const std::size_t enough = std::max(block, std::min<std::size_t>(m, 100));
    while (res.passes < opt.max_passes) {
        // ---- the sample, its residual, v ----------------------------------------------------------------
        draw();
        double touched = 0;                                       // elements of A used
        for (std::size_t q = 0; q < block; ++q) {
            const std::size_t i = sample[q];
            r[q] = b[i] - A.row_dot(i, x.data());
            touched += double(A.row_ptr[i + 1] - A.row_ptr[i]);
            // Expected value of the term: ||r||^2 in all the cases (rows of zeros excluded).
            sampled += r[q] * r[q] * (sketch == Sketch::Row ? total / squared[i] : double(rows.size()));
        }
        seen += block;
        if (sketch == Sketch::GreedyRow) {
            std::size_t best = 0;
            for (std::size_t q = 1; q < block; ++q)
                if (r[q] * r[q] / squared[sample[q]] > r[best] * r[best] / squared[sample[best]]) best = q;
            std::fill(v.begin(), v.end(), 0.0);
            v[best] = 1.0;
        } else {
            for (std::size_t q = 0; q < block; ++q) {
                const double d = opt.scale_rows ? 1.0 / squared[sample[q]] : 1.0;
                v[q] = sketch == Sketch::Row ? 1.0 : sketch == Sketch::ResidualBlock ? d * r[q] : std::sqrt(d) * random.normal();
            }
        }
        // ---- y = A^T v and tau = v^T r --------------------------------------------------------------------
        for (std::size_t j : used) y[j] = 0.0, present[j] = 0;    // y stays sparse until a direction is subtracted
        used.clear();
        double tau = 0;
        for (std::size_t q = 0; q < block; ++q) {
            if (v[q] == 0.0) continue;
            const std::size_t i = sample[q];
            tau += v[q] * r[q];
            for (std::size_t t = A.row_ptr[i]; t < A.row_ptr[i + 1]; ++t) {
                const std::size_t j = A.col[t];
                if (!present[j]) present[j] = 1, used.push_back(j);
                y[j] += v[q] * A.val[t];
            }
            touched += double(A.row_ptr[i + 1] - A.row_ptr[i]);
        }
        res.passes += touched / nnz;
        res.operations += touched + 3.0 * double(block);
        // ---- p: y without its components along the directions kept.  Twice, against rounding errors, when much is lost ---
        while (window.size() > opt.memory - 1) window.pop_front();
        double yy = 0;
        for (std::size_t j : used) yy += y[j] * y[j];
        double pp = yy;
        res.operations += double(used.size());
        if (!window.empty() && used.size() < n) {                 // from here on y is full
            used.resize(n);
            for (std::size_t j = 0; j < n; ++j) used[j] = j, present[j] = 1;
        }
        for (int turn = 0; turn < 2 && !window.empty(); ++turn) {
            for (const Direction& d : window) detail::add_multiple(-dot(d.p, y) / d.pp, d.p, y);
            const double before = pp;
            pp = dot(y, y);
            res.operations += double(n) * (2.0 * double(window.size()) + 1.0);
            if (pp > 0.5 * before) break;
        }
        if (!(pp > opt.dep_tol * opt.dep_tol * yy)) {
            // y is a combination of the directions kept.  The error is orthogonal to them, so in exact arithmetic these equations are
            // already satisfied and there is nothing to do.  If they are not, the reason is rounding: the window is emptied, and the
            // steps that follow correct the error.
            ++res.skipped;
            double s = 0;
            for (double t : r) s += t * t;
            if (std::sqrt(s / double(block) * double(rows.size())) > opt.tol * scale) window.clear();
        } else {
            // ---- x ----------------------------------------------------------------------------------------
            const double alpha = tau / pp;
            for (std::size_t j : used) x[j] += alpha * y[j];
            res.operations += double(used.size());
            ++res.steps;
            if (opt.memory > 1) window.push_back({y, pp});
            if (opt.observer) {
                Vector full(m, 0.0);
                for (std::size_t q = 0; q < block; ++q) full[sample[q]] = v[q];
                opt.observer(full, x);
            }
        }
        // ---- stop? ------------------------------------------------------------------------------------------
        if (seen >= enough) {
            const double estimate = std::sqrt(sampled / double(seen));
            sampled = 0, seen = 0;
            if (!std::isfinite(estimate)) break;
            if ((estimate <= opt.tol * (scale > 0 ? scale : 1.0) || res.passes - last_test > 10) && finished()) return res;
        }
    }
    finished();
    return res;
}

inline RandomisedResult solve_randomised(const Matrix& A, const Vector& b, Sketch sketch = Sketch::ResidualBlock,
                                         const RandomisedOptions& opt = {}, Vector x0 = {}) {
    return solve_randomised(SparseMatrix::from_dense(A), b, sketch, opt, std::move(x0));
}

}  // namespace absla
