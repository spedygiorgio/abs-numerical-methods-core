// two_step.hpp - ABS methods that satisfy TWO EQUATIONS PER STEP.
//
// =============================================================================================
// SOURCES
// =============================================================================================
//   [AMP04] K. Amini, N. Mahdavi-Amiri, M.R. Peyghami, "ABS-type methods for solving full row rank
//           linear systems using a new rank two update", Bull. Austral. Math. Soc. 70 (2004) 17-34.
//   [ASA17] L. Asadbeigi, M. Paripour, E. Babolian, S. Javadi, "General solution of full row rank
//           linear systems of equations using a new compression ABS model", Math. Sci. 11 (2017)
//           333-343 (open access, CC BY 4.0).
// Both implement the same idea: m equations are solved in ceil(m/2) steps, and the stored part of
// the Abaffian loses two rows per step.
//
// =============================================================================================
// THE IDEA
// =============================================================================================
// A classic ABS step moves x along one direction p = H^T z and fixes ONE equation, because there is
// one unknown, the step length.  To fix two equations with one step length we need both to ask for
// the same step.  The papers get there in two moves (r1, r2 = residuals of the two equations at x):
//
//   1. SCALE the two equations so that their residuals become equal:
//             a1 <- r2 a1,    a2 <- r1 a2         (both residuals are now r1 r2)
//      hence the DIFFERENCE   c = r1 a2 - r2 a1   has residual r1 r2 - r2 r1 = 0: x satisfies it.
//   2. Remove c from the Abaffian (H c = 0).  Then H a1 = H a2 (scaled rows), every direction
//      p = H^T z changes the two residuals by the same amount, and one step cancels both.
//
// So the pair {a1, a2} is replaced by {c, d}: c is already satisfied (no movement needed), d carries
// the whole residual.  Each step makes TWO rank-one reductions of H but ONE update of x.
//
// The two papers differ only in how the reductions are grouped:
//   ASA17  step i:  remove c_i  ->  move x with d_i  ->  remove d_i           (two rank-one updates)
//   AMP04  step i:  remove d_{i-1} AND c_i together  ->  move x with d_i       (one rank-two update;
//          the first step removes only c_1, a last rank-one update removes d_l)
//
// =============================================================================================
// WHAT THIS METHOD REALLY IS  (derived here, not stated in the papers)
// =============================================================================================
// (a) It is a member of the SCALED ABS CLASS (core.hpp) with one-equation steps: the scaling vectors
//           v_{2i-1} = r1 e_{2i} - r2 e_{2i-1}       (gives c, with tau = v^T r = 0)
//           v_{2i}   = r1 e_{2i}   [ASA17]    or   r2 e_{2i-1}   [AMP04]      (gives d)
//     The odd steps have tau = 0, so they update H and leave x alone.  "ceil(m/2) steps" is
//     therefore a different way of COUNTING, not less work: the number of rank reductions is m.
//     params::two_step() below gives these v_i to the generic engine; the tests compare the two.
//     The same trick works for k equations (k-1 combinations with zero residual), even for k = m.
// (b) With the partial-pivoting rule of TwoStepPivot::Sequential the rank-two update of AMP04
//     chooses the same pivots as ASA17 and the iterates coincide.  The maximum-minor rule printed in
//     AMP04 is a (more expensive) complete search on the 2 x 2 pivot.  It is also LESS accurate for
//     large n: x moves along row q of H (largest entry of H d), but the search, made one step later,
//     often deletes two other rows.  The iterates are then no longer basic solutions and grow
//     (`largest_iterate`), while with sequential pivots the row used by x is always deleted.
// (c) With the Huang parameters (z = w = A^T v, H_1 = I) x after 2i equations is the minimum-norm
//     solution, whatever the scaling: it is the block Huang algorithm with block = 2
//     (block_huang.hpp), which needs no scaling because it uses two step lengths.
//
// =============================================================================================
// THE SCALING OF THE PAPERS IS UNSTABLE, A ROTATION IS NOT  (derived here)
// =============================================================================================
// Take ASA17, d = r1 a2 and c = r1 a2 - r2 a1.  If |r2| << |r1|, c and d are almost PARALLEL: the
// information about a1 survives only in the digits of size |r2 / r1|, and removing c from d loses the
// others.  The error is amplified by about |r1 / r2| (for AMP04, d = r2 a1, by |r2 / r1|).  A residual
// which is zero in theory and 1e-17 in practice destroys the step.  (An exact zero is
// harmless, because the papers treat it separately.)
//
// PairScaling::Rotation replaces the scaling by a Givens rotation, with rho = hypot(r1, r2):
//             c = (r1 a2 - r2 a1) / rho      residual 0
//             d = (r1 a1 + r2 a2) / rho      residual rho
// {v_1, v_2} is orthonormal for every r1, r2, so nothing is lost; no special case is needed when
// one residual is zero; products of residuals cannot overflow.  Same cost.  It is the default.
//
// =============================================================================================
// CORRECTIONS TO THE PRINTED ALGORITHMS
// =============================================================================================
//   * AMP04 (3.8)-(3.9): M is defined as an absolute value; the formulas need the SIGNED minor
//     M = eh_r eb_s - eb_r eh_s, otherwise w^T e = -1 when it is negative.
//   * AMP04 Algorithm 2, step (4): beta_{i+1} is printed r_{2i+1}(x_i); it is r_{2i+2}(x_i), as in
//     Algorithm 1.
//   * ASA17 Remarks 2.9 and 3.2: w = 1/(sign(t) t) = 1/|t| gives w^T t = -1 when the pivot t is
//     negative; the required condition w^T t = 1 needs w = 1/t.
//   * ASA17 steps 2(d), 6(d): when both residuals are zero the algorithm jumps to the next pair
//     WITHOUT updating H.  x is right to stay, but the two equations are then not protected and
//     later steps violate them (e.g. any system whose b starts with two zeros, from x0 = 0).
//     The Abaffian must be updated in every case, as AMP04 does.
//
// =============================================================================================
// COMPACT STORAGE
// =============================================================================================
// With H_1 = I and w, z combinations of unit vectors, row k of H becomes zero as soon as k is used
// as a pivot and can be deleted: this is the "compression" of both papers.  The rows that remain
// are, exactly as in implicit_lx.hpp,
//        row j of H = e_j + sum_t K(j, t) e_{piv[t]}            j not yet used as a pivot,
// so only the (n-k) x k block K is stored and updated: about n m^2 ... n^3/3 multiplications for a
// square system (the count given by ASA17, Remark 5.1), the same as Gaussian elimination and as the
// ordinary implicit LX.
// =============================================================================================
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core.hpp"

namespace absla {

enum class TwoStepVariant {
    TwoRankOne,   // ASA17, Algorithm 2: remove c, move x, remove d
    RankTwo       // AMP04, Algorithm 2: one rank-two update removes the old d and the new c
};
enum class PairScaling {
    Rotation,     // Givens rotation of the two equations (derived here, stable; default)
    Residuals     // products with the residuals, as printed in both papers
};
enum class TwoStepPivot {
    Sequential,   // largest entry for the first vector, then largest entry for the second: O(n)
    MaxMinor      // AMP04 step 7(a): largest 2 x 2 minor, O(n^2) per step (RankTwo variant only)
};

struct TwoStepOptions {
    TwoStepVariant variant = TwoStepVariant::TwoRankOne;
    PairScaling scaling = PairScaling::Rotation;
    TwoStepPivot pivot = TwoStepPivot::Sequential;
    double dep_tol = auto_tol;     // ||H y|| <= dep_tol ||y|| : y depends on the previous equations
    double res_tol = 1e-8;         // compatibility of a dependent equation (as Options::res_tol)
    bool null_space = false;       // also return a basis Z of Null(A)
    bool keep_iterates = false;    // store x after every step
};

struct TwoStepResult {
    Vector x;                          // solution
    std::size_t rank = 0;              // number of rank reductions = independent equations
    std::size_t steps = 0;             // updates "two equations at a time": ceil(m/2) at the end
    std::size_t redundant = 0;         // dependent (and compatible) combinations skipped
    bool compatible = true;            // false if the system has no solution
    bool breakdown = false;            // RankTwo only: the rows are dependent, the method is undefined
    std::size_t failed_row = 0;        // first row of the pair where we stopped
    std::string message;
    std::vector<std::size_t> pivots;   // deleted rows of H, in order
    Matrix Z;                          // n x (n-rank), A Z = 0       (only if options.null_space)
    std::vector<Vector> iterates;      // x after each step           (only if options.keep_iterates)
    double multiplications = 0;        // multiplications and divisions done (to check the papers)
    double largest_iterate = 0;        // max |x_i| entry over all steps: growth means lost digits

    // General solution x + Z q (needs options.null_space); q has n - rank entries.
    Vector general_solution(const Vector& q) const {
        if (q.size() != Z.cols) throw std::invalid_argument("TwoStepResult::general_solution: wrong size of q");
        Vector y = x;
        if (Z.cols > 0)                    // Z has no columns when the solution is unique
            for (std::size_t i = 0; i < Z.rows; ++i) y[i] += dot(Z.row(i), q.data(), Z.cols);
        return y;
    }
};

namespace detail {

// The compressed Abaffian: rows not yet deleted, and their nontrivial entries K (see above).
class CompressedAbaffian {
public:
    CompressedAbaffian(std::size_t n, std::size_t capacity) : n_(n), K_(n, capacity), rows_(n) {
        for (std::size_t j = 0; j < n; ++j) rows_[j] = j;
        piv.reserve(capacity);
    }
    std::vector<std::size_t> piv;      // deleted rows, in order of deletion
    double multiplications = 0;

    std::size_t size() const { return rows_.size(); }     // rows still stored

    // s = H y; s[q] refers to the stored row rows_[q].
    void apply(const Vector& y, Vector& s) {
        const std::size_t T = piv.size();
        g_.resize(T);
        for (std::size_t t = 0; t < T; ++t) g_[t] = y[piv[t]];       // gather once: contiguous loop below
        s.resize(rows_.size());
        for (std::size_t q = 0; q < rows_.size(); ++q)
            s[q] = y[rows_[q]] + dot(K_.row(rows_[q]), g_.data(), T);
        multiplications += double(rows_.size()) * T;
    }

    // x <- x - gamma H^T e_q, that is, x moves along the stored row q.
    void move(Vector& x, double gamma, std::size_t q) {
        const std::size_t k = rows_[q];
        x[k] -= gamma;
        for (std::size_t t = 0; t < piv.size(); ++t) x[piv[t]] -= gamma * K_(k, t);
        multiplications += double(piv.size());
    }

    // Rank-one update  H <- H - s w^T H  with w = e_q / s_q, then delete row q (which became zero).
    void remove_one(const Vector& s, std::size_t q) {
        const std::size_t T = piv.size(), k = rows_[q];
        const double* Kk = K_.row(k);
        for (std::size_t j = 0; j < rows_.size(); ++j) {
            if (j == q) continue;
            const double f = s[j] / s[q];
            double* Kj = K_.row(rows_[j]);
            for (std::size_t t = 0; t < T; ++t) Kj[t] -= f * Kk[t];
            Kj[T] = -f;                                  // from the unit entry of row k
        }
        multiplications += double(rows_.size() - 1) * (T + 1);
        piv.push_back(k);
        rows_.erase(rows_.begin() + std::ptrdiff_t(q));
    }

    // Rank-two update of AMP04 (2.17):  H <- H - eh w^T H - eb wb^T H,  eh = H d, eb = H c, with
    //      w  = ( eb_s e_r - eb_r e_s) / M,     wb = (-eh_s e_r + eh_r e_s) / M,
    //      M  = eh_r eb_s - eb_r eh_s   (SIGNED, see the corrections above),
    // so that w^T eh = 1, w^T eb = 0, wb^T eh = 0, wb^T eb = 1; rows r and s become zero.
    void remove_two(const Vector& eh, const Vector& eb, std::size_t r, std::size_t s) {
        const std::size_t T = piv.size(), kr = rows_[r], ks = rows_[s];
        const double M = eh[r] * eb[s] - eb[r] * eh[s];
        const double *Kr = K_.row(kr), *Ks = K_.row(ks);
        const double ur = eb[s] / M, us = -eb[r] / M, vr = -eh[s] / M, vs = eh[r] / M;
        for (std::size_t j = 0; j < rows_.size(); ++j) {
            if (j == r || j == s) continue;
            const double f = eh[j] * ur + eb[j] * vr;     // coefficient of row r of H
            const double g = eh[j] * us + eb[j] * vs;     // coefficient of row s of H
            double* Kj = K_.row(rows_[j]);
            for (std::size_t t = 0; t < T; ++t) Kj[t] -= f * Kr[t] + g * Ks[t];
            Kj[T] = -f;
            Kj[T + 1] = -g;
        }
        multiplications += double(rows_.size() - 2) * (2 * T + 4) + 6;
        piv.push_back(kr);
        piv.push_back(ks);
        rows_.erase(rows_.begin() + std::ptrdiff_t(std::max(r, s)));
        rows_.erase(rows_.begin() + std::ptrdiff_t(std::min(r, s)));
    }

    // The stored rows, as columns of an n x (n-k) matrix: a basis of the null space at the end.
    Matrix null_basis() const {
        Matrix Z(n_, rows_.size());
        for (std::size_t q = 0; q < rows_.size(); ++q) {
            Z(rows_[q], q) = 1.0;
            for (std::size_t t = 0; t < piv.size(); ++t) Z(piv[t], q) = K_(rows_[q], t);
        }
        return Z;
    }

private:
    std::size_t n_;
    Matrix K_;
    std::vector<std::size_t> rows_;
    Vector g_;
};

inline std::size_t index_of_largest(const Vector& s) {
    std::size_t q = 0;
    for (std::size_t j = 1; j < s.size(); ++j)
        if (std::fabs(s[j]) > std::fabs(s[q])) q = j;
    return q;
}

// Coefficients of the two combinations of a pair of equations with residuals r1, r2:
//      c = c1 a1 + c2 a2  has residual 0,      d = d1 a1 + d2 a2  has residual rho.
struct PairCombination { double c1, c2, d1, d2, rho; };

inline PairCombination combine_pair(double r1, double r2, PairScaling scaling, TwoStepVariant variant) {
    const bool amp = variant == TwoStepVariant::RankTwo;     // AMP04 moves with a1, ASA17 with a2
    if (r1 == 0 && r2 == 0) {                                // both already satisfied: x will not move
        if (scaling == PairScaling::Rotation) return {0, 1, 1, 0, 0};
        return amp ? PairCombination{-1, 1, 1, 0, 0} : PairCombination{-1, 1, 0, 1, 0};
    }
    if (scaling == PairScaling::Rotation) {
        const double rho = std::hypot(r1, r2);
        return {-r2 / rho, r1 / rho, r1 / rho, r2 / rho, rho};
    }
    // Papers.  A zero residual is first cured by replacing that equation with the sum of the two.
    // (s1, s2) below are the rows after this replacement, written as combinations of (a1, a2).
    double s11 = 1, s12 = 0, s21 = 0, s22 = 1;
    if (r1 == 0) s12 = 1, r1 = r2;
    else if (r2 == 0) s21 = 1, r2 = r1;
    s11 *= r2, s12 *= r2;                                    // a1 <- r2 a1
    s21 *= r1, s22 *= r1;                                    // a2 <- r1 a2
    const double d1 = amp ? s11 : s21, d2 = amp ? s12 : s22;
    return {s21 - s11, s22 - s12, d1, d2, r1 * r2};
}

}  // namespace detail

// ---------------------------------------------------------------------------------------------
// Solve A x = b two equations at a time.
//
// Redundant and incompatible equations.  The papers assume full row rank.  TwoRankOne handles the
// general case as the other solvers do: a combination y with H y = 0 is skipped if its residual is
// zero, otherwise the system has no solution.  It is safe with PairScaling::Rotation; with
// PairScaling::Residuals the instability described above can make an independent equation look
// dependent.  RankTwo stops with `breakdown` (its rank-two update is undefined, AMP04 Theorem 5).
//
// An odd last equation is processed alone, with an ordinary ABS step (AMP04, Remark 1).
// ---------------------------------------------------------------------------------------------
inline TwoStepResult solve_two_step(const Matrix& A, const Vector& b, TwoStepOptions opt = {}, Vector x0 = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_two_step: size of b != rows of A");
    if (opt.pivot == TwoStepPivot::MaxMinor && opt.variant != TwoStepVariant::RankTwo)
        throw std::invalid_argument("absla::solve_two_step: MaxMinor needs the RankTwo variant");
    const double dep_tol = resolve_tol(opt.dep_tol, m, n);
    const double tiny = std::numeric_limits<double>::min();

    TwoStepResult res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    if (res.x.size() != n) throw std::invalid_argument("absla::solve_two_step: size of x0 != cols of A");
    Vector& x = res.x;
    detail::CompressedAbaffian H(n, std::min(m, n));
    double other = 0;                                    // multiplications outside H

    Vector c(n), d(n), sc, sd;
    bool pending = false;                                // RankTwo: d of the previous step still in H

    auto depends = [&](const Vector& s, const Vector& y) {
        return H.size() == 0 || norm(s) <= dep_tol * std::max(norm(y), tiny);
    };
    auto stop = [&](bool breakdown, std::size_t row, const char* why) {
        if (breakdown) res.breakdown = true;
        else res.compatible = false;
        res.failed_row = row;
        res.message = why;
    };
    const char* const need_full_rank = "dependent rows: the rank-two update needs full row rank (use TwoRankOne)";

    // Move x along H^T e_q so that the equation d (residual rho, s = H d) is satisfied.
    auto step_x = [&](double rho, const Vector& s, std::size_t q) {
        if (rho != 0) H.move(x, rho / s[q], q);          // rho = 0: gamma = 0, x stays
    };
    // One ordinary ABS step for the equation y with residual rho: test, move x, reduce H.
    auto single = [&](const Vector& y, double rho, double scale, std::size_t row) {
        H.apply(y, sd);
        if (depends(sd, y)) {
            if (std::fabs(rho) <= opt.res_tol * std::max(scale, tiny)) { ++res.redundant; return true; }
            stop(false, row, "incompatible system");
            return false;
        }
        const std::size_t q = detail::index_of_largest(sd);
        step_x(rho, sd, q);
        H.remove_one(sd, q);
        return true;
    };
    // RankTwo: remove the d of the previous step alone (before an odd last equation, or at the end).
    // sd = H d is still the one computed for the x step: H has not changed since then.
    auto flush = [&] {
        if (!pending) return;
        pending = false;
        H.remove_one(sd, detail::index_of_largest(sd));
    };

    bool ok = true;
    for (std::size_t i = 0; ok && i < m; i += 2) {
        const double* a1 = A.row(i);
        const double r1 = dot(a1, x.data(), n) - b[i];
        other += double(n);
        const double nx = norm(x);

        if (i + 1 == m) {                                // ---- odd m: one equation left ----
            flush();
            const Vector y(a1, a1 + n);
            ok = single(y, r1, std::fabs(b[i]) + norm(y) * nx, i);
        } else {
            const double* a2 = A.row(i + 1);
            const double r2 = dot(a2, x.data(), n) - b[i + 1];
            const detail::PairCombination k = detail::combine_pair(r1, r2, opt.scaling, opt.variant);
            for (std::size_t j = 0; j < n; ++j) c[j] = k.c1 * a1[j] + k.c2 * a2[j];
            other += 5.0 * double(n);                    // residual and the two combinations
            // size of the terms of the equation d, to judge whether rho is "zero"
            const double scale = std::fabs(k.d1) * (std::fabs(b[i]) + norm(a1, n) * nx) +
                                 std::fabs(k.d2) * (std::fabs(b[i + 1]) + norm(a2, n) * nx);

            if (opt.variant == TwoStepVariant::TwoRankOne) {
                // ---- ASA17 ----  c has zero residual by construction: H changes, x does not.
                ok = single(c, 0.0, 1.0, i);
                for (std::size_t j = 0; j < n; ++j) d[j] = k.d1 * a1[j] + k.d2 * a2[j];
                if (ok) ok = single(d, k.rho, scale, i);
            } else {
                // ---- AMP04 ----
                H.apply(c, sc);                          // eb = H c   (H still contains the old d)
                if (!pending) {                          // first step: rank-one update with c
                    if (depends(sc, c)) { stop(true, i, need_full_rank); ok = false; }
                    else H.remove_one(sc, detail::index_of_largest(sc));
                } else {
                    // eh = H d, d = equation of the previous step: it is still in sd (the paper
                    // computes it again in step (6); reusing it brings the cost down to ASA17's)
                    std::size_t r = 0, s = 0;
                    double best = 0;                     // |minor| of the chosen pair of rows
                    if (H.size() >= 2) {
                        if (opt.pivot == TwoStepPivot::MaxMinor) {
                            for (std::size_t p = 0; p + 1 < sd.size(); ++p)
                                for (std::size_t q = p + 1; q < sd.size(); ++q) {
                                    const double M = std::fabs(sd[p] * sc[q] - sc[p] * sd[q]);
                                    if (M > best) best = M, r = p, s = q;
                                }
                            other += double(sd.size()) * double(sd.size() - 1);
                        } else {
                            // Partial pivoting: r = largest entry of eh; then s = largest entry of
                            // eb after eh has been eliminated.  It is what two rank-one updates do.
                            r = detail::index_of_largest(sd);
                            if (sd[r] != 0) {
                                const double f = sc[r] / sd[r];
                                for (std::size_t q = 0; q < sd.size(); ++q) {
                                    const double M = std::fabs((sc[q] - f * sd[q]) * sd[r]);
                                    if (q != r && M > best) best = M, s = q;
                                }
                            }
                            other += 2.0 * double(sd.size());
                        }
                    }
                    // minor = 0 for every pair <=> H d and H c parallel (AMP04, Theorem 5)
                    // (written so that NaN stops here too: r and s are two different rows only if best > 0)
                    if (!(best > dep_tol * std::max(norm(d) * norm(c), tiny))) {
                        stop(true, i, need_full_rank);
                        ok = false;
                    } else {
                        H.remove_two(sd, sc, r, s);
                    }
                }
                pending = false;
                if (ok) {
                    for (std::size_t j = 0; j < n; ++j) d[j] = k.d1 * a1[j] + k.d2 * a2[j];
                    H.apply(d, sd);
                    if (depends(sd, d)) { stop(true, i, need_full_rank); ok = false; }
                    else {
                        step_x(k.rho, sd, detail::index_of_largest(sd));
                        pending = true;                  // d leaves H at the next step
                    }
                }
            }
        }
        if (ok) {
            ++res.steps;
            for (double v : x) res.largest_iterate = std::max(res.largest_iterate, std::fabs(v));
            if (opt.keep_iterates) res.iterates.push_back(x);
        }
    }
    if (ok) flush();                                     // AMP04 (2.21): needed for the general solution

    res.rank = H.piv.size();
    if (opt.null_space) res.Z = H.null_basis();
    res.multiplications = H.multiplications + other;
    res.pivots = std::move(H.piv);
    return res;
}

// ---------------------------------------------------------------------------------------------
// The same method as a choice of parameters of the general scaled ABS class (point (a) above), for
// solve_generic: v_{2i-1}, v_{2i} are the coefficients of c and d.
//   huang = false : z = w = e_k, k = argmax |s|     (the compressed algorithms above)
//   huang = true  : z = w = A^T v                    (minimum-norm iterates; AMP04 Remark 4)
// It is meant for tests and study: the engine keeps H as a dense matrix.
// ---------------------------------------------------------------------------------------------
namespace params {
inline Parameters two_step(bool huang = false, PairScaling scaling = PairScaling::Rotation) {
    Parameters P;
    auto k = std::make_shared<detail::PairCombination>();   // combination chosen at the odd step
    P.v = [k, scaling](const State& st) {
        const std::size_t m = st.A.rows, i = st.i, first = i - i % 2;
        if (first + 1 == m) return unit(m, i);              // odd last equation, alone
        if (i == first) *k = detail::combine_pair(st.r[i], st.r[i + 1], scaling, TwoStepVariant::TwoRankOne);
        Vector v(m, 0.0);
        v[first] = i == first ? k->c1 : k->d1;
        v[first + 1] = i == first ? k->c2 : k->d2;
        return v;
    };
    if (huang) {
        P.z = [](const State& st) { return st.s; };         // H A^T v; for H_1 = I the same as z = A^T v
    } else {
        P.z = [](const State& st) { return unit(st.s.size(), detail::index_of_largest(st.s)); };
    }
    P.name = huang ? "two-step Huang" : "two-step LX";
    return P;
}
}  // namespace params

}  // namespace absla
