// test_memory.cpp - data that made the library read or write outside its arrays, and memory that ends in the middle of a call.
//
// The numbers returned matter little here: what counts is that each call ends with a status or a C++ exception.  Without a
// tool many of these errors are silent, therefore the header-only core is compiled here with the checks of the standard library, and
// the CI runs this program under the sanitizers and under Valgrind too.
#ifndef _GLIBCXX_ASSERTIONS
#define _GLIBCXX_ASSERTIONS                 // GNU: vector[i] and back() stop the program outside the array
#endif
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <new>

#include "absla/banded.hpp"
#include "absla/banded_qr.hpp"
#include "absla/blocked_lx.hpp"
#include "absla/diophantine.hpp"
#include "absla/incomplete_cholesky.hpp"
#include "absla/incremental.hpp"
#include "absla/limited_memory.hpp"
#include "absla/linear_inequalities.hpp"
#include "absla/optimal_scaling.hpp"
#include "absla/sparse_lx.hpp"
#include "absla/two_step.hpp"
#include "abspack.h"
#include "testing.hpp"

// ---- memory that ends at the k-th request --------------------------------------------------------------------------
// These operators replace those of the whole program.  The library uses them too, except where a shared library keeps its own (Windows):
// there no request fails and the loops of out_of_memory() end at the first turn.  Valgrind replaces them again, unless it is started
// with --soname-synonyms=somalloc=nouserintercepts.
namespace {
long requests_left = -1;                    // -1: never fail
bool refuse() { return requests_left >= 0 && requests_left-- == 0; }
}  // namespace
void* operator new(std::size_t n) {
    void* p = refuse() ? nullptr : std::malloc(n ? n : 1);
    if (!p) throw std::bad_alloc();
    return p;
}
void* operator new[](std::size_t n) { return operator new(n); }
void* operator new(std::size_t n, const std::nothrow_t&) noexcept { return refuse() ? nullptr : std::malloc(n ? n : 1); }
void* operator new[](std::size_t n, const std::nothrow_t& t) noexcept { return operator new(n, t); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { std::free(p); }

using namespace testing;
using absla::Matrix;
using absla::Vector;

namespace {

const double nan = std::numeric_limits<double>::quiet_NaN();

// Runs f and accepts any C++ exception: the program must only survive.
bool survives(const std::function<void()>& f) {
    try {
        f();
    } catch (const std::exception&) {
    }
    return true;
}

// n equations that fix every unknown, then one more whose norm overflows.  With dep_tol = 0 the test of dependence compares with
// 0 * infinity = NaN, and the pivot was looked for among no columns.
void test_one_equation_too_many() {
    const std::size_t n = 4;
    Matrix A(n + 1, n);
    for (std::size_t i = 0; i < n; ++i) A(i, i) = 1;
    for (std::size_t j = 0; j < n; ++j) A(n, j) = 1.7e308;
    const Vector b(n + 1, 0.0);
    absla::ImplicitOptions o;
    o.dep_tol = 0;
    check(absla::solve_implicit(A, b, o).rank == n, "implicit LX: all the columns used, then a row of infinite norm");
    check(absla::solve_implicit_blocked(A, b, o, 2).rank == n, "  blocked");
    absla::SparseLxOptions so;
    so.dep_tol = 0;
    check(survives([&] { absla::solve_sparse_lx(absla::SparseMatrix::from_dense(A), b, so); }), "  sparse");
    for (int kind : {ABSP_STREAM_BASIC, ABSP_STREAM_MINNORM, ABSP_STREAM_EDITABLE}) {
        absp_dstream* s = nullptr;
        absp_dstream_create(kind, absp_int(n), 0, -1, &s);
        for (std::size_t i = 0; i <= n; ++i) absp_dstream_add(s, A.row(i), 1, 0, nullptr);
        absp_int rank = -1;
        Vector x(n);
        check(absp_dstream_solution(s, x.data(), &rank) == ABSP_OK && rank == absp_int(n), "  stream: the rank is not larger than n");
        absp_dstream_free(s);
    }
}

// A change of a stream without equations, with tolerances that call everything dependent.
void test_empty_stream() {
    const double v[3] = {1, 2, 3};
    bool ok = true;
    for (double tol : {-1.0, 0.0, 1.0, 10.0}) {
        absp_dstream* s = nullptr;
        absp_dstream_create(ABSP_STREAM_EDITABLE, 3, tol, -1, &s);
        absp_int removed = 7;
        ok = ok && absp_dstream_rank_one(s, nullptr, v, &removed) == ABSP_OK && removed == -1;
        absp_dstream_free(s);
    }
    check(ok, "stream without equations: rank-one change");
}

// The product of the sizes of a matrix does not fit in 64 bits.  With 0 rows or columns no array of the caller is needed.
void test_impossible_sizes() {
    absp_integers *L = nullptr, *U = nullptr;
    const absp_int n = absp_int(1) << 32;
    const bool ok = absp_ihermite(0, n, nullptr, 1, 0, &L, &U, nullptr, nullptr) == ABSP_NO_MEMORY && !L && !U;
    check(ok, "integers: sizes whose product overflows");
    bool refused = false;
    try {
        absla::SparseMatrix::from_triplets(std::numeric_limits<std::size_t>::max(), 1, {});
    } catch (const std::length_error&) {
        refused = true;
    }
    check(refused, "sparse matrix: too many rows");
}

// Only for the C++ headers: the C interface refuses NaN.  std::sort can leave the array when the order is not consistent, and
// this happens with NaN and more than 16 elements.
void test_nan() {
    const std::size_t n = 40;
    Matrix A = random_matrix(n, n, 3);
    for (std::size_t i = 0; i < n; i += 3) A(i, i) = nan;
    check(std::isnan(absla::singular_values(A)[0]), "NaN: singular values");
    check(survives([&] { absla::solve_two_step(A, Vector(n, 1.0)); }), "NaN: two equations per step");
    absla::InequalityOptions o;
    o.stage_two = absla::InequalityOptions::StageTwo::ParallelBlocks;
    check(survives([&] { absla::solve_linear_inequalities(A, Vector(n, -1.0), o); }), "NaN: linear inequalities");
    Matrix G(n, n, nan);
    for (std::size_t i = 0; i < n; ++i) G(i, i) = 1;
    absla::SparseMatrix S = absla::SparseMatrix::from_dense(Matrix(n, n, 1.0));
    S.val = G.data;
    absla::IncompleteCholeskyOptions few;
    few.fill = 0;
    check(!absla::incomplete_cholesky(S, few).ok, "NaN: incomplete Cholesky");
}

// Data near the limits of double precision in the sparse updates, and extreme integers.
void test_extreme_updates() {
    const absp_int ptr[4] = {0, 2, 5, 7}, col[7] = {0, 1, 0, 1, 2, 1, 2};
    double out[7];
    bool ok = true;
    for (double size : {1e-320, 1e-300, 1.0, 1e300, 1.7e308})
        for (double step : {0.0, 1e-320, 1e-300, 1.0, 1e300, 1.7e308})
            for (double change : {0.0, 1e-320, 1.0, 1.7e308})
                for (int method = ABSP_SECANT_EXPLICIT; method <= ABSP_SECANT_DEFINITE; ++method) {
                    const double val[7] = {size, size, size, -size, 0, 0, size}, d[3] = {step, 0, -step}, y[3] = {change, change, 1};
                    const int status = absp_dsparse_secant(method, 3, 3, ptr, col, val, nullptr, d, y, out, nullptr);
                    ok = ok && (status == ABSP_OK || status == ABSP_INCOMPATIBLE || status == ABSP_NOT_POSITIVE_DEFINITE ||
                                status == ABSP_NOT_CONVERGED);
                }
    check(ok, "sparse secant: numbers near the limits of double precision");
    const int64_t low = std::numeric_limits<int64_t>::min(), high = std::numeric_limits<int64_t>::max();
    ok = true;
    for (int64_t a : {low, high, int64_t(1)})
        for (int64_t c : {low, high, int64_t(0)}) {
            const int64_t A[4] = {a, 3, high, low}, b[2] = {low, high}, w[2] = {c, high};
            absp_integers *x = nullptr, *ray = nullptr;
            const int status = absp_ilp(2, 2, w, A, 2, b, 1000, &x, nullptr, &ray, nullptr);
            ok = ok && (status == ABSP_OK || status == ABSP_UNBOUNDED || status == ABSP_NOT_CONVERGED || status == ABSP_DEPENDENT_ROWS);
            absp_integers_free(x), absp_integers_free(ray);
        }
    check(ok, "integer programming: the largest 64-bit numbers");
}

void test_negative_tolerance() {
    // A zero row with a negative tolerance (which elsewhere means "choose it"): there is no pivot.
    absla::BandMatrix B(3, 3, 1, 1);
    B(0, 0) = B(2, 2) = 1;
    absla::BandedOptions o;
    o.dep_tol = -1;
    check(absla::solve_banded(B, {1, 0, 1}, o).rank == 2, "banded: zero row and negative tolerance");
}

void write(const char* path, const char* text) {
    std::FILE* f = std::fopen(path, "w");
    std::fputs(text, f);
    std::fclose(f);
}
void test_wrong_files() {
    const char* path = "test_memory.mtx";
    bool ok = true;
    for (const char* body : {"2 2 1\n0 1 5\n", "2 2 1\n3 1 5\n", "2 2 1\n1 -1 5\n", "2 2 3\n1 1 5\n", "", "x\n",
                             "18446744073709551615 1 0\n"}) {
        write(path, (std::string("%%MatrixMarket matrix coordinate real general\n") + body).c_str());
        bool refused = false;
        try {
            absla::read_matrix_market(path);
        } catch (const std::exception&) {
            refused = true;
        }
        ok = ok && refused;
    }
    std::remove(path);
    check(ok, "Matrix Market: wrong indices and sizes are refused");
}

// Repeats a call, refusing the 1st, 2nd, 3rd... request of memory, until the call needs no more.  Under the sanitizers and
// Valgrind this also finds the memory that is not released.
void out_of_memory(const char* what, const std::function<int()>& call) {
    bool ok = true;
    long k = 0;
    for (;; ++k) {
        requests_left = k;
        const int status = call();
        const bool refused = requests_left < 0;
        requests_left = -1;
        if (!refused) {
            ok = ok && status == ABSP_OK;
            break;
        }
        ok = ok && (status == ABSP_NO_MEMORY || status == ABSP_OK);   // OK: std::stable_sort does without
    }
    check(ok, std::string("memory ends in ") + what);
}

int residuals(const double* x, const double*, double* r, void*) {
    r[0] = x[0] * x[0] - 2, r[1] = x[0] * x[1] - 1;
    return 0;
}
int equations(absp_int i, const double* x, double* f, void*) {
    double r[2];
    residuals(x, nullptr, r, nullptr);
    if (i < 0) f[0] = r[0], f[1] = r[1];
    else f[0] = r[i];
    return 0;
}

void test_out_of_memory() {
    const absp_int n = 6, m = 4;
    const Matrix R = random_matrix(n, n, 5);
    const Vector ones(n, 1.0);
    Vector A = R.data, G = absla::matmul(R, absla::transpose(R)).data, b(n), x(n * n), y(n), z(n);
    for (absp_int i = 0; i < n; ++i)
        for (absp_int j = 0; j < n; ++j) b[i] += A[i + j * n];                      // the solution is 1, 1, 1...
    out_of_memory("absp_dsolve", [&] { return absp_dsolve(n, n, 1, A.data(), n, b.data(), n, -1, -1, x.data(), n, nullptr); });
    out_of_memory("absp_dlstsq", [&] { return absp_dlstsq(n, m, 1, A.data(), n, b.data(), n, -1, x.data(), n, nullptr); });
    out_of_memory("absp_dnullspace", [&] { return absp_dnullspace(m, n, A.data(), n, -1, x.data(), n, nullptr); });
    out_of_memory("absp_dlp", [&] {
        return absp_dlp(m, n, A.data(), n, b.data(), ones.data(), ones.data(), 0, 0, x.data(), y.data(), nullptr, nullptr);
    });
    out_of_memory("absp_dqp", [&] {
        return absp_dqp(n, 1, m, G.data(), n, ones.data(), A.data() + 4, n, b.data() + 4, A.data(), n, b.data(), 0, -1, 0, x.data(),
                        y.data(), z.data(), nullptr);
    });
    out_of_memory("a sequence of quadratic programs", [&] {
        absp_dqp_sequence* s = nullptr;
        int status = absp_dqp_create(n, 1, m, G.data(), n, A.data() + 4, n, A.data(), n, 0, -1, 0, &s);
        for (int t = 0; t < 3 && !status; ++t) {
            const double g[6] = {1.0 - t, 1.0, 1.0 + t, 1.0, 1.0, 1.0};         // not a Vector: that would ask for memory
            status = absp_dqp_next(s, g, b.data() + 4, b.data(), x.data(), y.data(), z.data(), nullptr);
        }
        if (s) absp_dqp_next(s, ones.data(), b.data() + 4, b.data(), x.data(), y.data(), z.data(), nullptr);   // must be safe
        absp_dqp_free(s);
        return status;
    });
    out_of_memory("absp_dnonlinear", [&] {
        const double x0[2] = {1, 1};
        return absp_dnonlinear(0, 2, 0, equations, nullptr, nullptr, x0, 1, 0, 0, x.data(), nullptr, nullptr, nullptr);
    });
    out_of_memory("absp_dnonlinear_lstsq", [&] {
        const double x0[2] = {1, 1};
        return absp_dnonlinear_lstsq(0, 2, 2, residuals, 0, nullptr, x0, 0, 0, x.data(), nullptr, nullptr, nullptr);
    });
    const int64_t K[6] = {3, 1, 4, 1, 5, 9};
    out_of_memory("absp_ihermite", [&] {
        absp_integers *L = nullptr, *U = nullptr;
        const int status = absp_ihermite(2, 3, K, 2, 0, &L, &U, nullptr, nullptr);
        absp_integers_free(L), absp_integers_free(U);
        return status;
    });
    const int64_t rhs[2] = {7, 5}, cost[3] = {-2, -4, 0}, T[6] = {2, 0, 1, 3, 0, 0};
    out_of_memory("absp_iinequalities", [&] {
        absp_integers *X = nullptr, *M = nullptr, *N = nullptr;
        const int status = absp_iinequalities(2, 3, K, 2, rhs, 0, 1000, &X, &M, &N, nullptr);
        absp_integers_free(X), absp_integers_free(M), absp_integers_free(N);
        return status;
    });
    for (const absp_int steps : {0, 60})                          // by the group, by the search
        out_of_memory("absp_ilp", [&] {
            absp_integers *X = nullptr, *value = nullptr, *bound = nullptr;
            const int64_t D[6] = {9, 0, 0, 11, 0, 0}, w[3] = {-9, -22, 0};
            const int status = steps ? absp_ilp(2, 3, w, D, 2, rhs, steps, &X, &value, nullptr, &bound)
                                     : absp_ilp(2, 3, cost, T, 2, rhs, 0, &X, &value, nullptr, &bound);
            absp_integers_free(X), absp_integers_free(value), absp_integers_free(bound);
            return status;
        });
    const absp_int ptr[4] = {0, 2, 5, 7}, col[7] = {0, 1, 0, 1, 2, 1, 2};
    const double val[7] = {1, 2, 2, -1, 1, 1, 1}, d[3] = {1, 2, 3}, change[3] = {1, 1, 1};
    for (int method = ABSP_SECANT_EXPLICIT; method <= ABSP_SECANT_DEFINITE; ++method)
        out_of_memory("absp_dsparse_secant", [&] {
            return absp_dsparse_secant(method, 3, 3, ptr, col, val, nullptr, d, change, x.data(), nullptr);
        });
    const auto bowl = [](const double* p, double* f, double* g, void*) {
        *f = 0;
        for (int i = 0; i < 3; ++i) *f += p[i] * p[i] * (i + 1), g[i] = 2 * p[i] * (i + 1);
        return 0;
    };
    for (int method : {ABSP_SECANT_EXPLICIT, ABSP_SECANT_LEAST_CHANGE, ABSP_HESSIAN_DIFFERENCES})
        out_of_memory("absp_dsparse_minimize", [&] {
            return absp_dsparse_minimize(method, 3, ptr, col, bowl, nullptr, d, 0, 0, x.data(), nullptr, nullptr, nullptr, nullptr);
        });

    // Streams keep their arrays between two calls: after an interrupted change they must refuse to be used.
    bool refused = true;
    for (int kind : {ABSP_STREAM_BASIC, ABSP_STREAM_MINNORM, ABSP_STREAM_EDITABLE})
        out_of_memory("a stream", [&] {
            absp_dstream* s = nullptr;
            int status = absp_dstream_create(kind, n, -1, -1, &s);
            for (absp_int i = 0; i < m && !status; ++i) status = absp_dstream_add(s, &A[i], n, b[i], nullptr);
            if (kind == ABSP_STREAM_EDITABLE) {
                if (!status) status = absp_dstream_rank_one(s, ones.data(), ones.data(), nullptr);
                if (!status) status = absp_dstream_remove(s, 1);
                if (!status) status = absp_dstream_set_rhs(s, ones.data());
            }
            if (s) {                                  // whatever happened, these calls must be safe
                const int after = absp_dstream_solution(s, x.data(), nullptr);
                refused = refused && (after == ABSP_OK || after == ABSP_NO_MEMORY);
                absp_dstream_add(s, &A[4], n, b[4], nullptr);
                absp_dstream_nullspace(s, x.data(), n);
                if (kind == ABSP_STREAM_EDITABLE) absp_dstream_remove(s, 0), absp_dstream_rank_one(s, ones.data(), ones.data(), nullptr);
            }
            absp_dstream_free(s);
            return status;
        });
    check(refused, "  an interrupted stream only says that memory ended");
}

}  // namespace

int main() {
    test_one_equation_too_many();
    test_empty_stream();
    test_impossible_sizes();
    test_nan();
    test_extreme_updates();
    test_negative_tolerance();
    test_wrong_files();
    test_out_of_memory();
    return finish();
}
