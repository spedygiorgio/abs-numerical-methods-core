// abspack.cpp - implementation of the C interface declared in abspack.h.
//
// Every function does the same three things: check the arguments, call the algorithm, translate the
// outcome into a status code.  No C++ exception ever leaves the library.
#include "abspack.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>

#include "absla/incremental.hpp"
#include "absla/limited_memory.hpp"
#include "absla/linear_programming.hpp"
#include "kernels.hpp"

using abspack::Array;
using abspack::Int;

struct absp_dstream {
    Int n = 0;
    std::unique_ptr<absla::IncrementalLX> basic;       // exactly one of the two is set
    std::unique_ptr<absla::StreamingHuang> min_norm;
};

namespace {

thread_local std::string last_error;

// Thrown by the checks below, turned into the status -position by guarded().
struct BadArgument {
    int position;
    const char* what;
};

void require(bool ok, int position, const char* what) {
    if (!ok) throw BadArgument{position, what};
}

// Checks an input matrix: not NULL unless empty, finite entries.
void check_input(const double* A, Int m, Int n, Int lda, int position, const char* what) {
    if (m == 0 || n == 0) return;
    require(A != nullptr, position, what);
    for (Int j = 0; j < n; ++j)
        for (Int i = 0; i < m; ++i) require(std::isfinite(A[i + j * lda]), position, what);
}
void check_output(const double* A, Int m, Int n, int position, const char* what) {
    require(A != nullptr || m == 0 || n == 0, position, what);
}
void check_ld(Int ld, Int rows, int position, const char* what) {
    require(ld >= std::max<Int>(1, rows), position, what);
}

int report(int status) {
    last_error = absp_status_string(status);
    return status;
}

// Runs `body` (which returns a status) and translates every exception.
template <class Body>
int guarded(Body&& body) noexcept {
    try {
        try {
            const int status = body();
            return status == ABSP_OK ? status : report(status);
        } catch (const BadArgument& e) {
            last_error = "argument " + std::to_string(e.position) + " is invalid: " + e.what;
            return -e.position;
        } catch (const std::bad_alloc&) {
            return report(ABSP_NO_MEMORY);
        } catch (const std::length_error&) {           // a std::vector longer than max_size()
            return report(ABSP_NO_MEMORY);
        } catch (const std::exception& e) {
            last_error = std::string("internal error: ") + e.what();
            return ABSP_INTERNAL;
        } catch (...) {
            return report(ABSP_INTERNAL);
        }
    } catch (...) {                                    // no memory left even for the message
        return ABSP_NO_MEMORY;
    }
}

// The arguments shared by absp_dsolve, absp_dminnorm and absp_dlstsq have the same positions.
void check_system(Int m, Int n, Int nrhs, const double* A, Int lda, const double* B, Int ldb, double dep_tol) {
    require(m >= 0, 1, "m must be >= 0");
    require(n >= 0, 2, "n must be >= 0");
    require(nrhs >= 0, 3, "nrhs must be >= 0");
    check_ld(lda, m, 5, "lda must be >= max(1,m)");
    check_ld(ldb, m, 7, "ldb must be >= max(1,m)");
    check_input(A, m, n, lda, 4, "A is NULL or contains NaN or infinity");
    check_input(B, m, nrhs, ldb, 6, "B is NULL or contains NaN or infinity");
    require(!std::isnan(dep_tol), 8, "dep_tol is NaN");
}

absla::Matrix to_rows(Int m, Int n, const double* A, Int lda) {
    absla::Matrix R(static_cast<std::size_t>(m), static_cast<std::size_t>(n));
    for (Int j = 0; j < n; ++j)
        for (Int i = 0; i < m; ++i) R(i, j) = A[i + j * lda];
    return R;
}

}  // namespace

extern "C" {

int absp_version(void) { return 10000 * ABSP_VERSION_MAJOR + 100 * ABSP_VERSION_MINOR + ABSP_VERSION_PATCH; }

const char* absp_blas(void) { return abspack::blas_name(); }

const char* absp_status_string(int status) {
    switch (status) {
        case ABSP_OK: return "success";
        case ABSP_INCOMPATIBLE: return "the equations are incompatible";
        case ABSP_SINGULAR: return "the minimiser does not exist or is not unique";
        case ABSP_NOT_CONVERGED: return "the iteration did not converge";
        case ABSP_NO_MEMORY: return "not enough memory";
        case ABSP_INTERNAL: return "internal error";
        default: return status < 0 && status > ABSP_NO_MEMORY ? "invalid argument" : "unknown status";
    }
}

const char* absp_last_error(void) { return last_error.c_str(); }

int absp_dsolve(absp_int m, absp_int n, absp_int nrhs, const double* A, absp_int lda, const double* B,
                absp_int ldb, double dep_tol, double res_tol, double* X, absp_int ldx, absp_int* rank) {
    return guarded([&] {
        check_system(m, n, nrhs, A, lda, B, ldb, dep_tol);
        require(!std::isnan(res_tol), 9, "res_tol is NaN");
        check_output(X, n, nrhs, 10, "X is NULL");
        check_ld(ldx, n, 11, "ldx must be >= max(1,n)");
        const abspack::Lx f =
            abspack::implicit_lx(m, n, nrhs, A, lda, B, ldb, abspack::default_dep_tol(dep_tol, m, n));
        f.solution(X, ldx);
        if (rank) *rank = f.rank;
        return abspack::compatible(f.dependent_rows, n, nrhs, A, lda, B, ldb, X, ldx,
                                   abspack::default_res_tol(res_tol)) ? ABSP_OK : ABSP_INCOMPATIBLE;
    });
}

int absp_dminnorm(absp_int m, absp_int n, absp_int nrhs, const double* A, absp_int lda, const double* B,
                  absp_int ldb, double dep_tol, double res_tol, double* X, absp_int ldx, absp_int* rank) {
    return guarded([&] {
        check_system(m, n, nrhs, A, lda, B, ldb, dep_tol);
        require(!std::isnan(res_tol), 9, "res_tol is NaN");
        check_output(X, n, nrhs, 10, "X is NULL");
        check_ld(ldx, n, 11, "ldx must be >= max(1,n)");
        const Array At = abspack::transposed(m, n, A, lda);
        const abspack::Huang f = abspack::huang_factor(n, m, At.data(), std::max<Int>(1, n),
                                                       abspack::default_dep_tol(dep_tol, m, n));
        abspack::huang_min_norm(f, nrhs, B, ldb, X, ldx);
        if (rank) *rank = f.rank;
        return abspack::compatible(f.dependent, n, nrhs, A, lda, B, ldb, X, ldx,
                                   abspack::default_res_tol(res_tol)) ? ABSP_OK : ABSP_INCOMPATIBLE;
    });
}

int absp_dlstsq(absp_int m, absp_int n, absp_int nrhs, const double* A, absp_int lda, const double* B,
                absp_int ldb, double dep_tol, double* X, absp_int ldx, absp_int* rank) {
    return guarded([&] {
        check_system(m, n, nrhs, A, lda, B, ldb, dep_tol);
        check_output(X, n, nrhs, 9, "X is NULL");
        check_ld(ldx, n, 10, "ldx must be >= max(1,n)");
        const Int r = abspack::least_squares(m, n, nrhs, A, lda, B, ldb,
                                             abspack::default_dep_tol(dep_tol, m, n), X, ldx);
        if (rank) *rank = r;
        return ABSP_OK;
    });
}

int absp_dnullspace(absp_int m, absp_int n, const double* A, absp_int lda, double dep_tol, double* Z,
                    absp_int ldz, absp_int* rank) {
    return guarded([&] {
        require(m >= 0, 1, "m must be >= 0");
        require(n >= 0, 2, "n must be >= 0");
        check_ld(lda, m, 4, "lda must be >= max(1,m)");
        check_input(A, m, n, lda, 3, "A is NULL or contains NaN or infinity");
        require(!std::isnan(dep_tol), 5, "dep_tol is NaN");
        if (Z) check_ld(ldz, n, 7, "ldz must be >= max(1,n)");
        const abspack::Lx f =
            abspack::implicit_lx(m, n, 0, A, lda, nullptr, 1, abspack::default_dep_tol(dep_tol, m, n));
        if (Z) f.null_space(Z, ldz);
        if (rank) *rank = f.rank;
        return ABSP_OK;
    });
}

// The null-space method of absla/kkt.hpp, with matrix products.  One implicit LX run on C p = c gives a
// feasible point p0 and a basis Z of the feasible directions; p = p0 + Z q, with
// (Z'GZ) q = Z'(g - G p0).  The multipliers solve C' lambda = g - G p, of which it is enough to keep
// the independent constraints and the pivot unknowns (a square nonsingular system).
int absp_dkkt(absp_int n, absp_int k, const double* G, absp_int ldg, const double* g, const double* C,
              absp_int ldc, const double* c, double dep_tol, double res_tol, double* p, double* lambda,
              absp_int* rank) {
    return guarded([&] {
        require(n >= 0, 1, "n must be >= 0");
        require(k >= 0, 2, "k must be >= 0");
        check_ld(ldg, n, 4, "ldg must be >= max(1,n)");
        check_ld(ldc, k, 7, "ldc must be >= max(1,k)");
        check_input(G, n, n, ldg, 3, "G is NULL or contains NaN or infinity");
        check_input(g, n, 1, n, 5, "g is NULL or contains NaN or infinity");
        check_input(C, k, n, ldc, 6, "C is NULL or contains NaN or infinity");
        check_input(c, k, 1, k, 8, "c is NULL or contains NaN or infinity");
        require(!std::isnan(dep_tol), 9, "dep_tol is NaN");
        require(!std::isnan(res_tol), 10, "res_tol is NaN");
        check_output(p, n, 1, 11, "p is NULL");
        using abspack::gemm;
        const Int ld = std::max<Int>(1, n), ldk = std::max<Int>(1, k);

        const abspack::Lx f =
            abspack::implicit_lx(k, n, 1, C, ldc, c, ldk, abspack::default_dep_tol(dep_tol, k, n));
        f.solution(p, ld);
        if (rank) *rank = f.rank;
        if (lambda) std::fill(lambda, lambda + k, 0.0);
        if (!abspack::compatible(f.dependent_rows, n, 1, C, ldc, c, ldk, p, ld, abspack::default_res_tol(res_tol)))
            return int(ABSP_INCOMPATIBLE);

        Array residual(g, g + n);                                         // g - G p
        const Int nz = n - f.rank;
        if (nz > 0) {
            gemm(false, n, 1, n, -1.0, G, ldg, p, ld, 1.0, residual.data(), ld);
            Array Z(std::size_t(n * nz)), GZ(Z.size()), M(std::size_t(nz * nz)), rhs(static_cast<std::size_t>(nz)), q(rhs.size());
            f.null_space(Z.data(), n);
            gemm(false, n, nz, n, 1.0, G, ldg, Z.data(), n, 0.0, GZ.data(), n);
            gemm(true, nz, nz, n, 1.0, Z.data(), n, GZ.data(), n, 0.0, M.data(), nz);
            gemm(true, nz, 1, n, 1.0, Z.data(), n, residual.data(), n, 0.0, rhs.data(), nz);
            const abspack::Lx reduced =
                abspack::implicit_lx(nz, nz, 1, M.data(), nz, rhs.data(), nz, abspack::default_dep_tol(dep_tol, nz, nz));
            if (reduced.rank < nz) return int(ABSP_SINGULAR);
            reduced.solution(q.data(), nz);
            gemm(false, n, 1, nz, 1.0, Z.data(), n, q.data(), nz, 1.0, p, ld);
        }
        if (lambda && f.rank > 0) {
            const Int r = f.rank;
            residual.assign(g, g + n);
            gemm(false, n, 1, n, -1.0, G, ldg, p, ld, 1.0, residual.data(), ld);
            Array Bt(std::size_t(r * r)), rhs(static_cast<std::size_t>(r)), l(rhs.size());
            for (Int i = 0; i < r; ++i) {
                for (Int t = 0; t < r; ++t) Bt[t + i * r] = C[f.rows[i] + f.order[t] * ldc];
                rhs[i] = residual[f.order[i]];
            }
            abspack::implicit_lx(r, r, 1, Bt.data(), r, rhs.data(), r, 0.0).solution(l.data(), r);
            for (Int i = 0; i < r; ++i) lambda[f.rows[i]] = l[i];
        }
        return int(ABSP_OK);
    });
}

int absp_dlp(absp_int m, absp_int n, const double* A, absp_int lda, const double* b, const double* c,
             const double* u, double tol, absp_int max_iter, double* x, double* y, double* objective,
             absp_int* iterations) {
    return guarded([&] {
        require(m >= 1, 1, "m must be >= 1");
        require(n >= 1, 2, "n must be >= 1");
        check_ld(lda, m, 4, "lda must be >= m");
        check_input(A, m, n, lda, 3, "A is NULL or contains NaN or infinity");
        check_input(b, m, 1, m, 5, "b is NULL or contains NaN or infinity");
        check_input(c, n, 1, n, 6, "c is NULL or contains NaN or infinity");
        if (u)
            for (Int j = 0; j < n; ++j) require(u[j] > 0, 7, "the upper bounds must be positive");
        require(!std::isnan(tol), 8, "tol is NaN");
        require(x != nullptr, 10, "x is NULL");

        absla::StandardLp lp;
        lp.A = to_rows(m, n, A, lda);
        lp.b.assign(b, b + m);
        lp.c.assign(c, c + n);
        if (u) lp.u.assign(u, u + n);
        absla::LpOptions opt;
        if (tol > 0) opt.tol = tol;
        if (max_iter > 0) opt.max_iterations = int(std::min<Int>(max_iter, 1000000));
        const absla::LpResult r = absla::solve_lp(lp, opt);

        const double nan = std::numeric_limits<double>::quiet_NaN();
        const bool found = !r.x.empty();               // false only if the very first point overflowed
        for (Int j = 0; j < n; ++j) x[j] = found ? r.x[j] : nan;
        if (y)
            for (Int i = 0; i < m; ++i) y[i] = found ? r.y[i] : nan;
        if (objective) *objective = found ? r.objective : nan;
        if (iterations) *iterations = r.iterations;
        return r.status == absla::LpStatus::Optimal ? ABSP_OK : ABSP_NOT_CONVERGED;
    });
}

int absp_dstream_create(int kind, absp_int n, double dep_tol, double res_tol, absp_dstream** stream) {
    return guarded([&] {
        require(kind == ABSP_STREAM_BASIC || kind == ABSP_STREAM_MINNORM, 1, "unknown kind of stream");
        require(n >= 1, 2, "n must be >= 1");
        require(!std::isnan(dep_tol), 3, "dep_tol is NaN");
        require(!std::isnan(res_tol), 4, "res_tol is NaN");
        require(stream != nullptr, 5, "stream is NULL");
        // The classes below allocate n*n numbers: refuse sizes whose square overflows.
        if (n > Int(1) << 30) throw std::bad_alloc();
        const double dep = abspack::default_dep_tol(dep_tol, n, n), res = abspack::default_res_tol(res_tol);
        auto s = std::make_unique<absp_dstream>();
        s->n = n;
        if (kind == ABSP_STREAM_BASIC) s->basic = std::make_unique<absla::IncrementalLX>(std::size_t(n), dep, res);
        else s->min_norm = std::make_unique<absla::StreamingHuang>(std::size_t(n), dep, res);
        *stream = s.release();
        return ABSP_OK;
    });
}

int absp_dstream_add(absp_dstream* stream, const double* a, absp_int inca, double beta, int* added) {
    return guarded([&] {
        require(stream != nullptr, 1, "stream is NULL");
        require(inca >= 1, 3, "inca must be >= 1");
        check_input(a, 1, stream->n, inca, 2, "a is NULL or contains NaN or infinity");
        require(std::isfinite(beta), 4, "beta is NaN or infinity");
        absla::Vector row(static_cast<std::size_t>(stream->n));
        for (Int j = 0; j < stream->n; ++j) row[j] = a[j * inca];
        bool is_new, contradiction;
        if (stream->basic) {
            const auto s = stream->basic->add_equation(row, beta);
            is_new = s == absla::IncrementalLX::Status::Added;
            contradiction = s == absla::IncrementalLX::Status::Incompatible;
        } else {
            const auto s = stream->min_norm->add_equation(row, beta);
            is_new = s == absla::StreamingHuang::Status::Added;
            contradiction = s == absla::StreamingHuang::Status::Incompatible;
        }
        if (added) *added = is_new ? 1 : 0;
        return contradiction ? ABSP_INCOMPATIBLE : ABSP_OK;
    });
}

int absp_dstream_solution(const absp_dstream* stream, double* x, absp_int* rank) {
    return guarded([&] {
        require(stream != nullptr, 1, "stream is NULL");
        require(x != nullptr, 2, "x is NULL");
        const absla::Vector& s = stream->basic ? stream->basic->x() : stream->min_norm->x();
        std::copy(s.begin(), s.end(), x);
        if (rank) *rank = Int(stream->basic ? stream->basic->rank() : stream->min_norm->rank());
        return ABSP_OK;
    });
}

int absp_dstream_nullspace(const absp_dstream* stream, double* Z, absp_int ldz) {
    return guarded([&] {
        require(stream != nullptr, 1, "stream is NULL");
        require(Z != nullptr, 2, "Z is NULL");
        check_ld(ldz, stream->n, 3, "ldz must be >= n");
        const Int n = stream->n;
        if (stream->basic) {
            const absla::Matrix B = stream->basic->null_space();
            for (Int j = 0; j < Int(B.cols); ++j)
                for (Int i = 0; i < n; ++i) Z[i + j * ldz] = B(i, j);
        } else {                                       // the orthonormal vectors span the same rows
            const auto& Q = stream->min_norm->row_space_basis();
            const Int r = Int(Q.size()), ldr = std::max<Int>(1, r);
            Array R(static_cast<std::size_t>(r * n));
            for (Int i = 0; i < r; ++i)
                for (Int j = 0; j < n; ++j) R[i + j * r] = Q[i][j];
            abspack::implicit_lx(r, n, 0, R.data(), ldr, nullptr, 1, 0.0).null_space(Z, ldz);
        }
        return ABSP_OK;
    });
}

void absp_dstream_free(absp_dstream* stream) { delete stream; }

}  // extern "C"
