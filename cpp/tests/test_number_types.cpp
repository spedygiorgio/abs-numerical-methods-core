// test_number_types.cpp - the functions of the C interface in single precision, single complex and double complex.
//
// Every result is checked in double precision against the conditions that define it, not against another program:
//   solve      A X = B;                       minnorm   the same, and X orthogonal to the null space;
//   lstsq      A^H (B - A X) = 0, X orthogonal to the null space;          nullspace   A Z = 0, Z of full rank.
#include <complex>
#include <limits>
#include <random>
#include <string>

#include "abspack.h"
#include "testing.hpp"

using namespace testing;
using Z = std::complex<double>;
using Int = absp_int;

// The four functions of each type, with one name, for arrays of std::complex too.
#define FAMILY(T, P, l)                                                                                                     \
    int solve(Int m, Int n, Int k, const T* A, Int lda, const T* B, Int ldb, double d, double r, T* X, Int ldx, Int* rank) {  \
        return absp_##l##solve(m, n, k, (const P*)A, lda, (const P*)B, ldb, d, r, (P*)X, ldx, rank);                         \
    }                                                                                                                       \
    int minnorm(Int m, Int n, Int k, const T* A, Int lda, const T* B, Int ldb, double d, double r, T* X, Int ldx, Int* rank) { \
        return absp_##l##minnorm(m, n, k, (const P*)A, lda, (const P*)B, ldb, d, r, (P*)X, ldx, rank);                       \
    }                                                                                                                       \
    int lstsq(Int m, Int n, Int k, const T* A, Int lda, const T* B, Int ldb, double d, T* X, Int ldx, Int* rank) {            \
        return absp_##l##lstsq(m, n, k, (const P*)A, lda, (const P*)B, ldb, d, (P*)X, ldx, rank);                            \
    }                                                                                                                       \
    int nullspace(Int m, Int n, const T* A, Int lda, double d, T* N, Int ldz, Int* rank) {                                  \
        return absp_##l##nullspace(m, n, (const P*)A, lda, d, (P*)N, ldz, rank);                                             \
    }
FAMILY(float, float, s)
FAMILY(double, double, d)
FAMILY(std::complex<float>, float, c)
FAMILY(std::complex<double>, double, z)

template <class T> struct Info { using Real = T; static constexpr bool complex = false; };
template <class R> struct Info<std::complex<R>> { using Real = R; static constexpr bool complex = true; };

// m x n matrix by columns, with leading dimension ld.
template <class T> struct Mat {
    Int m, n, ld;
    std::vector<T> a;
    Mat(Int m_, Int n_, Int pad = 0) : m(m_), n(n_), ld(std::max<Int>(1, m_ + pad)), a(std::size_t(ld * n_)) {}
    T& operator()(Int i, Int j) { return a[i + j * ld]; }
    const T& operator()(Int i, Int j) const { return a[i + j * ld]; }
};
static std::mt19937 rng(7);
template <class T> T random_number() {
    std::normal_distribution<double> N;
    if constexpr (Info<T>::complex) {
        const double re = N(rng);
        return T(typename Info<T>::Real(re), typename Info<T>::Real(N(rng)));
    } else {
        return T(N(rng));
    }
}
// Largest |op(A) B - C|, computed in double precision; op(A) = A^H if h.  C may be null (zero).
template <class T> double defect(bool h, const Mat<T>& A, const Mat<T>& B, Int columns, const Mat<T>* C) {
    double worst = 0;
    for (Int c = 0; c < columns; ++c)
        for (Int i = 0; i < (h ? A.n : A.m); ++i) {
            Z s = C ? -Z((*C)(i, c)) : Z(0);
            for (Int t = 0; t < (h ? A.m : A.n); ++t) s += (h ? std::conj(Z(A(t, i))) : Z(A(i, t))) * Z(B(t, c));
            const double e = std::abs(s);
            worst = e < 1e300 ? std::max(worst, e) : 1e300;      // NaN counts as an error
        }
    return worst;
}

// 1 + largest |x_ij|: the rounding errors of A x are proportional to it, and a few random matrices are ill conditioned.
template <class T> double size(const Mat<T>& X) {
    double s = 0;
    for (Int j = 0; j < X.n; ++j)
        for (Int i = 0; i < X.m; ++i) s = std::max(s, double(std::abs(X(i, j))));
    return 1 + s;
}

template <class T> void systems(const char* type, Int m, Int n, Int r) {
    const double eps = std::numeric_limits<typename Info<T>::Real>::epsilon(), tol = 2e4 * eps;
    const Int k = 2;
    const T mark(typename Info<T>::Real(42));
    Mat<T> A(m, n, 3), B(m, k, 2), X(n, k, 1), Y(n, k), N(n, n), L(m, k), F(m, k);
    // A = product of random factors, of rank r; B = A times something.
    std::vector<Z> U(std::size_t(m * r)), V(std::size_t(r * n)), x0(std::size_t(n * k));
    for (Z& v : U) v = Z(random_number<T>());
    for (Z& v : V) v = Z(random_number<T>()) / std::sqrt(double(r));
    for (Z& v : x0) v = Z(random_number<T>());
    const auto number = [](Z v) {
        if constexpr (Info<T>::complex) return T(v);
        else return T(v.real());
    };
    for (Int j = 0; j < n; ++j) {
        for (Int i = 0; i < m; ++i) {
            Z s = 0;
            for (Int t = 0; t < r; ++t) s += U[i + t * m] * V[t + j * r];
            A(i, j) = number(s);
        }
        A(m, j) = T(std::numeric_limits<typename Info<T>::Real>::quiet_NaN());        // the padding must not be read
    }
    for (Int c = 0; c < k; ++c) {
        for (Int i = 0; i < m; ++i) {
            Z s = 0;
            for (Int j = 0; j < n; ++j) s += Z(A(i, j)) * x0[j + c * n];
            B(i, c) = number(s);
            F(i, c) = random_number<T>();
        }
        X(n, c) = mark;
    }
    const std::string name = std::string(type) + " " + std::to_string(m) + "x" + std::to_string(n) + " rank " + std::to_string(r);
    Int rank[4] = {-1, -1, -1, -1};
    const int s0 = nullspace(m, n, A.a.data(), A.ld, -1, N.a.data(), N.ld, &rank[0]);
    double e = defect<T>(false, A, N, n - r, nullptr);
    check(s0 == ABSP_OK && rank[0] == r && e < tol, name + ": null space " + num(e));
    const int s1 = solve(m, n, k, A.a.data(), A.ld, B.a.data(), B.ld, -1, -1, X.a.data(), X.ld, &rank[1]);
    e = defect(false, A, X, k, &B) / size(X);
    check(s1 == ABSP_OK && rank[1] == r && e < tol && X(n, 0) == mark && X(n, 1) == mark, name + ": system " + num(e));
    const int s2 = minnorm(m, n, k, A.a.data(), A.ld, B.a.data(), B.ld, -1, -1, Y.a.data(), Y.ld, &rank[2]);
    e = std::max(defect(false, A, Y, k, &B), defect<T>(true, N, Y, k, nullptr) * (r < n)) / size(Y);
    check(s2 == ABSP_OK && rank[2] == r && e < tol, name + ": minimum norm " + num(e));
    const int s3 = lstsq(m, n, k, A.a.data(), A.ld, F.a.data(), F.ld, -1, Y.a.data(), Y.ld, &rank[3]);
    for (Int c = 0; c < k; ++c)
        for (Int i = 0; i < m; ++i) {
            Z s = Z(F(i, c));
            for (Int j = 0; j < n; ++j) s -= Z(A(i, j)) * Z(Y(j, c));
            L(i, c) = number(s);
        }
    double e1 = 0;                      // A^H residual (the padding of A holds NaN: use a copy)
    Mat<T> A1(m, n);
    for (Int j = 0; j < n; ++j) for (Int i = 0; i < m; ++i) A1(i, j) = A(i, j);
    e1 = defect<T>(true, A1, L, k, nullptr);
    e = std::max(e1, defect<T>(true, N, Y, k, nullptr) * (r < n)) / size(Y);
    check(s3 == ABSP_OK && rank[3] == r && e < 10 * tol, name + ": least squares " + num(e));
    if (r < m) {                        // a random right-hand side has no solution
        check(solve(m, n, k, A.a.data(), A.ld, F.a.data(), F.ld, -1, -1, X.a.data(), X.ld, nullptr) == ABSP_INCOMPATIBLE &&
                  minnorm(m, n, k, A.a.data(), A.ld, F.a.data(), F.ld, -1, -1, Y.a.data(), Y.ld, nullptr) == ABSP_INCOMPATIBLE,
              name + ": incompatible equations are recognised");
    }
}

// Very large and very small data: the squares do not fit in the type.
template <class T> void scales(const char* type) {
    using R = typename Info<T>::Real;
    const double big = sizeof(R) == 4 ? 1e30 : 1e250;
    bool good = true;
    for (double f : {big, 1 / big}) {
        const Int n = 40;
        Mat<T> A(n, n), B(n, 1), X(n, 1), Y(n, 1), W(n, 1);
        for (T& v : A.a) v = random_number<T>() * R(f);
        for (T& v : B.a) v = random_number<T>() * R(f);
        Int r1 = 0, r2 = 0, r3 = 0;
        good = good && solve(n, n, 1, A.a.data(), n, B.a.data(), n, -1, -1, X.a.data(), n, &r1) == 0 && r1 == n;
        good = good && minnorm(n, n, 1, A.a.data(), n, B.a.data(), n, -1, -1, Y.a.data(), n, &r2) == 0 && r2 == n;
        good = good && lstsq(n, n, 1, A.a.data(), n, B.a.data(), n, -1, W.a.data(), n, &r3) == 0 && r3 == n;
        const double tol = 1e5 * std::numeric_limits<R>::epsilon() * f;
        good = good && defect(false, A, X, 1, &B) < tol && defect(false, A, Y, 1, &B) < tol && defect(false, A, W, 1, &B) < tol;
    }
    check(good, std::string(type) + ": data near the limits of the type");
}

template <class T> void arguments(const char* type) {
    using R = typename Info<T>::Real;
    T A[4] = {T(R(1)), T(R(2)), T(R(3)), T(R(4))}, b[2] = {T(R(1)), T(R(1))}, x[2];
    bool good = solve(2, 2, 1, A, 1, b, 2, -1, -1, x, 2, nullptr) == -5 && solve(2, 2, 1, nullptr, 2, b, 2, -1, -1, x, 2, nullptr) == -4 &&
                minnorm(2, 2, 1, A, 2, b, 2, -1, -1, x, 1, nullptr) == -11 && lstsq(2, -1, 1, A, 2, b, 2, -1, x, 2, nullptr) == -2 &&
                nullspace(2, 2, A, 2, std::nan(""), nullptr, 2, nullptr) == -5;
    Int rank = -1;
    good = good && nullspace(0, 3, static_cast<const T*>(nullptr), 1, -1, static_cast<T*>(nullptr), 3, &rank) == 0 && rank == 0;
    if constexpr (Info<T>::complex) A[3] = T(R(0), std::numeric_limits<R>::infinity());      // the imaginary part is checked too
    else A[3] = std::numeric_limits<R>::infinity();
    good = good && solve(2, 2, 1, A, 2, b, 2, -1, -1, x, 2, nullptr) == -4 && lstsq(2, 2, 1, A, 2, b, 2, -1, x, 2, nullptr) == -4;
    check(good, std::string(type) + ": wrong arguments are refused");
}

template <class T> void all(const char* type) {
    systems<T>(type, 1, 1, 1);
    systems<T>(type, 50, 50, 50);
    systems<T>(type, 120, 70, 70);      // more than one block of 32
    systems<T>(type, 70, 120, 70);
    systems<T>(type, 90, 110, 45);
    systems<T>(type, 110, 90, 5);
    scales<T>(type);
    arguments<T>(type);
}

int main() {
    all<float>("single");
    all<double>("double");
    all<std::complex<float>>("single complex");
    all<std::complex<double>>("double complex");
    // An example by hand:  (1 + i) x + y = 2 + i ,  x - i y = 1 , checked by substitution.
    const double A[] = {1, 1, 1, 0, 1, 0, 0, -1}, b[] = {2, 1, 1, 0};
    double x[4];
    absp_int rank;
    const int s = absp_zsolve(2, 2, 1, A, 2, b, 2, -1, -1, x, 2, &rank);
    const Z u(x[0], x[1]), v(x[2], x[3]);
    check(s == 0 && rank == 2 && std::abs(Z(1, 1) * u + v - Z(2, 1)) < 1e-14 && std::abs(u - Z(0, 1) * v - Z(1, 0)) < 1e-14,
          "complex numbers as pairs");
    // For the equation x + i y = 1 the solution of minimum norm is (1, -i)/2: without the conjugate it would not exist (1 + i^2 = 0).
    const double a[] = {1, 0, 0, 1}, one[] = {1, 0};
    check(absp_zminnorm(1, 2, 1, a, 1, one, 1, -1, -1, x, 2, &rank) == 0 && std::fabs(x[0] - 0.5) + std::fabs(x[1]) + std::fabs(x[2]) + std::fabs(x[3] + 0.5) < 1e-15,
          "minimum norm uses the conjugate");
    return finish();
}
