// abaffy_harwell_tables.cpp - repeat, on a modern machine, tables 1 and 2 of
//   J. Abaffy, "ABS algorithms for sparse linear systems", in E. Spedicato (ed.), Computer Algorithms for Solving Linear Algebraic
//   Equations, NATO ASI Series F 77, Springer, 1991, pp. 111-131.
//
// The problems are the matrices gre_115, gre_185, gre_216a, gre_216b and gre_343 of the Harwell-Boeing collection; x* = (1, 2, ..., n)
// and b = A x*, computed in single precision.  The original programs ran in single precision on a DEC 1091, whose numbers have a
// mantissa of 27 bits, three more than the "float" of today.  So the methods are templates on the number type, and run with
//   Dec27    27 bits: the result of each operation in double, rounded to 27 bits
//   float    24 bits
//   double   53 bits
//
// Methods (dense H: the storage tricks of the paper change the memory, not the numbers):
//   Huang      v = e_i,   w = z = a_i                 table 1 and 2, "Hu"
//   impl. QR   v = A p_i, w = z = e_i                 table 1 and 2, "QR"
//   MHuang     Huang with p = H (H a_i): the reprojection, not in the tables
//   impl. LU   v = e_i,   w = z = e_i                 "much worse", without numbers in the paper
//   impl. LX   v = e_i,   w = z = e_k, k the largest component of H a_i: the method of this library
//   LU         Gaussian elimination with partial pivoting, the usual reference
//
// Printed: ||A x - b|| / ||b||, computed in double with the b of the working precision, and ||x - x*|| / ||x*||, Euclidean norms.
// The paper does not say which norms it uses, and computes both numbers in single precision.
// Table 2 uses "symmetric versions of the Harwell problems, introduced by Maany and Dixon", which the paper does not describe.
// Here the symmetric part (A + A^T) / 2 is a GUESS: for table 2 only the comparison between the methods has a meaning.
//
// Usage: abaffy_harwell_tables gre_115.mtx gre_185.mtx gre_216a.mtx gre_216b.mtx gre_343.mtx
// The files come from https://sparse.tamu.edu/HB (Matrix Market format).
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "absla/sparse.hpp"

// A number with a mantissa of 27 bits, as in the single precision of the DEC 1091 (range of the exponent and way of rounding are
// those of IEEE double).
struct Dec27 {
    double v = 0;
    Dec27() = default;
    Dec27(double t) : v(round27(t)) {}
    // Veltkamp's splitting: the high part of t * (2^26 + 1) has the first 53 - 26 = 27 bits of t, rounded to nearest.
    static double round27(double t) {
        const double c = t * 67108865.0, high = c - (c - t);
        return std::isfinite(high) ? high : t;
    }
    explicit operator double() const { return v; }
    friend Dec27 operator+(Dec27 a, Dec27 b) { return {a.v + b.v}; }
    friend Dec27 operator-(Dec27 a, Dec27 b) { return {a.v - b.v}; }
    friend Dec27 operator*(Dec27 a, Dec27 b) { return {a.v * b.v}; }
    friend Dec27 operator/(Dec27 a, Dec27 b) { return {a.v / b.v}; }
    Dec27& operator+=(Dec27 b) { return *this = *this + b; }
    Dec27& operator-=(Dec27 b) { return *this = *this - b; }
};

template <class T>
using Vec = std::vector<T>;

template <class T>
struct Mat {   // square, by rows
    std::size_t n;
    Vec<T> a;
    explicit Mat(std::size_t n_) : n(n_), a(n_ * n_, T(0)) {}
    T* row(std::size_t i) { return a.data() + i * n; }
    const T* row(std::size_t i) const { return a.data() + i * n; }
};

template <class T>
T dot(const T* a, const T* b, std::size_t n) {
    T s(0);
    for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
    return s;
}

enum class Method { Huang, ImplicitQR, ModifiedHuang, ImplicitLU, ImplicitLX, GaussianLU };

// The basic ABS algorithm with a dense H:
//   s = H A^T v,   p = H^T z,   x -= (v^T (A x - b)) / (v^T A p) p,   H -= s (H^T w)^T / (w^T s).
template <class T>
Vec<T> solve(Method method, const Mat<T>& A, const Vec<T>& b) {
    const std::size_t n = A.n;
    Vec<T> x(n, T(0)), s(n), p(n), v(n), c(n), hw(n);
    if (method == Method::GaussianLU) {
        Mat<T> U = A;
        x = b;
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t best = k;
            for (std::size_t i = k + 1; i < n; ++i)
                if (std::fabs(double(U.row(i)[k])) > std::fabs(double(U.row(best)[k]))) best = i;
            if (best != k) {
                for (std::size_t j = k; j < n; ++j) std::swap(U.row(k)[j], U.row(best)[j]);
                std::swap(x[k], x[best]);
            }
            for (std::size_t i = k + 1; i < n; ++i) {
                if (double(U.row(i)[k]) == 0) continue;
                const T l = U.row(i)[k] / U.row(k)[k];
                for (std::size_t j = k; j < n; ++j) U.row(i)[j] -= l * U.row(k)[j];
                x[i] -= l * x[k];
            }
        }
        for (std::size_t k = n; k-- > 0;) x[k] = (x[k] - dot(U.row(k) + k + 1, x.data() + k + 1, n - k - 1)) / U.row(k)[k];
        return x;
    }
    Mat<T> H(n);
    for (std::size_t i = 0; i < n; ++i) H.row(i)[i] = T(1);
    const bool huang = method == Method::Huang || method == Method::ModifiedHuang;
    for (std::size_t i = 0; i < n; ++i) {
        // For v = e_i the vector A^T v is the row a_i.
        const T* row = A.row(i);
        T top, bottom;   // v^T (A x - b) and v^T A p
        if (method == Method::ImplicitQR) {
            for (std::size_t j = 0; j < n; ++j) p[j] = H.row(i)[j];                          // H^T e_i
            for (std::size_t k = 0; k < n; ++k) v[k] = dot(A.row(k), p.data(), n);           // A p
            c.assign(n, T(0));
            top = T(0);
            for (std::size_t k = 0; k < n; ++k) {
                for (std::size_t j = 0; j < n; ++j) c[j] += v[k] * A.row(k)[j];              // A^T v
                top += v[k] * (dot(A.row(k), x.data(), n) - b[k]);
            }
            row = c.data();
            bottom = dot(v.data(), v.data(), n);
        } else {
            top = dot(row, x.data(), n) - b[i];
        }
        for (std::size_t j = 0; j < n; ++j) s[j] = dot(H.row(j), row, n);                    // H A^T v
        if (huang) {
            p = s;                                                                           // H is symmetric: p = H a_i
            if (method == Method::ModifiedHuang)
                for (std::size_t j = 0; j < n; ++j) p[j] = dot(H.row(j), s.data(), n);       // once more: p = H (H a_i)
            // The denominator as p^T p, which is a_i^T H a_i when H is a projection, and is never negative.
            hw = p, s = p;
            bottom = dot(p.data(), p.data(), n);
        } else if (method != Method::ImplicitQR) {
            std::size_t k = i;
            if (method == Method::ImplicitLX)
                for (std::size_t j = k = 0; j < n; ++j)
                    if (std::fabs(double(s[j])) > std::fabs(double(s[k]))) k = j;
            for (std::size_t j = 0; j < n; ++j) p[j] = H.row(k)[j];                          // H^T e_k
            bottom = s[k];
            hw = p;
        } else {
            hw = p;
        }
        const T step = top / (huang ? dot(row, p.data(), n) : bottom);
        for (std::size_t j = 0; j < n; ++j) x[j] -= step * p[j];
        const T d = method == Method::ImplicitQR ? s[i] : bottom;                            // w^T H A^T v
        for (std::size_t j = 0; j < n; ++j) {
            if (double(s[j]) == 0) continue;
            const T f = s[j] / d;
            for (std::size_t k = 0; k < n; ++k) H.row(j)[k] -= f * hw[k];
        }
    }
    return x;
}

// Run one method in the precision T and print the two numbers of the paper.
template <class T>
void run(Method method, const absla::Matrix& D) {
    const std::size_t n = D.rows;
    Mat<T> A(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) A.row(i)[j] = T(D(i, j));
    Vec<T> xs(n), b(n);
    for (std::size_t i = 0; i < n; ++i) xs[i] = T(double(i + 1));
    for (std::size_t i = 0; i < n; ++i) b[i] = dot(A.row(i), xs.data(), n);
    const Vec<T> x = solve(method, A, b);
    double res = 0, err = 0, size_b = 0, size_x = 0;
    for (std::size_t i = 0; i < n; ++i) {
        double r = -double(b[i]);
        for (std::size_t j = 0; j < n; ++j) r += double(A.row(i)[j]) * double(x[j]);
        const double e = double(x[i]) - double(i + 1);
        res += r * r, err += e * e, size_b += double(b[i]) * double(b[i]), size_x += double(i + 1) * double(i + 1);
    }
    std::printf("  %8.1e %8.1e", std::sqrt(res / size_b), std::sqrt(err / size_x));
}

int main(int argc, char** argv) {
    const std::pair<Method, const char*> methods[] = {{Method::Huang, "Huang"},           {Method::ImplicitQR, "impl. QR"},
                                                      {Method::ModifiedHuang, "MHuang"}, {Method::ImplicitLU, "impl. LU"},
                                                      {Method::ImplicitLX, "impl. LX"},  {Method::GaussianLU, "LU"}};
    // Numbers of the paper: residual and error, Huang and implicit QR, for each matrix.
    struct Printed { const char* name; double table[2][2][2]; };
    const Printed printed[] = {
        {"gre_115", {{{.17220e-7, .59394e-7}, {.38494e-7, .81247e-7}}, {{.19556e-7, .23948e-7}, {.31380e-7, .40728e-7}}}},
        {"gre_185", {{{.41539e-7, .11674e-2}, {.11179e-4, .17433e-2}}, {{.18255e-7, .31185e-7}, {.34858e-7, .56840e-7}}}},
        {"gre_216a", {{{.26733e-7, .63936e-7}, {.96064e-7, .15282e-6}}, {{.16329e-7, .29081e-7}, {.41554e-7, .59718e-7}}}},
        {"gre_216b", {{{.24037e-6, .10041e-1}, {.78279e-2, .50873e+6}}, {{.18601e-7, .55358e-7}, {.40155e-7, .12457e-6}}}},
        {"gre_343", {{{.31207e-7, .61967e-7}, {.13554e-6, .15949e-7}}, {{.21391e-7, .36854e-7}, {.54472e-7, .73829e-7}}}}};
    for (int symmetric = 0; symmetric < 2; ++symmetric) {
        std::printf("%sTable %d: %s (relative residual, relative error)\n%-9s %-9s  %17s  %17s  %17s  %17s\n", symmetric ? "\n" : "", symmetric + 1,
                    symmetric ? "symmetric part (A + A^T) / 2, a guess" : "the matrices as they are", "matrix", "method", "Abaffy 1991", "27 bits",
                    "float", "double");
        for (int f = 1; f < argc; ++f) {
            std::string name = argv[f];
            name = name.substr(name.find_last_of("/\\") + 1);
            name = name.substr(0, name.find('.'));
            absla::Matrix D = absla::read_matrix_market(argv[f]).to_dense();
            if (symmetric) {
                const absla::Matrix A = D;
                for (std::size_t i = 0; i < D.rows; ++i)
                    for (std::size_t j = 0; j < D.cols; ++j) D(i, j) = (A(i, j) + A(j, i)) / 2;
            }
            for (int k = 0; k < 6; ++k) {
                std::printf("%-9s %-9s", name.c_str(), methods[k].second);
                const Printed* known = nullptr;
                for (const Printed& t : printed)
                    if (name == t.name && k < 2) known = &t;
                if (known) std::printf("  %8.1e %8.1e", known->table[symmetric][k][0], known->table[symmetric][k][1]);
                else std::printf("  %8s %8s", "-", "-");
                run<Dec27>(methods[k].first, D), run<float>(methods[k].first, D), run<double>(methods[k].first, D);
                std::printf("\n");
            }
        }
    }
}
