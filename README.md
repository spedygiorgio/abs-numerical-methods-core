# ABS numerical methods

Recovery and modern re-implementation of the **ABS (Abaffy-Broyden-Spedicato) algorithms**
for linear (and later nonlinear) systems of equations, developed from 1984 by J. Abaffy,
C.G. Broyden, E. Spedicato and many co-authors (Bergamo, Dalian, Prague, Tehran...).

## Layout

| Folder | Content |
|---|---|
| `papers/` | arXiv papers (PDF + TeX source) on ABS methods and ABSPACK, with an index |
| `code/original/` | code found in the papers, extracted verbatim (C++ implicit LU, math/0105167) |
| `cpp/` | modern header-only C++17 library `absla` with tests and examples |

## The C++ library (`cpp/`)

The library implements the **general scaled ABS class** as a single parametric algorithm:
every method is obtained by choosing the parameters `H_1`, `v_i`, `z_i`, `w_i`
(see astro-ph/0209241, section 2).

```
s_i = H_i A^T v_i                     tau_i = v_i^T (A x_i - b)
p_i = H_i^T z_i
x_{i+1} = x_i - tau_i / (v_i^T A p_i) p_i
H_{i+1} = H_i - s_i w_i^T H_i / (w_i^T s_i)
```

### Generic class: choose your own parameters

```cpp
#include "absla/absla.hpp"
absla::Parameters P;
P.H1 = ...;                                              // optional, default I
P.v  = [](const absla::State& st) { return ...; };      // optional, default e_i (basic class)
P.z  = [](const absla::State& st) { return st.s; };     // any z with v^T A H^T z != 0
P.w  = [](const absla::State& st) { return ...; };      // optional, default w = z
auto r = absla::solve_generic(A, b, P);   // r.x, r.rank, r.H, r.P (search directions), r.breakdown
```

The callbacks see the whole state (step i, A, b, H_i, x_i, residual, s_i, p_i), so they can
implement pivoting or any rule from the literature. Ready-made choices in `absla::params`:

| Function | Subclass | Parameters |
|---|---|---|
| `implicit_lu()` | basic (v = e_i) | z = w = e_i |
| `implicit_lu_pivot()` | basic | z = w = e_k, k = argmax abs(s_i) |
| `huang()` | basic | z = w = a_i (minimum-norm solution) |
| `abs_cholesky()` | conjugate direction (v = p_i) | z = w = e_i, A SPD |
| `implicit_qr()` | orthogonally scaled (v = A p_i) | z = w = e_i, least squares if m > n |

Note: any admissible choice solves the system in exact arithmetic, but arbitrary choices
(e.g. random z, w without pivoting) lose accuracy quickly as n grows; that is why the
literature studies specific subclasses.

### Fast fixed methods

`absla::solve(A, b, absla::Method::...)` is a faster dedicated path for `ImplicitLU`,
`ImplicitLUColPivot`, `Huang` and `ModifiedHuang` (Huang with re-projection).

Build and test:

```
cmake -S cpp -B build
cmake --build build --config Release
ctest --test-dir build -C Release
build/micchelli_fiedler 1000      # (build\Release\micchelli_fiedler.exe on Windows/MSVC)
```

Micchelli-Fiedler test (a_ij = |i-j|, n = 1000), the one from math/0105167:

| method | rank | residual | time |
|---|---|---|---|
| implicit LU | 1000 | 1.9e-11 | 0.9 s |
| implicit LU col pivot | 1000 | 1.9e-11 | 0.9 s |
| Huang | 1000 | 3.1e-10 | 1.1 s |
| modified Huang | 1000 | 3.5e-11 | 1.8 s |

## Next steps

- Exploit the structure of H in implicit LU (storage n x i, ~n^3/3 flops instead of dense updates).
- Optimally stable subclass (v = A^-T p, Gram-Schmidt, Craig), Huang variants 6/7 for overdetermined systems, KKT solvers (see math/0105075, 0105076).
- Nonlinear ABS (math/0106029) once the Fortran 77 sources are recovered.
- Reproduce the benchmark tables in `papers/` (IDF2, IDF3, IR50, IR500 matrices).
- Possible Rust port of the same API.
