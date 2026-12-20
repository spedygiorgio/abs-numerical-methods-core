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

```cpp
#include "absla/absla.hpp"
auto r = absla::solve(A, b, absla::Method::ModifiedHuang);
// r.x, r.rank, r.dependent_rows, r.compatible, r.H (Abaffian: null-space information)
```

Methods implemented (all from the general unscaled ABS class):

- `ImplicitLU` (z = w = e_i)
- `ImplicitLUColPivot` (z = w = e_k, k = largest |H a_i| component)
- `Huang` (z = w = a_i, minimum-norm solution)
- `ModifiedHuang` (Huang with re-projection, more stable)

They handle any m x n system, detect linearly dependent rows and incompatible systems, and
return the final Abaffian matrix.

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
- Implicit QR, Huang variants 6/7 for overdetermined systems, KKT solvers (see math/0105075, 0105076).
- Nonlinear ABS (math/0106029) once the Fortran 77 sources are recovered.
- Reproduce the benchmark tables in `papers/` (IDF2, IDF3, IR50, IR500 matrices).
- Possible Rust port of the same API.
