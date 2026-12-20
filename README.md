# ABS numerical methods

Recovery and modern re-implementation of the **ABS (Abaffy-Broyden-Spedicato) algorithms**
for linear (and later nonlinear) systems of equations, developed from 1984 by J. Abaffy,
C.G. Broyden, E. Spedicato and many co-authors (Bergamo, Dalian, Prague, Tehran...).

## Layout

| Folder | Content |
|---|---|
| `papers/` | arXiv papers (PDF + TeX source) on ABS methods and ABSPACK, with an index; `LITERATURE.md` lists the journal papers kept locally |
| `docs/ROADMAP.md` | plan for the general class, representations and all subclasses |
| `docs/ANALISI_VANTAGGI_E_EREDITA.md` | (Italian) honest comparison with classical methods, improvement ideas, who works on ABS today, where to find old code |
| `scripts/plss_equivalence.py` | check that PLSS (Brust-Saunders 2023) equals scaled ABS Huang with v = residual |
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
| `os_huang()` | optimally stable (v = A^-T p_i) | z = a_i, via `solve_optimally_stable` |
| `craig()` | optimally stable (v = A^-T p_i) | z = A^T r_i (ABS Craig), via `solve_optimally_stable` |

**Optimally stable subclass** (`solve_optimally_stable`): v_i = A^-T p_i without ever
computing the inverse. The user chooses z_i = A^T t_i and w_i = A^T u_i (t, u in R^m); the
code keeps an m x m matrix T_i with H_i^T A^T = A^T T_i, so p_i = A^T y_i with y_i = T_i t_i
known, and v_i = y_i. Tests check the theory: orthogonal search vectors, monotone decrease
of ||x_i - x*||, Huang identical to the basic-class Huang.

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

## Check against the papers

`cpp/examples/paper_benchmarks.cpp` rebuilds the deterministic test matrices of the
Bergamo/Prague experiments (IDF2: a_ij = (i-j)^2, IDF3: a_ij = i+j-(m+n)/2) and compares the
numerical rank found with the tables in `papers/` (the papers' random x* cannot be rebuilt,
so errors are only comparable qualitatively):

| problem | paper mod. Huang | ours mod. Huang | LAPACK gqr (paper) |
|---|---|---|---|
| IDF2 2000x2000 | 4 | 4 | 3 |
| IDF3 1050x950 | 2 | 2 | 2 |
| IDF3 2000x400 | 2 | 2 | 2 |
| IDF2 400x2000 | 3 | 4 | 3 |
| IDF3 950x1050 | 2 | 2 | 2 |

Note: the papers print IDF3 as |i+j-(m+n)/2|, but with the absolute value the matrix has full
rank while all the codes in the papers found rank 2; without it the rank is exactly 2, so the
absolute value looks like a typo (`--abs` tests the literal formula).

## Library layout (`cpp/include/absla/`)

| Header | Content |
|---|---|
| `matrix.hpp` | tiny dense `Matrix` / `Vector` and BLAS-1/2 helpers |
| `core.hpp` | the generic scaled ABS engine `solve_generic`, `Parameters`, reprojection, `refine` |
| `classic.hpp` | fast fixed methods `solve(A, b, Method::...)` |
| `implicit_lx.hpp` | **compact** implicit LU / LX (`solve_implicit`): n^3/3 flops, optional factors `P`, `L` and null-space basis `Z` |
| `subclasses.hpp` | parameter sets for the named subclasses: Huang, weighted Huang, ABS Cholesky, Hestenes-Stiefel (CG), implicit QR, GMRES, optimally stable (Huang, Craig) |
| `least_squares.hpp` | the six least-squares algorithms of Spedicato-Bodon (MP93), minimum-norm solutions, pseudoinverse |
| `kkt.hpp` | equality-constrained QP / KKT systems: null-space method built on the ABS factors, plus a full-system baseline |

All code is commented for readers who do not know the ABS literature.

## Tests (`ctest`, 6 programs)

* `test_core`: the invariants of the theory on every method (`H A^T V = 0`, `V^T A P` lower
  triangular, `H` idempotent with trace `n - rank`, `A^-1 = P L^-1 V^T`, general solution `x + H^T q`),
  compact versus dense LX, reprojection (Hilbert 10x10: loss of orthogonality 1.0 -> 1e-8),
  iterative refinement.
* `test_subclasses`: Hestenes-Stiefel iterates equal textbook CG, GMRES parameters give the
  Krylov minimum residual, Huang is minimum norm with orthogonal directions, weighted Huang equals
  `G^-1 A^T (A G^-1 A^T)^-1 b`, implicit QR has orthogonal `v_i`.
* `test_least_squares`: Algorithms 1-6 against Householder QR; rank-deficient (minimum norm,
  Moore-Penrose conditions) and underdetermined cases.
* `test_kkt`: null-space and full-system solvers against dense LU, positive definite and indefinite `G`,
  redundant and incompatible constraints.
* `test_abs`, `test_generic`: earlier regression tests.

Speed of the compact LX (600x600): 0.04 s versus 0.25 s for the dense formulation and 0.46 s
for the generic engine, same residual (`examples/lx_speed.cpp`).

## Least-squares experiment of the paper (`examples/mp93_family_b.cpp`)

Family B of Spedicato-Bodon (Math. Prog. 58, 1993): 243 well and 45 ill-conditioned integer
problems with known solution (random numbers differ from the paper, so only the ranking is
comparable). Mean log10 of the relative error in x:

| | A1 | A2 | A3 | A4 | A5 | A6 | Householder QR |
|---|---|---|---|---|---|---|---|
| well conditioned | -9.8 | -9.8 | -9.8 | -13.8 | -13.8 | -9.9 | -13.8 |
| ill conditioned | -6.4 | -4.0 | -3.6 | -11.1 | -10.8 | -6.1 | -10.6 |

As in the paper the Gram-Schmidt form (A5) and implicit QR (A4) are as accurate as Householder QR
(A5 best, A2/A3 worst on the ill-conditioned set).

## Benchmark against LAPACK and Eigen (`cpp/examples/benchmark_modern.cpp`)

Matrices with prescribed condition number (n = 300, least squares 1200x300), known solution,
relative forward error. LAPACK (OpenBLAS) and Eigen are optional (CMake detects them).

| square, cond | compact LX | LX, `dep_tol=1e-16` | LAPACK dgesv | Eigen LU |
|---|---|---|---|---|
| 1e2 | 2.4e-14 | 2.4e-14 | 1.8e-14 | 1.9e-14 |
| 1e6 | 9.9e-11 | 9.9e-11 | 2.9e-11 | 2.5e-11 |
| 1e10 | 4.7e-07 | 4.7e-07 | 2.0e-07 | 1.8e-07 |
| 1e14 | 2.2 (!) | 2.6e-03 | 1.4e-03 | 1.5e-03 |

| least squares, cond | implicit QR + reproj. | MGS (A5) | MGS `tol=1e-15` | dgels | Eigen QR |
|---|---|---|---|---|---|
| 1e2 | 7e-15 | 8e-15 | 8e-15 | 4e-15 | 5e-15 |
| 1e8 | 1.5e-09 | 1.5e-09 | 1.5e-09 | 9e-10 | 9e-10 |
| 1e12 | 1.0e-05 | 2e-01 | 1.0e-05 | 6e-06 | 6e-06 |

Findings: accuracy of ABS LX / implicit QR / MGS is the same order as LU / Householder QR
(within a factor 2-3); the failures at the largest condition numbers come only from the default
rank-detection tolerances (`dep_tol`, MGS `tol` = 1e-10), which declare nearly dependent rows
"dependent": lower them when the matrix is very ill conditioned. The normal-equation style
algorithms (A1 extended system, A3) lose accuracy as cond^2, as in the 1993 paper. For rank-deficient
problems (rank 150 of 300) MGS finds the exact rank and the minimum-norm solution to 2e-13, like SVD (dgelsd).
Speed: the scalar library is 2-10x slower than BLAS-based LAPACK/Eigen (compact LX 3 ms vs 1 ms
at n = 300); see the blocked LX below.

## Where ABS helps: the niche benchmark (`cpp/examples/benchmark_niches.cpp`)

**Streaming equations** (`incremental.hpp`, `IncrementalLX`): n = 1000 unknowns, equations arrive
one at a time and after each one x must satisfy all of them. One ABS step costs O(n k):

| equations so far k | ABS, per new equation | Eigen ColPivQR re-solve from scratch |
|---|---|---|
| 200 | 0.09 ms | 11 ms |
| 400 | 0.21 ms | 43 ms |
| 600 | 0.23 ms | 91 ms |
| 800 | 0.18 ms | 165 ms |

(100-1000x cheaper per update; the residual is about 5-10x larger, 1e-12 vs 1e-13. A classical QR with
Givens/Gram-Schmidt updating also achieves O(nk) per row; the ABS advantage is that no extra machinery
is needed: the same step that solves also updates.)

**KKT** (n = 800, 200 constraints): ABS null-space 0.23 s, ABS full LX 0.17 s, Eigen QR null-space 0.14 s,
Eigen LU on the full KKT matrix 0.05 s. Residuals 5e-12 (ABS null-space) vs 5e-14. So the ABS KKT solver
is correct but NOT faster than dense LU/QR at these sizes; its interest is the by-products and the
possibility of adding constraints one by one.

## Adaptive tolerances and the blocked LX

* `absla::auto_tol` (pass it as `dep_tol` / `tol`): rank-detection threshold `10 eps sqrt(max(m,n))`
  instead of a fixed 1e-10. With it the compact LX matches LAPACK at cond = 1e14 (error 2.6e-3 vs 1.4e-3
  for dgesv; the fixed tolerance gave 2.2) and MGS least squares matches dgels at cond = 1e12 (1e-5);
  rank-deficient problems still get the exact rank (150 of 300) and the minimum-norm solution.
* `solve_implicit_blocked` (`blocked_lx.hpp`): same algorithm and pivots as the compact LX, but b = 24
  equations are processed per panel so the compact block is read and written once per panel instead of once per
  equation (matrix-matrix instead of matrix-vector memory traffic), with optional OpenMP. Square system,
  random, `-O3 -march=native`, 4 cores:

| n | plain LX | blocked, 1 thread | blocked, 4 threads | LAPACK dgesv (OpenBLAS) |
|---|---|---|---|---|
| 1000 | 0.18 s | 0.08 s | n/a | 0.03 s |
| 2000 | 1.6 s | 0.73 s | 0.27 s | 0.20 s |

So the gap to LAPACK drops from 8-10x to about 1.3x with threads (about 3x on one thread). Build with
`cmake -DABSLA_NATIVE=ON` to use `-march=native`; OpenMP is picked up automatically.

## Limited memory: few equations, many unknowns (`limited_memory.hpp`)

With H_1 = I the Abaffian after k steps is `H = I - sum_j s_j g_j^T`: only 2k vectors are stored
and H, H^T are applied on the fly in O(nk) (in modified-Gram-Schmidt order, exact by the ABS
relation g_j . s_l = 0 for l < j). `solve_limited_memory` accepts every subclass with H_1 = I and
gives the same iterates as the dense engine (`test_limited_memory`, differences 1e-16).
`StreamingHuang` keeps the minimum-norm solution while equations arrive, one vector per equation.

Minimum-norm solution of a random m x n system (`examples/benchmark_limited_memory.cpp`):

| m x n | dense ABS H would need | LAPACK dgels (LQ) | ABS StreamingHuang | ABS Huang, limited memory |
|---|---|---|---|---|
| 50 x 2,000 | 32 MB, 0.57 s | 0.014 s, 0.8 MB | 0.004 s, 0.8 MB | 0.009 s, 1.6 MB |
| 50 x 20,000 | 3.2 GB | 0.085 s, 8 MB | 0.056 s, 8 MB | 0.11 s, 16 MB |
| 100 x 200,000 | 320 GB | 2.6 s, 160 MB | 4.3 s, 160 MB | 7.9 s, 320 MB |
| 200 x 200,000 | 320 GB | 4.1 s, 320 MB | 17.8 s, 320 MB | 29 s, 640 MB |
| 100 x 1,000,000 | 8 TB | 14.2 s, 800 MB | 25 s, 800 MB | 40 s, 1.6 GB |

All ABS solutions agree with dgels to 1e-17. Reading: limited memory turns ABS from impossible
(dense H) into feasible for n = 10^6; StreamingHuang uses the same memory as LQ and needs no
copy of A (rows can be discarded once processed), but it is 1.5-4x slower than OpenBLAS' blocked LQ on
large sizes. The general limited-memory engine costs 2x memory because it stores s_j and g_j for any subclass.

## Next steps

- Phase 4 (rest): iterative variants against CG/GMRES/LSQR, Hilbert/Kahan families, larger sizes, BLAS-3 blocking.
- Nonlinear ABS (math/0106029) once the Fortran 77 sources are recovered.
- Reproduce the remaining paper tables (IR50, IR500, KKT tables of math/0105076).
- Python bindings, possible Rust port of the same API.
