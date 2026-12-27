# ABS numerical methods

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25554865.svg)](https://doi.org/10.5281/zenodo.25554865)

Recovery and modern re-implementation of the **ABS (Abaffy-Broyden-Spedicato) algorithms**
for linear and nonlinear systems of equations, developed from 1984 by J. Abaffy,
C.G. Broyden, E. Spedicato and many co-authors (Bergamo, Dalian, Prague, Tehran...).

**Web site: <https://spedygiorgio.github.io/abs-numerical-methods-core/>** (guide, benchmarks, history).

## Honest summary: where ABS stands

State of `main` on 26 December 2026 (2.3.0). ABS is a unifying framework that is as accurate as the standard
solvers. It is rarely faster. It pays off when a problem changes a little and must be solved again, and
in a few ill-conditioned cases.

| Task | Compared with | Verdict |
|---|---|---|
| Dense square systems and least squares, solved once | LAPACK | Same accuracy (within a factor 2-4). The compiled library takes 1.5x the time of `dgesv` on 1 thread and about the same on 4; least squares takes 1.2-1.3x the time of `dgels` (up to 2.2x if the matrix is square) |
| Equations added one at a time | QR from scratch | 100x or more cheaper per equation. A row-updated QR has the same order of cost |
| Constraint added or removed, rank-one change | our own solve from scratch | 20 to 290x cheaper. The same algebra as known update formulas. After many changes call `solve(b)`: the carried solution drifts |
| Quadratic programming | quadprog, DAQP, qpOASES | From scratch equal to the fastest (DAQP) from 50 unknowns, up to 1.9x slower below 20. In sequences of similar programs, as in control, the warm start (`QpSequence`) is 1.6-5.2x faster than `solve_qp`, but DAQP is still 2.0-3.4x faster. Correct on 1800 difficult programs, where quadprog fails on redundant equations (`docs/QP_SOLVERS.md`) |
| Band matrices with full rows and columns at the end | LAPACK `dgbsv` and a Schur complement, KLU | Up to 1.5x slower than LAPACK, 4 to 160x more accurate when the band is ill-conditioned, and works when it is singular (`docs/BANDED.md`) |
| Least squares and minimum norm, band matrices | SuiteSparseQR, normal equations | Same accuracy as SuiteSparseQR, about 2x faster. With Householder reflections: the ABS formulas as published lose digits. The normal equations are faster still, and less accurate (`docs/BANDED.md`) |
| Smoothing of mortality tables (Whittaker-Henderson) | the R package WH, LAPACK band Cholesky | Same fits. Equal speed on one dimension, 1.4-2.3x slower on two (`docs/WHITTAKER_HENDERSON.md`) |
| Symmetric indefinite systems, iterative | MINRES | Not faster: to reach the same error `fridman` needs about 12% more products (median, 109 SuiteSparse matrices). The best error it can reach is at least 10x smaller in 62 of 218 systems with diagonal scaling only (10x larger in 11); with an incomplete factorisation as preconditioner it is the opposite (5 against 22) (`docs/CONJUGATE_TYPE.md`) |
| Ill-conditioned iterative problems | CG, LSQR | Converges where they stall. Full re-orthogonalisation does the same for less |
| Linear programming, nearly dependent constraints | refined Cholesky | More accurate with Huang's method; 2-3x slower, no gain on 13 of 14 Netlib problems |
| Two equations per step | implicit LX, one equation | Same accuracy and cost, if the pair is combined by a rotation. The published scaling loses digits, and the claimed gain in accuracy did not show |
| Optimally conditioned scaling (Spedicato-Yang 1990) | Huang with reprojection, implicit LX | No gain on the methods in use. It recovers many digits only with arbitrary parameters, which remain worse than Huang |
| Random right-hand side | exact propagation of the covariance | A new capability more than a contest: the law of the solution for any ABS method. Huang gives the smallest total variance; implicit LX 1.3-9 times more (median, random matrices) |
| Linear inequalities | our Goldfarb-Idnani | Slower (134 ms against 22 ms, 2000 inequalities in 100 unknowns). It adds a checked certificate when there is no solution |
| Nonlinear least squares | Levenberg-Marquardt | Cheaper when the residual at the minimum is large (188 against 298 evaluations, median, random problems in 10 unknowns). 6% more work on 23 classic problems. The option `second_order` learns the neglected term and brings both to about the same, much lower, cost (122). On 62 larger problems from far starting points the damped ABS methods solve 48 and 55, Levenberg-Marquardt 56: it is the default |
| Nonlinear equations | Newton, Broyden | Fewer derivatives on some problems. From 600 random starting points the damped ABS methods solve 477 and 479, damped Newton 454, MINPACK 395; Newton is much better on the ill-conditioned Watson problems. Quasi-Newton ABS with the same safeguards solves 442 to 507 (Broyden 447), usually with one Jacobian |
| Sparse direct solves | UMFPACK | Clearly worse: 20 to 140x slower on generated matrices, 1.5 to 78x (median 13) on the public Harwell-Boeing matrices (`docs/MEASUREMENTS.md`) |
| Integer (Diophantine) systems | FLINT, PARI | Exact, all integer solutions. Without lattice reduction the numbers outgrow 64 bits at 20 unknowns. Fine up to about 20 unknowns; with 80 PARI and FLINT are 30 to 130 times faster (`docs/INTEGER_ABS.md`). Smith form: 350 times slower than PARI at n = 20 (`docs/SMITH_NORMAL_FORM.md`) |

The details, with the measurements, are in the sections below and in `docs/`.

## Layout

| Folder | Content |
|---|---|
| `papers/` | index of the arXiv papers on ABS methods and ABSPACK, with links; `LITERATURE.md` lists the journal papers. The papers themselves are not redistributed |
| `docs/ROADMAP.md` | plan for the general class, representations and all subclasses |
| `docs/ANALISI_VANTAGGI_E_EREDITA.md` | (Italian) honest comparison with classical methods, improvement ideas, who works on ABS today, where to find old code. Not included in the release archives |
| `scripts/plss_equivalence.py` | check that PLSS (Brust-Saunders 2023) equals scaled ABS Huang with v = residual |
| `benchmarks_suite/` | 139 problems with a known answer (ill-conditioned, rank-deficient, incremental, integer), the programs that write them and the results of ABSPACK and LAPACK |
| `code/original/` | notes on the only code printed in the papers (C++ implicit LU, math/0105167) |
| `site/` | source of the project web site (plain HTML and CSS, published with GitHub Pages; see `site/README.md`) |
| `cpp/` | modern header-only C++17 library `absla` with tests and examples |
| `cpp/src/`, `cpp/include/abspack.h` | compiled library `abspack` with a stable C interface, for use from any language; double and single precision, complex numbers (`docs/C_API.md`). The Python package `abspack`, built on it, is in [abs-numerical-methods-python](https://github.com/spedygiorgio/abs-numerical-methods-python), the R package in [abs-numerical-methods-rstat](https://github.com/spedygiorgio/abs-numerical-methods-rstat) |
| `rust/` | Rust package `abspack`, a safe interface to the same library, on [crates.io](https://crates.io/crates/abspack) (`rust/README.md`) |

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
numerical rank found with the tables of the papers (the papers' random x* cannot be rebuilt,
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
| `level2.hpp` | the matrix-vector loops shared by the methods that take one equation at a time; the compiled library passes them to the BLAS |
| `core.hpp` | the generic scaled ABS engine `solve_generic`, `Parameters`, reprojection (never, always or only where needed: `docs/REPROJECTION.md`), `refine` |
| `classic.hpp` | fast fixed methods `solve(A, b, Method::...)` |
| `implicit_lx.hpp` | **compact** implicit LU / LX (`solve_implicit`): n^3/3 flops, optional factors `P`, `L` and null-space basis `Z` |
| `subclasses.hpp` | parameter sets for the named subclasses: Huang, weighted Huang, ABS Cholesky, Hestenes-Stiefel (CG), implicit QR, GMRES, optimally stable (Huang, Craig) |
| `iterative_refinement.hpp` | **solutions correct to about 15 digits** for the numbers given, up to condition numbers of about 1e14: `solve_refined` (systems), `least_squares_refined` (least squares and minimum norm). Factors in `float` or `double`, residual in twice the working precision, GMRES before new factors in `double`. Results in `docs/ITERATIVE_REFINEMENT.md` |
| `implicit_qr.hpp` | compact implicit QR for least squares, with reprojection of search and scaling vectors, the Gram-Schmidt form of 1989 and minimum-norm solutions. Results in `docs/IMPLICIT_QR_BLOCK_HUANG.md` |
| `block_huang.hpp` | block modified Huang, `double` or `float`, optional OpenMP. Results in the same document |
| `two_step.hpp` | two equations per step (`solve_two_step`), after Amini et al. 2004 (rank-two update) and Asadbeigi et al. 2017, with a stable rotation in place of the residual scaling. Results in `docs/TWO_STEP.md` |
| `blocked_lx.hpp` | blocked implicit LX, optional OpenMP (`solve_implicit_blocked`) |
| `incremental.hpp` | `IncrementalLx`: equations added one at a time, removed, or changed by a rank-one term `u v^T`, in O(n m) |
| `optimal_scaling.hpp` | optimally conditioned scaling vectors (Spedicato-Yang 1990) for any ABS method with `H_1 = I` (`solve_optimally_conditioned`), without `A^-T` and for rectangular systems. Results in `docs/OPTIMAL_SCALING.md` |
| `stochastic.hpp` | `A xi = eta` with a random right-hand side (Han, Xia, Del Popolo 2001): mean and covariance of the solution and of the step lengths (`solve_stochastic`), also with a random starting point (conditional laws). Results in `docs/STOCHASTIC.md` |
| `rank_one.hpp` | general solution of `(A + u v^T) x = b` from the one of `A x = b`, for any scaled ABS method (`solve_rank_one_revised`, Amini 2004). Results in `docs/RANK_ONE_UPDATE.md` |
| `least_squares.hpp` | the six least-squares algorithms of Spedicato-Bodon (MP93), minimum-norm solutions for any rank (`least_squares_min_norm`, `implicit_lx_least_squares`), pseudoinverse |
| `kkt.hpp` | equality-constrained QP / KKT systems: null-space method built on the ABS factors, one-sided reduction, modified Huang (minimum norm when the minimiser is not unique), plus a full-system baseline |
| `xia.hpp` | **Xia's symmetric algorithm** (`XiaAbaffian`: Huang with `H_1 = G^-1`), rows added and removed in O(n^2), BFGS update of `G` |
| `quadratic_programming.hpp` | strictly convex QP with equalities and inequalities (`solve_qp`, Goldfarb-Idnani = Xia), also many in sequence with a warm start (`QpSequence`), nearest feasible point |
| `feasible_direction.hpp` | smooth `f` with linear constraints (`minimize_linear_constraints`): Wolfe, Rosen and Xia as one ABS class. Results of the three headers in `docs/XIA_FEASIBLE_DIRECTIONS.md`; comparison with quadprog, DAQP and qpOASES in `docs/QP_SOLVERS.md` |
| `normal_equations.hpp` | normal equations of the second kind `A A^T x = b` (interior point methods) without forming `A A^T` (`solve_normal_second_kind`, `ScaledNormalEquations`), after Spedicato-Bonomi 2007. Results in `docs/NORMAL_EQUATIONS.md` |
| `explicit_inequalities.hpp` | **all** the solutions of `A x <= b` (m <= n, full rank) with a formula, and the LP `max c^T x` on that set without iterations (Esmaeili, Mahdavi-Amiri, Spedicato 2004) |
| `linear_inequalities.hpp` | a point with `A x = b`, `C x <= d`, any size and rank, or a certificate that none exists (after Pang, Spedicato, Xia, Wang 2007). Results of the two headers in `docs/LINEAR_INEQUALITIES.md` |
| `linear_programming.hpp`, `mps.hpp` | primal-dual interior point method for linear programming (`solve_lp`) with interchangeable Cholesky or ABS linear algebra, and a reader of MPS files. Results on 14 Netlib problems in `docs/INTERIOR_POINT_LP.md` |
| `simplex_lx.hpp` | simplex method on the Abaffian of implicit LX (`solve_simplex`): upper bounds, proofs of infeasibility and unboundedness, restart after a change of the data (`SimplexLx`). Results in `docs/SIMPLEX_LX.md` |
| `limited_memory.hpp` | the Abaffian as `I - sum s_j g_j^T` (any subclass with H_1 = I), `StreamingHuang` |
| `krylov.hpp` | textbook CG and Craig (optionally with full or limited re-orthogonalisation), GMRES(k), LSQR, and the ABS forms ABS-CG, ABS-GMRES, ABS-LSQR in operator form (dense, sparse or user-defined matrix), with restart or sliding window |
| `conjugate_type.hpp` | methods with short recurrences from the 1989 book: **symmetric indefinite systems** (`fridman`), nonsymmetric ones (`bicg`), preconditioned CG and the class of Voyevodin. Results, and misprints of the book, in `docs/CONJUGATE_TYPE.md` |
| `truncated.hpp` | ABS methods that keep only the last K directions (`solve_truncated`): K = 1 gives Kaczmarz, Gauss-Seidel and De la Garza, K = n the direct methods. Results in `docs/TRUNCATED.md` |
| `banded.hpp` | banded and tridiagonal systems (`solve_banded`, `solve_tridiagonal`): implicit LX with a moving window, O(n kl ku) operations, redundant equations allowed; also with full rows and columns at the end (`solve_bordered`), or with the rows supplied one at a time (`solve_banded_rows`) |
| `banded_qr.hpp` | least squares and minimum norm for band and staircase matrices of any rank, by Householder reflections: O((m + n) w^2) operations |
| `sparse.hpp` | CSR sparse matrix, Matrix Market reader/writer, model problems (2D Poisson, convection-diffusion, banded, random sparse) |
| `randomised.hpp` | scaled Huang with random scaling vectors and limited memory (`solve_randomised`), from randomised Kaczmarz to finite termination, for compatible systems. Comparison with LSQR in `docs/RANDOMISED.md` |
| `sparse_lx.hpp` | implicit LU/LX for sparse matrices (`solve_sparse_lx`): natural, largest and Markowitz-threshold pivots, fill-in and growth statistics |
| `nonlinear.hpp` | **nonlinear ABS class** for F(x) = 0 (`solve_nonlinear`): Huang, modified Huang, orthonormal Huang (Brent), implicit LU (Brown), classical Newton as reference; analytic, finite-difference or reduced finite-difference derivatives (n(n+1)/2 per sweep), halving line search, cost statistics. Test functions of math/0106029 in `nonlinear_problems.hpp`. Results in `docs/NONLINEAR_ABS.md` |
| `nonlinear_multistep.hpp` | multistep block ABS (order t+2 with one Jacobian per iteration) and quasi-Newton ABS (one Jacobian in total, O(n^2) per iteration), from the Galántai-Spedicato 2007 survey. Results in `docs/NONLINEAR_MULTISTEP.md` |
| `nonlinear_block.hpp` | the scaled **block** nonlinear ABS algorithm of the 1989 book: blocks of equations between Newton and Brown/Brent, several choices of directions. Results in `docs/NONLINEAR_BLOCK.md` |
| `nonlinear_robust.hpp` | nonlinear ABS from **poor starting points** (`solve_nonlinear_robust`): damping, automatic order of the equations, Levenberg-Marquardt fallback. The 14 MINPACK test systems are in `nonlinear_hard_problems.hpp`. Results in `docs/NONLINEAR_ROBUST.md` |
| `nonlinear_quasi_newton.hpp` | the same safeguards for the quasi-Newton methods (`solve_quasi_newton_robust`): damped step, a new Jacobian only when the updated matrix no longer gives a good step |
| `nonlinear_difference.hpp` | nonlinear ABS **without derivatives** (`solve_difference_abs`): Schmidt-Hoyer and Jeney classes (N4-N6 of the 2007 survey), n(n+1)/2 differences per sweep, multistep form |
| `nonlinear_least_squares.hpp` | **nonlinear least squares** min f^T f (`solve_nonlinear_least_squares`): Levenberg-Marquardt by default, and orthogonally scaled ABS sweeps in the same code. Automatic derivatives in `forward_ad.hpp`, test problems in `nonlinear_ls_problems.hpp`. Results in `docs/NONLINEAR_LEAST_SQUARES.md` |
| `sparse_secant.hpp` | **quasi-Newton updates with sparsity and symmetry** (Spedicato, Zhao 1993): explicit formula, least change, positive definite correction, and a trust-region minimiser for many unknowns (`minimize_sparse`). Results in `docs/SPARSE_SECANT.md` |
| `diophantine.hpp`, `lattice_reduction.hpp`, `bigint.hpp` | **integer ABS**: all the integer solutions of `A x = b` (`solve_diophantine`) and Hermite normal form, exact, with built-in arbitrary-precision integers. Results in `docs/INTEGER_ABS.md` |
| `integer_inequalities.hpp` | **all** the integer solutions of `A x <= b` (m <= n, full rank) and the integer linear program `max c^T x` on that set (Esmaeili, Mahdavi-Amiri, Spedicato 2001), exact. Results in `docs/INTEGER_ABS.md` |
| `smith.hpp` | **Smith normal form** V^T A U = S of an integer matrix by the scaled extended integer ABS algorithm of Golpar-Raboky and Mahdavi-Amiri (2012), and the quadratic equation x^T B y = b. Results in `docs/SMITH_NORMAL_FORM.md` |
| `interlocking.hpp` | generalized ABS of Golpar-Raboky and Mahdavi-Amiri: WZ, ZW and octant factorizations, real or integer |

All code is commented for readers who do not know the ABS literature.

## Tests (`ctest`, 44 programs for the C++ core plus those of the compiled library)

* `test_core`: the invariants of the theory on every method (`H A^T V = 0`, `V^T A P` lower
  triangular, `H` idempotent with trace `n - rank`, `A^-1 = P L^-1 V^T`, general solution `x + H^T q`),
  compact versus dense LX, reprojection (Hilbert 10x10: loss of orthogonality 1.0 -> 1e-8),
  iterative refinement.
* `test_subclasses`: Hestenes-Stiefel iterates equal textbook CG, GMRES parameters give the
  Krylov minimum residual, Huang is minimum norm with orthogonal directions, weighted Huang equals
  `G^-1 A^T (A G^-1 A^T)^-1 b`, implicit QR has orthogonal `v_i`.
* `test_least_squares`: Algorithms 1-6 against Householder QR; rank-deficient (minimum norm,
  Moore-Penrose conditions) and underdetermined cases; four methods on known solutions of any shape and rank up to cond 1e10.
* `test_iterative_refinement`: integer Hilbert matrices with a known solution, cond up to 1.6e13, exact to the last digits for
  systems, least squares and minimum norm; fallback from `float` to `double`; extreme scaling; dependent and incompatible rows.
* `test_kkt`: null-space, one-sided, modified Huang and full-system solvers against dense LU, positive definite and indefinite `G`,
  redundant and incompatible constraints.
* `test_explicit_inequalities`, `test_linear_inequalities`: the statements of the two papers one by one;
  3000 degenerate integer systems where every answer is proved, by substitution or by a Farkas certificate.
* `test_xia`, `test_qp`, `test_feasible_direction`: Xia's Abaffian against its definition, also after
  thousands of added and removed rows; QP against exhaustive search over the active sets; the three
  feasible-direction methods against their classical formulas and on Hock-Schittkowski problems.
* `test_rank_one`: general solution after a rank-one change for seven ABS methods, every case of Amini's
  theorem (rank up, down, no solution), thousands of mixed updates of the streaming LX.
* `test_krylov`: ABS-CG / ABS-GMRES / ABS-LSQR in operator form give the same iterates as the
  dense ABS engine and as textbook CG / GMRES / LSQR (differences 1e-16 after 6 steps); all
  solvers converge on sparse Poisson, convection-diffusion and least-squares problems, also
  restarted; CSR products and Matrix Market round trip.
* `test_sparse_lx`: sparse LX equals the dense compact LX (same pivots), every pivot rule on
  model problems, redundant / incompatible / underdetermined systems, fill-in counts against the
  theory, and the growth monitor flags the unstable Markowitz threshold 0.1.
* `test_blocked`, `test_incremental`, `test_limited_memory`: blocked LX, streaming LX, limited memory.
* `test_craig`: ABS-Craig in limited memory = dense optimally stable Craig = textbook Craig, iterate by iterate.
* `test_reprojection`: the "twice is enough" rule of Abaffy (2016, 2017) in the dense engine, without Abaffian and in the iterative methods.
* `test_conjugate_type`: the theorems of chapter 8 of the 1989 book, one by one; Fridman, Lanczos, Voyevodin and Hegedüs-Bodócs = scaled ABS methods, iterate by iterate.
* `test_kkt_sparse`: projected CG with the Huang projector, with and without the incomplete Cholesky preconditioner, against the dense ABS null-space solver.
* `test_nonlinear`: frozen-row ABS = Newton iterate by iterate, the three Huang forms agree, one sweep solves an affine system, quadratic convergence, Rosenbrock in one sweep (Newton: two), n(n+1)/2 derivatives per sweep with reduced finite differences, dependent rows skipped where Newton+LU breaks down.
* `test_nonlinear_multistep`: t = 0 equals the plain nonlinear ABS, one block equals Shamanskii-Newton, measured order t+2, N7 = N9, inverse and QR Broyden agree.
* `test_truncated`: truncated ABS methods against textbook Kaczmarz, Gauss-Seidel and De la Garza (memory 1) and against the direct methods (full memory).
* `test_banded`: 14,000 random banded and tridiagonal systems, many of deficient rank or incompatible, against the dense implicit LX; 20,000 bordered ones, periodic systems whose band is singular, rows one at a time.
* `test_banded_qr`: 8,000 random band, staircase and irregular systems, half of them with redundant equations: the normal equations hold, x is in the space of the rows, rank and compatibility as in the dense method.
* `test_nonlinear_block`: one block = Newton, blocks of one = the methods of `nonlinear.hpp`, one cycle solves a linear system, quadratic convergence with and without scaling.
* `test_nonlinear_quasi_newton`: same iterates as the plain methods near a solution, ||F|| never increases, singular Jacobian at the start, no solution, regions where F is not defined.
* `test_nonlinear_robust`: damped sweep = damped Newton step up to O(lambda^2), a point where a plain line search on the ABS step must fail, ||F|| decreases at every iteration, result independent of the order of the equations, MINPACK problems against an independent transcription.
* `test_nonlinear_difference`: equal to literal transcriptions of algorithms N4 and N5, number of evaluations, measured order 2 and t+2, only 1 with a constant large step.
* `test_nonlinear_least_squares`: frozen sweep = textbook Gauss-Newton and Levenberg-Marquardt, full sweep = the class with the dense Abaffian, measured local rates = theory, a minimiser that repels Gauss-Newton and attracts ABS, published minima of 23 More-Garbow-Hillstrom problems, second-order term exact and learnt.
* `test_number_types`: the C interface in single precision and with complex numbers, each result against the conditions that define it.
* `test_simplex`: against the enumeration of all the vertices and the interior point method, proofs checked on the data, Abaffian after the updates = ABS engine, cycling and degenerate problems, sequences of problems.
* `test_randomised`: randomised ABS methods against the ABS engine with the same scaling vectors, textbook randomised Kaczmarz and Craig; finite termination for any shape and rank.
* `test_plss`: PLSS equals the scaled ABS method of the note in `notes/plss-abs/`.
* `test_plss`: PLSS equals a scaled ABS method.
* `test_normal_equations`: `A A^T x = b` against dense LU, redundant rows (minimum norm), incompatible systems, a case where `A A^T` is singular in double precision, sequences of scaled systems.
* `test_lp`: LPs with known solution (with upper bounds, redundant and nearly dependent constraints) for every linear solver, MPS reader.
* `test_implicit_qr`, `test_block_huang`: compact implicit QR with reprojection, block modified Huang against the dense form.
* `test_optimal_scaling`: the formula of Spedicato and Yang against the form without `A^-T`, same iterates and update matrix
  `W^T A^T V = I` for eight methods, the bound for bordered matrices, rounding errors with oblique updates.
* `test_stochastic`: the example of the 2001 paper with exact fractions, `A Sigma A^T = Cov(eta)` for every method, samples of a
  non-normal right-hand side, redundant equations, minimum variance of Huang, conditional laws against the textbook formulas.
* `test_two_step`: step i solves 2i equations, equality with the scaled ABS class and with block Huang (block 2), zero residuals, dependent rows, operation count.
* `test_diophantine`: exact integer solutions against the classical criterion of the minors, integer bases, uniqueness of the Hermite form, the counterexample to Egerváry's claim, examples of the 2021 factorization paper.
* `test_smith`: Smith normal form against the gcds of the minors, unimodular V and U by cofactors, example 7.1 of the 2012 paper, the quadratic equation x^T B y = b.
* `test_robustness`: data in extreme units, hidden rank, singular and contradictory systems, sequences of changes, constraints; every
  answer is checked by itself, not against another program (`docs/ROBUSTNESS.md`).
* `test_abs`, `test_generic`: earlier regression tests.

Speed of the compact LX (600x600): 0.04 s versus 0.25 s for the dense formulation and 0.46 s
for the generic engine, same residual (`examples/lx_speed.cpp`).

## Least-squares experiment of the paper (`examples/mp93_family_b.cpp`)

Family B of Spedicato-Bodon (Math. Prog. 58, 1993): 243 well and 45 ill-conditioned integer
problems with known solution (random numbers differ from the paper, so only the ranking is
comparable). Mean log10 of the relative error in x:

| | A1 | A2 | A3 | A4 | A5 | A6 | Householder QR |
|---|---|---|---|---|---|---|---|
| well conditioned | -9.8 | -9.8 | -9.8 | -13.8 | -13.9 | -14.0 | -13.8 |
| ill conditioned | -6.6 | -4.0 | -3.6 | -11.1 | -11.1 | -11.2 | -10.6 |

As in the paper the Gram-Schmidt form (A5) and implicit QR (A4) are as accurate as Householder QR
(A2/A3 worst on the ill-conditioned set).  A6 (implicit QR factors reused for the right-hand side)
was at -9.9 / -6.1 while it used the formula `sum p_i (v_i.b)/(v_i.v_i)`, which needs orthogonal
scaling vectors; it now replays the ABS steps with the stored vectors and is the most accurate.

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
rank-detection tolerances (`dep_tol` = 1e-10), which declare nearly dependent rows
"dependent": lower them when the matrix is very ill conditioned. The normal-equation style
algorithms (A1 extended system, A3) lose accuracy as cond^2, as in the 1993 paper. For rank-deficient
problems (rank 150 of 300) MGS finds the exact rank and the minimum-norm solution to 2e-13, like SVD (dgelsd).
Speed: the scalar, header-only code is 2-10x slower than BLAS-based LAPACK/Eigen (compact LX 3 ms vs 1 ms
at n = 300); see the blocked LX below.

## Public matrices and repeated timings (`docs/MEASUREMENTS.md`)

All the 151 real Harwell-Boeing matrices of order up to 2500, treated as dense. The compiled implicit LX is as accurate as LAPACK's expert
driver `dgesvx` and at least 10 times more accurate than `dgesv` on 33 of the 126 nonsingular matrices, because its pivots do not depend on the scale of the
equations. The document also describes how times are now measured: alternating rounds, medians, and ranges over several runs.

## Where ABS helps: the niche benchmark (`cpp/examples/benchmark_niches.cpp`)

**Streaming equations** (`incremental.hpp`, `IncrementalLx`): n = 1000 unknowns, equations arrive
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
  use it for full-rank matrices only: on rank-deficient ones rounding noise often passes for a new equation
  (rank too large in 17 of 200 random 40 x 40 matrices of rank 20 for the compact LX, 45 of 200 for
  `IncrementalLx`), while the fixed 1e-10 was right every time. The compiled library uses 1e-11 and
  examines the doubtful equations last (`docs/ROBUSTNESS.md`).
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

## Iterative methods: ABS forms against CG, GMRES, LSQR (`examples/benchmark_iterative.cpp`)

CG, GMRES and LSQR are members of the ABS class (`v = p, z = r`; `v = A p, z = r`;
`v = A p, z = A^T r`). `krylov.hpp` runs the ABS forms with the limited-memory Abaffian on any
matrix (dense, CSR or an implicit operator) and compares them with textbook implementations.
Full output: `docs/results/benchmark_iterative.txt`. Single thread, x_0 = 0, stop at
`||r|| <= 1e-8 ||b||` (least squares: `||A^T r|| <= 1e-10 ||A^T b||`).

**I1. SPD with the Strakos spectrum (n = 1000), where CG loses orthogonality.** Iterations
(time):

| cond | CG | CG + full reorth. | ABS-CG (full H) | ABS-CG window 20 |
|---|---|---|---|---|
| 1e2 | 68 (0.8 ms) | 59 (2.6 ms) | 59 (4.7 ms) | 68 |
| 1e4 | 392 (4 ms) | 133 (10 ms) | 133 (20 ms) | 383 |
| 1e6 | 2051 (15 ms) | 205 (25 ms) | 205 (45 ms) | 2146 |
| 1e8 | not converged in 6000 | 267 (31 ms) | 267 (65 ms) | not converged |
| 1e10 | not converged in 6000 | 274 (33 ms) | 274 (71 ms) | not converged |

Loss of orthogonality of the residuals: about 0.9 for CG, 1e-8 for ABS-CG. The Abaffian does
what it promises: it acts as a full re-orthogonalisation and cuts the iterations by up to 10x,
and it converges where CG stalls. But the honest comparison is with **CG plus explicit full
re-orthogonalisation**, a standard trick: same iterations, **half the memory** (one vector per
step instead of two) and **half the time**. A sliding window (truncated ABS) does not help: the
lost orthogonality is global. Curiosity confirmed by the tests: with a window of ONE correction
ABS-CG gives exactly the CG iterates, i.e. CG's short recurrence is the 1-term truncation of the
Abaffian.

**I2. 2D Poisson (sparse, CG has no orthogonality problem).** All variants need the same
iterations (139, 261, 363 for n = 2,500 / 10,000 / 22,500); full ABS-CG costs 25-100x the time
of CG (5.3 s vs 0.06 s at n = 22,500) and 131 MB instead of 0.5 MB. Eigen's CG matches ours.

**I3. Nonsymmetric convection-diffusion (n = 4096).** Iterations / products with A:

| Peclet | GMRES | ABS-GMRES | GMRES(30) | ABS-GMRES restart 30 | ABS-GMRES window 30 | Eigen BiCGSTAB |
|---|---|---|---|---|---|---|
| 0.1 | 153 / 153 | 153 / 306 | 246 / 254 | 246 / 492 | 259 / 518 | 109 / 218 |
| 0.5 | 133 / 133 | 133 / 266 | 287 / 296 | 287 / 574 | 285 / 570 | 115 / 230 |
| 1.0 | 127 / 127 | 127 / 254 | 329 / 339 | 329 / 658 | 290 / 580 | 123 / 246 |
| 2.0 | 140 / 140 | 140 / 280 | 359 / 370 | 359 / 718 | 315 / 630 | 232 / 464 |

ABS-GMRES reproduces GMRES exactly (same iterations, restarted too) at twice the products, memory
and time: GMRES already stores an orthonormal basis, the Abaffian adds nothing. The sliding window
is 10-12% better than restarting at the same memory for larger Peclet numbers, but still costs
more time than GMRES(30).

**I4. Sparse least squares 3000 x 1000 (8 non-zeros per row), cond(A) 2e2 ... 2e8:**

| cond(A) | LSQR | ABS-LSQR | excess residual LSQR / ABS-LSQR vs dense QR |
|---|---|---|---|
| 2.3e2 | 1391 its, 0.08 s | 532 its, 0.31 s | 3e-13 / 1e-12 |
| 1.9e4 | not converged (10,000 its) | 756 its, 0.59 s | 2e-3 / 5e-9 |
| 1.7e6 | not converged | 804 its, 0.70 s | 6e-2 / 2e-5 |
| 1.6e8 | not converged | 734 its, 0.64 s | 1e-1 / 2e-2 |

This is the clearest ABS win: LSQR loses orthogonality and stalls, ABS-LSQR terminates in fewer
than n steps (exact finite termination survives thanks to H) with 12 MB of memory. Again an
LSQR with full re-orthogonalisation would close most of the gap, and at this size a dense QR
(0.14 s) is faster than both; the iterative route matters when A is too large to factor.

**Verdict on part A.** The ABS forms are correct members of the Krylov family and the Abaffian
gives robustness on ill-conditioned problems (up to 10x fewer iterations, convergence where CG/LSQR
stall). The same robustness is available more cheaply from explicit re-orthogonalisation, so ABS
does not beat the state of the art here; its value is a unified derivation (one engine, a
parameter choice per method) and the by-products of H (null space, general solution).

## Sparsity: sparse implicit LX against sparse LU (`examples/benchmark_sparse.cpp`)

`solve_sparse_lx` reads A by rows (CSR) and stores the compact Abaffian block C sparsely.
Theory derived in `sparse_lx.hpp` and confirmed by the tests: the rows of C are a basis of the
null space of the processed equations, `[-B^-1 N; I]`, which fills much more than the LU factors.
For a tridiagonal matrix C has ONE non-empty row (peak n entries, fine) but the search directions
are dense (nnz(P) = n^2/2), so the work is O(w n^2) for half-bandwidth w instead of O(w^2 n) for
band LU. Full output: `docs/results/benchmark_sparse.txt`. Time and fill (ABS: nnz of all search
directions P; LU: nnz(L+U)):

| matrix | ABS natural | ABS + AMD ordering | dense LX | Eigen SparseLU COLAMD | UMFPACK |
|---|---|---|---|---|---|
| tridiagonal n = 8000 | 0.86 s, 32M | 0.81 s, 32M | - | 0.002 s, 32k | 0.006 s, 32k |
| band w = 5, n = 4000 | 0.37 s, 8M | 0.40 s, 8M | 14.8 s | 0.003 s, 48k | 0.005 s, 48k |
| Poisson 60x60 | 2.06 s, 6.5M | 0.24 s, 0.66M | 10.8 s | 0.008 s, 180k | 0.008 s, 120k |
| Poisson 100x100 | 27.2 s, 50M | 1.96 s, 3.3M | - | 0.025 s, 646k | 0.027 s, 413k |
| conv-diff 60x60 | 1.99 s, 6.5M | 0.24 s, 0.66M | 10.8 s | 0.007 s, 180k | 0.007 s, 120k |
| random 2000, 5/row | 3.35 s (largest pivot), 1.6M | 2.27 s, 1.3M | 1.7 s | 0.12 s, 986k | 0.10 s, 559k |

All residuals are 1e-14 or better, except one case below. Findings:

* Sparse storage makes ABS 5-40x faster than the dense compact LX on structured matrices (on the
  random matrix it is slower than dense LX: the fill is almost complete), and a fill-reducing
  ordering (AMD on `A + A^T`, applied to equations and unknowns) gives another 8-14x on 2D grids.
  Even so, the best ABS variant stays **20-140x slower than UMFPACK / Eigen SparseLU** and keeps
  2-1000x more non-zeros: the plan's hypothesis that bands stay bands is **false** for implicit LU
  as long as P is stored (P = U^-1 fills; the next section avoids it), and modern multifrontal codes win clearly on every matrix tried.
* Markowitz-style pivot choice (shortest row of C among `|s_k| >= u max|s|`) cuts nnz(P) by
  15-60% with u = 0.1, but **u = 0.1 is numerically unsafe**: on convection-diffusion 60x60 the
  entries of C grew to 1e15 and the residual to 1e5 (a replay of the same pivots with the dense
  engine fails identically, so it is real growth). Default is therefore u = 0.5 and the result
  reports `growth = max |C|` as a warning flag.
* Real-world matrices: `./benchmark_sparse file.mtx` runs the comparison on any Matrix Market file
  such as those downloaded by `scripts/get_matrices.py`. On 42 Harwell-Boeing matrices ABS is 1.5 to 78 times slower than
  UMFPACK, 13 in the median (`docs/MEASUREMENTS.md`).

## Banded systems: a moving window (`examples/benchmark_banded.cpp`)

An equation of a banded system touches only kl+ku+1 unknowns, so only a window of H of ku+1 rows and kl+ku+1 columns is
needed at each step, whatever the pivots are. `banded.hpp` keeps this window and never stores the search
directions; the solution is recovered at the end from the pivot rows. The work is O(n kl ku) and the memory O(n ku).

Milliseconds, one thread of a Xeon at 2.1 GHz, OpenBLAS, random entries (in "dominant" the diagonal is large and the pivots do
not move). Errors are of the same order in all the cases. Full output: `docs/results/benchmark_banded.txt`.

| n, kl = ku | ABS, general | LAPACK, general | ABS, dominant | LAPACK, dominant |
|---|---|---|---|---|
| 1,000,000, 1 (`solve_tridiagonal`, `dgtsv`) | 19.5 | 18.8 | 13.6 | 16.4 |
| 1,000,000, 1 (`solve_banded`, `dgbsv`) | 62 | 80 | 57 | 65 |
| 500,000, 2 | 38 | 53 | 37 | 43 |
| 200,000, 5 | 33 | 30 | 25 | 20 |
| 100,000, 10 | 37 | 29 | 26 | 21 |
| 50,000, 30 | 66 | 45 | 48 | 34 |
| 20,000, 100 | 206 | 59 | 153 | 43 |

* On tridiagonal systems ABS and `dgtsv` are equal with general matrices, and ABS is 1.2 times faster with a dominant diagonal.
  The factor of about 2 of the published tables (CEJOR 18, 2010; a vector machine of 1993) does not appear on this processor.
* Up to 2 diagonals on each side `solve_banded` is 1.1 to 1.4 times faster than `dgbsv`. From 5 on `dgbsv` wins, and by
  3.5 times at 100, where it works by blocks. Compiled with `ABSLA_NATIVE` ABS stays ahead or equal up to about 10.
* `dgbsv` keeps its factors for other right-hand sides; `solve_banded` does not. `solve_banded` accepts matrices of any shape and
  redundant equations, and tells whether they are compatible.
* Full rows and columns at the end, matrices full below the diagonal, least squares and minimum norm, and the tables of Abaffy (1991): `docs/BANDED.md`.
* Compared with `solve_sparse_lx` (0.86 s for a tridiagonal matrix of order 8000) the time is now proportional to n.

## Craig's method: textbook vs ABS optimally stable form (`examples/benchmark_craig.cpp`)

`craig()` (CGNE, optionally with full re-orthogonalisation) and `abs_craig()` (optimally stable
subclass, t = r, with the Abaffian H and its m x m companion T both stored as low-rank lists) in
`krylov.hpp`; `test_craig` checks that ABS-Craig equals the dense optimally stable engine and the
textbook Craig iterate by iterate (differences 1e-16). Consistent 200 x 400 systems, tolerance 1e-10:

| cond(A) | Craig | Craig + full reorth. | ABS-Craig | ABS-Craig restart 20 |
|---|---|---|---|---|
| 1e1 | 101 it, 0.007 s | 93 it, 0.008 s | 93 it, 0.014 s | 126 it |
| 1e2 | 614 it, 0.044 s | 165 it, 0.014 s | 165 it, 0.032 s | not converged |
| 1e3 | 3030 it, 0.21 s | 184 it, 0.016 s | 184 it, 0.031 s | not converged |
| 1e4 | not converged (error 1e-2) | 190 it, 0.020 s | 190 it, 0.038 s | not converged |

Same picture as ABS-CG: the Abaffian gives termination in at most m steps where the short
recurrence fails (cond 1e4), but textbook Craig with explicit re-orthogonalisation achieves the same
with 6x less memory and half the time. Restarting destroys the advantage.

From 2.3.0 the C interface runs ABS-Craig with adaptive reprojection, which makes it reliable on ill-conditioned systems too: 350 of 360
solved, 221 before (`docs/REPROJECTION.md`). In C++ it is an option, `reproject_kappa = 2`.

## Large sparse KKT / QP with few constraints (`kkt_sparse.hpp`, `examples/benchmark_kkt_sparse.cpp`)

`solve_kkt_projected_cg`: Huang on the k constraints (one orthonormal vector each, `StreamingHuang`)
gives the projector H = I - Q Q^T onto Null(C); conjugate gradients run on G inside the feasible set
without ever forming a null-space basis or factoring G completely (projected CG). The iterations are few if H_1 is not I but M^-1, with
M = L L^T an incomplete Cholesky factorization of G (`incomplete_cholesky.hpp`): the ABS form of a constraint preconditioner. It is the
default; `test_kkt_sparse` checks the results against the dense ABS null-space solver.

G = 2D Poisson, C = k random sparse rows, tolerance 1e-10, one thread:

| n, k | H_1 = I | H_1 = M^-1 | Eigen SparseLU on KKT | UMFPACK on KKT |
|---|---|---|---|---|
| 10,000, 10 | 375 iter., 0.051 s, 0.16 M | 24 iter., 0.015 s, 0.32 M | 0.045 s, 0.75 M | 0.027 s, 0.42 M |
| 10,000, 100 | 233 iter., 0.26 s, 1.1 M | 18 iter., 0.12 s, 1.2 M | 0.12 s, 1.5 M | 0.039 s, 0.60 M |
| 10,000, 500 | 113 iter., 2.8 s, 5.1 M | 13 iter., 2.7 s, 5.2 M | 2.9 s, 8.6 M | 0.38 s, 4.0 M |
| 40,000, 10 | 739 iter., 0.56 s, 0.64 M | 39 iter., 0.094 s, 1.3 M | 0.38 s, 3.9 M | 0.16 s, 2.0 M |
| 40,000, 100 | 470 iter., 2.3 s, 4.2 M | 27 iter., 0.72 s, 4.9 M | 0.72 s, 5.8 M | 0.22 s, 2.6 M |
| 160,000, 10 | 1493 iter., 6.2 s, 2.6 M | 72 iter., 0.85 s, 5.1 M | 1.8 s, 20 M | 0.72 s, 10 M |

Symmetric positive definite matrices of the SuiteSparse collection, 10 constraints:

| matrix | n | H_1 = I | H_1 = M^-1 | UMFPACK on KKT |
|---|---|---|---|---|
| Kuu | 7,102 | 677 iter., 0.21 s | 40 iter., 0.055 s, 0.53 M | 0.057 s, 1.0 M |
| bcsstk16 | 4,884 | 495 iter., 0.17 s | 26 iter., 0.047 s, 0.42 M | 0.14 s, 2.4 M |
| bcsstk18 | 11,948 | fails | 106 iter., 0.12 s, 0.44 M | 0.13 s, 1.4 M |
| ex15 | 6,867 | fails | 3980 iter., 1.6 s, 0.28 M | 0.039 s, 0.56 M |
| fv3 | 9,801 | 234 iter., 0.049 s | 20 iter., 0.017 s, 0.35 M | 0.058 s, 0.95 M |
| Dubcova1 | 16,129 | 178 iter., 0.076 s | 46 iter., 0.072 s, 0.68 M | 0.10 s, 1.5 M |
| minsurfo | 40,806 | 95 iter., 0.081 s | 8 iter., 0.043 s, 1.3 M | 0.14 s, 2.1 M |
| gyro_m | 17,361 | 8220 iter., 4.7 s | 320 iter., 0.47 s, 0.80 M | 0.14 s, 1.3 M |
| msc10848 | 10,848 | fails | 472 iter., 1.9 s, 1.5 M | 0.39 s, 4.8 M |
| thermomech_TC | 102,158 | 83 iter., 0.31 s | 10 iter., 0.31 s, 3.3 M | 0.71 s, 7.5 M |
| apache1 | 80,800 | 2998 iter., 5.4 s | 120 iter., 0.75 s, 2.7 M | 2.1 s, 26 M |
| qa8fm | 66,127 | 87 iter., 0.34 s | 4 iter., 0.26 s, 3.4 M | 8.9 s, 87 M |

(M = millions of numbers beyond G and C: Huang vectors and incomplete factor for ABS, non-zeros of L+U for the LU codes.
"fails" = not converged after n iterations.)
Reading: with few constraints the preconditioned method is as fast as UMFPACK or faster on 9 of these 12 matrices, and takes from 2 to 25 times
less memory. UMFPACK wins on the very ill-conditioned ones (ex15, gyro_m, msc10848), where the incomplete factorization needs a
shift, and with 100 constraints or more, because Huang's method costs k^2 n operations. It is also more accurate: the residual of the
iterative method is the tolerance asked for, that of the LU codes is close to the machine precision.

## Next steps

The open work is tracked in the [GitHub issues](https://github.com/spedygiorgio/abs-numerical-methods-core/issues); each says
whether it can be done with the material available or what is missing. The main ones:

- GPU versions of the blocked implicit LX and of block Huang ([#41](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/41)): needs a machine with a GPU.
- Generalised symmetric and pseudosymmetric ABS algorithms ([#54](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/54)): defined in works we do not have (`papers/WISHLIST.md`).
- Nonlinear ABS: truncated methods and the published ordering rule ([#61](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/61)).
- The original Fortran codes as a regression reference ([#58](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/58)): needs the permission of the authors.
- Python and R: more ready-made Python packages
  ([Python #7](https://github.com/spedygiorgio/abs-numerical-methods-python/issues/7)), CRAN
  ([R #4](https://github.com/spedygiorgio/abs-numerical-methods-rstat/issues/4)).

The comparisons with other software, made and still to make, are in section 5 of `papers/WISHLIST.md`.

Without an issue yet: preconditioned ABS forms of the iterative methods (H_1 = M^-1) other than the one for sparse quadratic
programming ([#52](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/52)), a sparse version of nonlinear least squares and constraints for it (`docs/NONLINEAR_LEAST_SQUARES.md`),
the remaining tables of the papers (IR50, IR500, the KKT tables of math/0105076, tables 3, 4, 6 and 7 of Abspack1).

## Licence

Apache License 2.0, see `LICENSE`. If you redistribute the library or a work based on it, keep the
attribution in `NOTICE`. The licence covers the code and documents of this repository, not the papers
they cite; the site typeface has its own licence (`site/fonts/OFL.txt`).

If you use the library in published work, please cite it: DOI [10.5281/zenodo.25554865](https://doi.org/10.5281/zenodo.25554865),
which always leads to the latest version (2.3.0 alone is [10.5281/zenodo.25666756](https://doi.org/10.5281/zenodo.25666756)).
The full reference is in `CITATION.cff`. What each version contains is in
`CHANGELOG.md`.
