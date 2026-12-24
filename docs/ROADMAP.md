# Roadmap: a complete, modern implementation of the ABS class

Goal: one general engine for the **scaled ABS (Egerváry-ABS) class** in which every known
algorithm is just a choice of parameters, plus fast specialised paths for the important
members, validated against the theory and the published experiments, and later compared
with modern solvers (LAPACK, Eigen, SuiteSparse, Krylov solvers).

References in brackets point to `papers/LITERATURE.md`.

## 1. What the literature says the class is

Scaled ABS class [ABS84, AS90, CEJOR10 §3]. Data: `A` (m x n), `b`. Parameters:
`H_1` (n x n nonsingular), `v_i` (in R^m, independent), `z_i`, `w_i` (in R^n).

```
(B) r_i = A x_i - b,  s_i = H_i A^T v_i,  tau_i = v_i^T r_i
    s_i = 0 and tau_i = 0  -> equation redundant, skip
    s_i = 0 and tau_i != 0 -> incompatible, stop
(C) p_i = H_i^T z_i                     (z_i^T s_i != 0)
    x_{i+1} = x_i - tau_i / (p_i^T A^T v_i) p_i
    H_{i+1} = H_i - s_i w_i^T H_i / (w_i^T s_i)   (w_i^T s_i != 0)
```

Properties that must hold for *every* parameter choice (and become property tests)
[ABS84 Thm 1-4, CEJOR10 §3.1]:

- `H_i A_j^T = 0` for j < i (in the scaled class: `H_{i+1} A^T V_i = 0`), rank(H_i) = n - (i-1)
- `H_i H_1^{-1} H_i = H_i` (generalised projector)
- `x_{i+1}` solves the first i scaled equations `V_i^T A x = V_i^T b`
- general solution `x = x_{m+1} + H_{m+1}^T q`; rows of `H_{m+1}` span Null(A) (null-space method)
- implicit factorisation `V^T A P = L` lower triangular; `A^{-1} = P L^{-1} V^T` when m = n
- well defined iff `Q = V^T A H_1^T W` is strongly nonsingular

## 2. Architecture

Separate three independent choices:

1. **Parameter policy** (which algorithm): `H_1`, `v_i`, `z_i`, `w_i`, given the state.
   Done: `absla::Parameters` with callbacks (`solve_generic`). Add a compile-time policy
   version (templates) so that named methods are as fast as hand-written code.
2. **Representation of the Egervarian H_i** (how it is stored and updated):
   - R1 dense n x n (done, reference implementation)
   - R2 implicit LU/LX compact form: only the `K_i` block, n^2/4 storage, n^3/3 flops
     [JCAM00 §3, CEJOR10 §9-10]
   - R3 limited memory / Gram-Schmidt form `H_{i+1} = H_1 - S_i U_i^T` with 2i vectors,
     best for m << n (underdetermined, constrained optimisation) [CEJOR10 §6]
   - R4 n-i vector (Sloboda) form, best for m = n [CEJOR10 §6]
   - R5 block ABS (several equations per step) [Galántai, in AS89] — blocked LX and block modified Huang (`block_huang.hpp`) done
3. **Numerical options**: tolerances for the zero tests in step (B) (the papers use
   `||s_i|| <= eps ||A^T v_i||`, eps ~ 1e-6 single, machine-eps order double [MP93 §6]),
   reprojection `Hq -> H(Hq)` valid when `H_1 = I` [JCAM00 §4, CEJOR10 §5], ABS iterative
   refinement with stored `p_i, v_i` [CEJOR10 §5], row selection / pivoting rules.

Outputs: solution, numerical rank, redundant equations, incompatibility flag, null-space
basis, implicit factors `P`, `L`, and diagnostics (growth factor `||A^T v_i|| / ||H_i A^T v_i||`).

## 3. Algorithms to implement (by subclass)

| Subclass | Choice | Algorithms | Status |
|---|---|---|---|
| basic (V = I) | z = w = e_i | implicit LU (Gaussian elimination) | done: dense (`classic.hpp`), compact R2 (`implicit_lx.hpp`), sparse (`sparse_lx.hpp`) |
| basic | z = w = e_k, k = argmax abs((H_i a_i)_k) | **implicit LX** (no pivoting needed, claimed most efficient) | done: dense, compact R2, blocked + OpenMP (`blocked_lx.hpp`), incremental (`incremental.hpp`) |
| basic | z = w = a_i | Huang / implicit Gram-Schmidt, modified Huang (reprojection) | done: dense, limited memory / streaming (`limited_memory.hpp`), block (`block_huang.hpp`) |
| basic | z = a_i, symmetric/pseudosymmetric w | symmetric and pseudosymmetric algorithms [ABS84 §4] | to do ([#54](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/54)) |
| basic | H_1 = G^-1, z = w = a_i | weighted Huang (min G-norm solution), Xia's algorithm = Goldfarb-Idnani | done: `xia.hpp` (rows added and removed, BFGS update of G), QP in `quadratic_programming.hpp` [NATO94 §4.2, §8] |
| conjugate direction (v = p) | z = w = e_i | ABS Cholesky | done |
| conjugate direction | Krylov z | ABS Hestenes-Stiefel, Lanczos | done: ABS-CG = Hestenes-Stiefel (`krylov.hpp`, `subclasses.hpp`); Lanczos form not separate |
| orthogonally scaled (v = A p) | z = w = e_i | implicit QR (least squares for m > n) | done; compact form with reprojection of search and scaling vectors in `implicit_qr.hpp` (`docs/IMPLICIT_QR_BLOCK_HUANG.md`) |
| orthogonally scaled | Krylov z | ABS GMRES, conjugate residual | done: ABS-GMRES and ABS-LSQR (`krylov.hpp`) |
| optimally stable (v = A^-T p) | z = A^T t | Huang, ABS Craig, Gram-Schmidt | done (`subclasses.hpp`, Craig in `krylov.hpp`) |
| variational (Bodon) | V = A^-T Y P | unifies the three subclasses: x_{i+1} minimises the Y-norm error [CEJOR10 §4] | test only |

Least squares [MP93 Alg. 1-6, Comp89]: extended system `Ax = y, A^T y = A^T b` with
modified Huang (Alg. 1); Stewart-modified Huang (2); Stewart-implicit Gauss-Cholesky (3);
implicit QR (4); modified Huang explicit factorisation (5, pseudocode in the appendix);
QR factorisation via implicit QR (6); Moore-Penrose pseudoinverse [Comp89].  All done in
`least_squares.hpp`; Alg. 6 replays the ABS steps instead of using the orthogonality of the
scaling vectors (the MP93 formula fails from cond 1e8 on).  Normal equations of the second kind
`A A^T x = b` in `normal_equations.hpp`.

KT / KKT systems [JCAM00 §7]: four ABS classes (A1/A2 x B1/B2) built on the null space of
the constraints; reuse of `H_{m+1}` when only G changes (interior point methods).  Done: dense
null-space solver (`kkt.hpp`), large sparse KKT / QP with a limited-memory Huang projector
(`kkt_sparse.hpp`), interior point method for LP (`linear_programming.hpp`).

Later extensions:
- truncated / restarted ABS -> iterative methods (Kaczmarz, Gauss-Seidel, Krylov) [CEJOR10 §6]
  (Krylov forms done in `krylov.hpp`, also in operator form; Kaczmarz, Gauss-Seidel and De la Garza done in `truncated.hpp`,
  `docs/TRUNCATED.md`; randomised forms in `randomised.hpp`, `docs/RANDOMISED.md`)
- rank-one revised systems: update of the general solution after a rank-one change [AM04]: done
  (`rank_one.hpp`, `IncrementalLx::rank_one_update`, `docs/RANK_ONE_UPDATE.md`)
- optimally conditioned scaling vectors [SY90]: DONE (`optimal_scaling.hpp`, `docs/OPTIMAL_SCALING.md`);
  every ABS method with H_1 = I has such a form with the same iterates, no gain for Huang and LX
- two equations per step (rank-two update) [AMP04, ASA17]: DONE (`two_step.hpp`, `docs/TWO_STEP.md`);
  it is a scaled ABS method with one-equation steps, same cost as implicit LX
- random right-hand side `A xi = eta` [HDX09]: DONE (`stochastic.hpp`, `docs/STOCHASTIC.md`), any covariance and a
  random starting point; a random matrix A is a different problem, not covered
- integer (Diophantine) ABS with Rosser's algorithm, exact arithmetic [NM01, GRM21, CEJOR10 §12]:
  DONE (`diophantine.hpp`, `interlocking.hpp`, `docs/INTEGER_ABS.md`); Smith form DONE (`smith.hpp`, `docs/SMITH_NORMAL_FORM.md`);
  integer inequalities and integer LP with m <= n [EMS01] DONE (`integer_inequalities.hpp`)
- linear inequalities: ABS-MPVT [MCM07] and explicit solution for m <= n [ESM04] done
  (`docs/LINEAR_INEQUALITIES.md`); Huang + Goldfarb-Idnani [Zhang95]: `find_feasible_point`, done
- nonlinear ABS class (Brown-Brent, Gay-Brown as members) [NM87]; ABS for nonlinear
  optimisation [NATO94 ch. 11]
- damping, order of the equations, discretized methods N4-N6: DONE (`nonlinear_robust.hpp`,
  `nonlinear_difference.hpp`, `docs/NONLINEAR_ROBUST.md`); the same safeguards for quasi-Newton:
  DONE (`nonlinear_quasi_newton.hpp`)
- nonlinear least squares with the orthogonally scaled subclass [NATO94 ch. 11 §6]: done
  (`nonlinear_least_squares.hpp`, `docs/NONLINEAR_LEAST_SQUARES.md`), rebuilt from the definition and then
  confirmed by Spedicato-Huang 1992 [SH92]; Huang 1992 is not available
- feasible-direction methods (implicit LU = Wolfe reduced gradient, Huang = Rosen, Xia =
  Goldfarb-Idnani) with row deletion for active sets: done (`feasible_direction.hpp`,
  `docs/XIA_FEASIBLE_DIRECTIONS.md`); simplex via implicit LX: done
  (`simplex_lx.hpp`, `docs/SIMPLEX_LX.md`); quasi-Newton general solutions
  with sparsity and symmetry [SZ93, NATO94 §7-9, JCAM00 §5-9, CEJOR10 §13-15]: done (`sparse_secant.hpp`, `docs/SPARSE_SECANT.md`)

## 4. Phases

1. **Core hardening** (DONE 2026-12-20): compact implicit LX/LU representation (R2) with the
   n^3/3 cost; reprojection as a generic option; ABS iterative refinement; null-space and
   factor outputs; property tests from section 1 run on every algorithm.
2. **All named subclasses** (DONE: `cpp/tests/test_subclasses.cpp`) of section 3 with their theoretical properties as tests
   (orthogonality, A-conjugacy, A^T A-conjugacy, monotone error in the right norm).
3. **Least squares and KT solvers** (DONE: `least_squares.hpp`, `kkt.hpp`, `examples/mp93_family_b.cpp`), reproducing the experiments of MP93, the low-rank
   table of CEJOR10 §11 and the ABSPACK reports on arXiv (`papers/README.md`).
4. **Modern benchmark** against LAPACK (gesv, gels, gelsy, gelss), Eigen and, for
   iterative variants, CG/GMRES/LSQR/Craig; accuracy on ill-conditioned and rank-deficient
   families (IDF1-3, IR50/IR500, Hilbert, Kahan, random with prescribed spectrum).
5. **Limited-memory (R3) and block (R5)** forms; performance work (BLAS-3 blocking). Blocked LX DONE; block modified Huang DONE (Bodon 1993 table repeated, `docs/IMPLICIT_QR_BLOCK_HUANG.md`); detailed plan for comparisons, sparsity and limited memory in `PLAN_COMPARISONS_SPARSE_LIMITED_MEMORY.md`.
6. **Extensions** (inequalities, Diophantine, nonlinear, optimisation).
7. **Packaging**: compiled library `abspack` with a stable C interface and CI on three systems
   DONE (`docs/C_API.md`); Python package on top of the C interface DONE (repository `abs-numerical-methods-python`, with `ctypes`);
   R package DONE (repository `abs-numerical-methods-rstat`); Rust package DONE (`rust/`, not yet on crates.io);
   next: contact with open-source projects depending on where
   ABS shows an advantage.

8. **Original Bergamo codes** (proposed 2026-12-23): refinement, minimum-norm least squares and
   comparison with the original Fortran; details and order in section 6.

## 5. Literature still missing (most useful first)

1. Abaffy, Spedicato (1989) *ABS Projection Algorithms*, Ellis Horwood: the nine subclasses,
   alternative formulations, block methods. Essential.
2. Bodon E. (1987) PhD dissertation, Univ. of Genoa, *Algoritmi ABS per minimi quadrati ed
   equazioni nonlineari*: contains the **list of the FORTRAN codes** of MP93. Less urgent now that
   later versions of the linear codes are available (section 6); still needed for the nonlinear ones.
3. Spedicato, Xia, Zhang (1997) *The implicit LX method of the ABS class*, OMS 8, 99-110.
4. ~~Broyden (1985)~~ found (local copy, BROY85).
5. Spedicato, Bodon (1992) *Numerical behaviour of the implicit QR algorithm in the ABS class
   for linear least squares*, Ricerca Operativa 22, 43-55. The report DMSIA 89/13 has the same title
   and would do as well: it should hold the experiments, while the code is in DMSIA 89/14 (found, BOD89).
6. ~~Galántai, Spedicato (2007)~~ found (GS07); still missing: Galántai (2003) *Projectors and
   projection methods* (book).
7. Abaffy, Spedicato (1988) *Orthogonally scaled and optimally stable algorithms in the scaled
   ABS class*, Report DMSIA 88/8, Bergamo.
8. Reports cited by DMSIA 10/2004 for its tables: 5/2001 (block implicit LU), 7/2002 (iterative refinement
   for least squares), 26/2001 (conjugate-type methods), and the undated Spedicato-Bodon preprints on
   refinement for linear systems and on block Huang, implicit LU and implicit QR. Reports 19/2000 and 20/2000
   have the same titles as the arXiv papers math/0105075 and math/0105076, so they are not needed.

## 6. The original Bergamo codes (2026-12-23)

The library of the University of Bergamo sent scans of five DMSIA reports with complete Fortran 77 listings
(keys in `papers/LITERATURE.md`). They are the codes behind the published ABSPACK tables. The scans and our
transcriptions are **not in this repository**: they need the permission of the authors and of the
University first. The library must stay an independent implementation, written from the formulas.

| Report | Contents | What was checked |
|---|---|---|
| BOD89 (89/14) | implicit QR code for full-rank least squares | transcribed, compiled, compared with `implicit_qr.hpp` |
| BOD00a (24/2000) | seven codes: Huang, implicit LU, implicit QR, least squares | all transcribed, compiled, compared with the library and LAPACK |
| BOD00b (25/2000) | three codes for KKT systems | all transcribed, compiled, compared with `kkt.hpp` |
| BOD02 (3/2002) | least squares with iterative refinement and minimum norm | read, not run |
| SB04 (10/2004) | *Abspack1*: the whole package, theory, tables, stopping rules, conjugate-type codes | read; the implicit LU code with refinement transcribed and run |

### What the comparison showed

- **Our implementations agree with the originals** on square systems, underdetermined systems and KKT systems:
  the median errors are of the same size for every condition number tried (up to 1e13).
- **Implicit QR**: the reprojected variant of the original gives the same errors as our default. The 1989 code is a
  different arrangement of the same method and is 3-6 times more accurate than ours at cond 1e12 (60 x 20,
  15 matrices), level with Householder QR.
- **Refinement was the main thing we lacked** (now added, see below). The original factorises in single precision and computes only the
  residual in double precision. With integer data (n = 50, 200, 500) the error goes from 3e-6...1e-4 to
  3e-15 or less in 2-3 iterations. With real data and n = 100 it reaches single-precision accuracy (3e-8) up to
  cond 1e7 and fails at 1e8, as the theory of refinement predicts.
- **A weak point of ours** (now corrected): `least_squares_min_norm` used MP93 Algorithm 1, which loses accuracy like cond^2: error 5e-7
  at cond 1e6 and no correct digit at 1e10, where `implicit_qr_least_squares`, `absp_dlstsq` and LAPACK stay
  near 1e-7. This comes from the extended system, not from the tolerance.
- **The originals are not free of defects**, so they are a reference to compare with, not an oracle. In the
  transcriptions, two least-squares codes of 24/2000 and one KKT code of 25/2000 write past the declared size of
  a work array. The two least-squares codes also return a basic solution, not the minimum-norm one, when the rank
  is deficient. The implicit QR code misses the dependent columns with its relative tolerance.

### Work done after the comparison (2026-12-23)

Results and tables are in `docs/ITERATIVE_REFINEMENT.md`.

| # | Item | Status | Outcome |
|---|---|---|---|
| 1 | Mixed-precision iterative refinement for systems | done: `solve_refined` | error below 1e-15 up to cond 1e14; `float` factors suffice up to about 1e6 |
| 2 | Refinement for least squares and minimum norm, full rank | done: `least_squares_refined`, `absp_dlstsq_refined` | same; with deficient rank refinement does not apply |
| 3 | Minimum norm for deficient rank; stable `least_squares_min_norm` | done, also from implicit QR and implicit LX | level with `dgelsd`; implicit LX loses about one digit |
| 4 | 1989 form of implicit QR | done: option `gram_schmidt` | 2-8 times more accurate when the residual is small, no difference otherwise |
| 5 | CG and Craig with limited reorthogonalisation | done: `reorth_vectors`, `reorth_first` | keeping the first vectors beats keeping the last ones |
| 6 | KKT variants | done: `solve_kkt_one_sided`, `solve_kkt_huang` | no gain in accuracy; Huang is much worse when G is ill conditioned |
| 7 | Original Fortran as a regression reference | **waiting for permission** | until then the comparison stays outside the repository |

Not done: tables 3, 4, 6 and 7 of SB04 with their own data. The Harwell-Boeing matrices of tables 6 and 7 can now be downloaded
(`scripts/get_matrices.py`, `docs/MEASUREMENTS.md`), so tables 6 and 7 can be attempted. Item 7 is issue
[#58](https://github.com/spedygiorgio/abs-numerical-methods-core/issues/58).
