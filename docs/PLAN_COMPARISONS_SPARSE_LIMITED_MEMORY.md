# Plan: comparisons with modern solvers, sparsity, limited memory

Status 2026-12-20. Follows phases 1-5 of `ROADMAP.md` (done: dense core, subclasses, least
squares, KKT, adaptive tolerance, blocked LX). Three work packages; each ends with code + tests +
a reproducible benchmark in `cpp/examples/` and a results table in the README.

The guiding question for every package: **where does ABS give something modern solvers do not**
(accuracy, memory, incremental updates, by-products), measured honestly against the best tool.

---------------------------------------------------------------------------------------------
## A. Comparisons with modern iterative solvers (CG, GMRES, LSQR, Craig) - DONE 2026-12-20 (README, "Iterative methods")

Why: Hestenes-Stiefel, GMRES and Craig are members of the ABS class (verified in
`test_subclasses`). The ABS forms carry the Abaffian H, i.e. full re-orthogonalisation "for free"
but with O(n^2) or O(nk) memory. The question is the price/benefit of that extra information.

A1. Reference implementations in `tests/testing.hpp` (or Eigen's `ConjugateGradient`,
    `BiCGSTAB`; GMRES and LSQR written by hand, ~60 lines each, textbook versions).
A2. Truncated / restarted ABS as iterative methods: stop after k steps, restart from x_k
    (ROADMAP §"truncated ABS"); option `max_steps` already exists in `solve_generic`.
A3. Test families: SPD (Poisson 2D, random with prescribed spectrum), nonsymmetric
    (convection-diffusion), least squares (random sparse, ill-conditioned), each at
    cond 1e2..1e10.
A4. Metrics: error and residual vs iteration count AND vs flops/time; loss of orthogonality
    (classic CG loses it, ABS-HS with H should not); memory.
A5. Expected outcome (hypothesis to verify): ABS forms converge in fewer iterations on
    ill-conditioned problems thanks to exact orthogonality, but cost more per iteration;
    break-even depends on k << n. Deliverable: `benchmark_iterative.cpp` + table.

Effort: ~1 day of work. Dependencies: none.

Outcome (2026-12-20, `krylov.hpp`, `benchmark_iterative.cpp`): hypothesis A5 CONFIRMED for
iterations (ABS-CG 205 vs CG 2051 iterations at cond 1e6 on the Strakos matrix; ABS-LSQR
converges where LSQR stalls) but CG with explicit full re-orthogonalisation reaches the same
iterations with half the memory and time; on well-behaved problems (Poisson) the Abaffian is pure
overhead (25-100x slower); ABS-GMRES = GMRES at 2x cost. Craig DONE later (abs_craig: H and its m x m
companion T both in limited memory): same pattern, ABS-Craig converges in <= m steps where Craig fails
(cond 1e4), but Craig with full re-orthogonalisation matches it at half the time.

---------------------------------------------------------------------------------------------
## B. Limited-memory representation (R3 in ROADMAP) - B1-B4 DONE 2026-12-20 (see README)

Why: today H is n x n (generic engine) or the compact block n x rank (LX). For m << n
(underdetermined systems, few constraints, active sets, KKT with many variables) storing H is
wasteful: after i steps  H_{i+1} = H_1 - S_i W_i^T  with only 2i vectors of length n
(CEJOR10 §6, "Gram-Schmidt form"). Memory O(n m) instead of O(n^2).

B1. Class `LimitedMemoryABS` in `limited_memory.hpp`: stores s_j and the normalised w_j^T H_j
    vectors; applies H q and H^T q in O(n i) without forming H. Same `Parameters` as
    `solve_generic` (any subclass), with reprojection.
B2. Tests: identical iterates to `solve_generic` for every subclass (Huang, LX, implicit QR,
    HS, GMRES), invariants (H A^T V = 0), memory counter.
B3. Benchmark: m = 10..1000 equations, n = 10^4..10^6 unknowns (only possible in this form):
    time and memory vs QR of A^T (LAPACK dgelqf) and vs the dense engine.
B4. Combine with `IncrementalLx` idea: streaming equations with O(n i) memory -> online
    min-norm solutions (Huang in limited memory form = streaming Gram-Schmidt).
B5. Restarted variant (keep the last k vectors only) -> bridge to iterative methods (A2).

Expected: decisive advantage in memory for m << n, which is exactly the KKT/active-set niche.
Effort: ~1 day. Dependencies: none (A2 reuses B5).

---------------------------------------------------------------------------------------------
## C. Sparsity - C1, C2, C4 (generated matrices), C5 DONE 2026-12-20 (README, "Sparsity"); C3 KKT DONE (kkt_sparse.hpp, projected CG with the Huang projector); SuiteSparse runs DONE 2026-12-23 (docs/MEASUREMENTS.md)

Why: real problems (optimisation, PDEs, networks) are sparse. ABS processes one equation at a
time, so it can read sparse rows directly; the risk is FILL-IN in H (the compact block C fills
like the LU factors do).

C1. Sparse matrix type (CSR rows) in `sparse.hpp`; row access only, since ABS needs rows.
C2. Sparse LX: keep C sparse (per-column lists) and measure fill-in; ordering of equations
    and pivot choice to limit fill-in (Markowitz-like rule applied to the s vector: among
    |s_k| >= u * max |s|, pick the column with fewest non-zeros). This is the natural ABS
    analogue of threshold pivoting in sparse LU.
C3. Structured cases where ABS is known to keep sparsity: banded and block-angular matrices
    (bands stay bands under implicit LU in natural order; to verify), KKT matrices with sparse
    constraints combined with B (limited memory).
C4. Test problems: SuiteSparse Matrix Collection (downloaded via its web site, small/medium
    sets, ~10 matrices), 2D Poisson, random sparse with prescribed density.
C5. Comparisons: Eigen `SparseLU`, `SparseQR`, and if installable SuiteSparse UMFPACK /
    SPQR / CHOLMOD (Ubuntu package `libsuitesparse-dev`). Metrics: fill-in (non-zeros of
    C vs of L+U), time, accuracy.

Expected: competitive only on banded/structured problems; on general sparse matrices modern
multifrontal codes (UMFPACK) will win clearly. The point is to know where the boundary is.

Outcome (2026-12-20, `sparse.hpp`, `sparse_lx.hpp`, `benchmark_sparse.cpp`): NOT competitive
even on banded matrices. The compact block C stays small for bands (peak w n), but the search
directions are dense (P = U^-1, nnz n^2/2), so the work is O(w n^2). With AMD ordering ABS is
8-14x faster than in natural order on 2D grids, still 20-140x slower than UMFPACK. Markowitz
threshold 0.1 can be unstable (growth 1e15 measured); default 0.5 with a growth monitor.
Update 2026-12-23: for bands `banded.hpp` never stores P, and is as fast as LAPACK on narrow bands (README, "Banded systems").
SuiteSparse download blocked from the build machine: the benchmark reads Matrix Market files.
Effort: 2-3 days (the most uncertain package). Dependencies: B for the KKT case.

---------------------------------------------------------------------------------------------
## Order and decision points

1. **B (limited memory)** first: smallest risk, biggest expected advantage, needed by C3 and A2.
2. **A (iterative comparisons)**: reuses B5; answers "is exact orthogonality worth it".
3. **C (sparsity)**: largest and most uncertain; start with C1-C2 and the fill-in measurement,
   decide after that whether to continue to C5.

Literature that would help: Abaffy-Spedicato 1989 book (block and
sparse chapters), any ABS paper on banded/sparse systems, Galántai on block ABS, Spedicato-Xia
on implicit LX fill-in.
