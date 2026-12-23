# Truncated ABS methods: from Kaczmarz to Huang

Code: `cpp/include/absla/truncated.hpp` (`solve_truncated`). Tests: `test_truncated`. Benchmark: `benchmark_truncated`, output in
`docs/results/benchmark_truncated.txt`.

An ABS method solves the system in one pass because each search direction uses all the previous ones. If only the last ones are kept,
the memory is limited, the method becomes iterative, and the equations are used in turn, one *sweep* after the other. The algorithm is
ABS(m) of Spedicato, Xia, Bodon and Del Popolo ([math/0105074](https://arxiv.org/abs/math/0105074), section 6).

## In short

- With one direction the methods are the classical ones, to rounding error: implicit LU gives Gauss-Seidel, Huang gives Kaczmarz, implicit
  QR gives De la Garza (largest difference in the tests 5e-16). With n directions they are the direct methods.
- **In between, memory rarely pays.** It reduces the sweeps, but each sweep costs much more, because the directions fill up. On our sparse
  problems the fastest choice was one or a few directions, or enough of them to have a direct method.
- **On banded matrices there is a threshold.** With slightly more directions than the bandwidth one sweep is enough: for a half
  bandwidth of 16, 20 directions for implicit LU and 40 for the others.
- CG, GMRES and LSQR are better than all of them on all the problems tried, by a factor of 2 or more in time.

## Two points on the paper

1. **Which m gives the classical methods.** The paper says m = 1. In the algorithm as printed the loop starts from t = max(1, k-m), so with
   m = 1 it still uses the previous direction, and the classical methods would need m = 0. `TruncatedOptions::memory` counts
   the present direction too, so that 1 is the classical case.
2. **Two forms of Huang.** With all the directions, the scaling vectors v_k = e_k and v_k = A^-T p_k give the same method. With some of them they do not.
   The first form keeps the last equations exactly satisfied, but it can diverge: on the 144 x 144 Poisson matrix it does with 16 directions.
   The second is the choice of the paper's convergence theorem (formula 31 with Y = I): the distance from the solution never
   increases. The inverse is never needed, and a step takes up to about twice the multiplications. `Huang` is the second form, `HuangUnscaled` the first.

## Results

Sweeps to reduce the residual to 1e-6, and in brackets the time in ms, one thread. A dash means more than 20,000 sweeps or 300 million
multiplications.

| Poisson 2D, n = 256, half bandwidth 16 | 1 | 2 | 5 | 16 | 20 | 40 |
|---|---|---|---|---|---|---|
| implicit LU | 205 (2.8) | 105 (5.6) | 105 (6.3) | 105 (7.4) | 1 (1.2) | 1 (1.2) |
| Huang | 14726 (646) | - | - | - | 148 (378) | 1 (2.3) |
| Huang, restart | 14726 (658) | 9161 (447) | 6388 (421) | 4534 (646) | - | - |
| implicit QR | 5251 (281) | - | - | - | 93 (452) | 1 (3.7) |
| implicit QR, restart | 5251 (291) | 3603 (251) | 828 (83) | 1628 (315) | 1742 (403) | - |

For comparison: CG 42 iterations (0.1 ms), LSQR 141 (0.5 ms).

| random dense, 60 x 120 | 1 | 2 | 5 | 20 | 40 | 100 |
|---|---|---|---|---|---|---|
| Huang | 48 (3.2) | 44 (3.6) | 41 (4.9) | 24 (7.7) | 2 (1.1) | 1 (0.5) |
| implicit QR | 28 (2.9) | 28 (6.1) | 21 (6.8) | 14 (10.9) | 4 (5.4) | 1 (1.4) |

LSQR: 27 iterations (0.2 ms).

- **Restart or truncation?** Truncation needs fewer sweeps for the same memory. On sparse matrices restart is often faster, because its
  directions come from at most K equations and stay sparse; with truncation each one contains, through the others, all the past.
- More memory is not always better, even in sweeps: implicit QR with restart needs 828 sweeps with 5 directions and 2059 with 10. We have not studied why.

## Not done

- The exact conditions of the convergence theorems (Li 1996; Spedicato and Li 2000): we do not have those papers. For implicit LU with more than one
  direction we know no proof.
- The comparison of nonlinear Huang with the nonlinear Kaczmarz methods.
- Blocks of equations chosen by their sparsity or by their size instead of the last ones.
