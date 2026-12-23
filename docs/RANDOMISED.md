# Randomised ABS methods: from Kaczmarz to finite termination

Code: `cpp/include/absla/randomised.hpp` (`solve_randomised`). Tests: `test_randomised`. Benchmark: `benchmark_randomised`, output in
`docs/results/benchmark_randomised.txt`.

The scaled ABS class solves at each step a combination v^T A x = v^T b of the equations. The vectors v are free. Here they are
random, or built from a random sample of the rows, and the method remembers the last K directions (`memory`). K = 1 is randomised Kaczmarz and
its variants; with K at least the rank of A the method ends in a finite number of steps for any choice of v.

The question (issue #51): does some choice of v need less work than LSQR and randomised Kaczmarz?

## In short

- **Against randomised Kaczmarz, yes.** On ill-conditioned problems it fails or is slow, and memory repairs it: on a dense 5000 x 100
  matrix of condition 100 the products with A go from 400 passes to 31 (10 directions), 12 (50) and 4 (all).
- **Against LSQR, only if A has many more rows than columns.** On the 5000 x 100 problems the best variant takes 2.7 ms against 9.1 when A is
  well conditioned, and 3.2 against 209 when the condition number is 100.
- **This gain needs a comment.** A compatible system with many more equations than unknowns is solved by any n independent
  equations, and with full memory this is what the method does. A direct method on a random sample of rows would do the same. The
  randomised ABS form adds that the sample need not be chosen first, and that the steps can stop earlier.
- **On sparse matrices, and when m is close to n, LSQR wins.** The directions are full even if A is sparse. On `well1850` and `illc1850` the
  products with A become 5 and 22 times fewer, but the time is 32 and 7 times longer.
- **The best v is the residual on a random sample of rows.** A random combination of rows is the worst choice on all the problems.

So memory reduces the *accesses to A*, always, and the *time* only if A is dense and tall. If reading A is the expensive part (rows on
disk or computed when needed) the first count is the one that matters.

## Relation with recent papers

Two recent preprints propose methods that belong to the class. Neither cites the ABS methods, and neither shows a comparison with LSQR.

- Xiao, Li and Needell, *RPLSS: a randomized projected linear systems solver* ([2607.06917](https://arxiv.org/abs/2607.06917), 2026). Their
  RPLSS-GK is `Sketch::ResidualBlock` with full memory and `scale_rows = false`. Its finite termination is the one of the scaled ABS class.
- Sun, Han and Xie, *Connecting randomized iterative methods with Krylov subspaces* ([2505.20602](https://arxiv.org/abs/2505.20602),
  2025). They project on the last iterates and one sketched direction: `Sketch::ResidualBlock` with limited memory.

Both say that memory removes the slow convergence of randomised Kaczmarz, and our measures agree. On `n4c6-b7`, one of the matrices of the first paper, with a compatible
right-hand side LSQR needs 63 ms and the fastest of the randomised variants 559 ms, 109 ms if all the rows are used.

With all the rows in the sample the method is Craig's (the tests check that the iterates are equal), and two directions are as good
as all of them. A sample of the rows destroys this short recurrence: the memory must be paid.

## Results

Compatible systems, residual reduced to 1e-6, one thread, median of 5 seeds. *Passes* are multiplications with elements of A divided by the number of nonzeros
(one LSQR iteration: 2), stopping tests included. In brackets the time in ms. A dash: not reached in 1000 passes.

| | dense 5000 x 100 | the same, cond. 100 | dense 1000 x 300 | sparse 20000 x 500 | sparse 900 x 600 | Poisson, n = 400 |
|---|---|---|---|---|---|---|
| LSQR | 17 (9.1) | 467 (209) | 47 (13) | 17 (4.4) | 135 (1.2) | 445 (1.0) |
| randomised Kaczmarz | 3.2 (3.8) | 401 (800) | 38 (31) | 3.4 (4.8) | 512 (27) | - |
| one row, full memory | 2.1 (5.2) | 2.1 (6.1) | 3.0 (46) | 2.1 (182) | 4.4 (471) | 16 (511) |
| best of 50 rows, full memory | 3.0 (3.5) | 3.0 (3.2) | 18 (25) | 3.3 (90) | 39 (175) | 60 (44) |
| residual on 50 rows, K = 1 | 3.4 (2.8) | 780 (705) | 31 (13) | 3.5 (2.6) | 344 (14) | - |
| K = 10 | 3.3 (2.7) | 31 (30) | 24 (11) | 3.4 (3.8) | 168 (14) | - |
| K = 50 | 3.1 (2.7) | 12 (15) | 20 (10) | 3.3 (7.2) | 76 (18) | 722 (52) |
| full memory | 3.1 (2.7) | 3.9 (4.2) | 18 (10) | 3.1 (12) | 49 (63) | 112 (49) |

SuiteSparse matrices, residual on m/10 rows (`ash958`, m = 958, gives nothing new and is only in the results file):

| | well1850 | illc1850 | n4c6-b7 (163215 x 104115) |
|---|---|---|---|
| LSQR | 777 (9.1) | 3489 (50) | 19 (63) |
| K = 1 | - | - | 21 (559) |
| K = 10 | 870 (68) | - | 20 (787) |
| K = 50 | 466 (81) | - | 19 (1315) |
| full memory | 145 (293) | 158 (353) | not tried |

## Limits

- Only compatible systems. Otherwise the iterates stay at a distance from the least-squares solution, as with Kaczmarz, and the result says
  "not converged". The papers above have extended versions, not implemented here.
- The multiplications and the times are those of plain loops. With many directions a BLAS version would be faster, by a factor that does not change the
  conclusions on sparse matrices.
- One thread. Sampling rows of a sparse matrix jumps in memory: on `n4c6-b7` a pass costs far more than one of LSQR.
