# Measurements: repeated timings and public matrices

December 2026, version 2.1.0. Until then the timings were "the best of three" and the matrices were random. This
document explains how timings are taken now and what real matrices give.

**Note:** all the measurements below are of 2.1.0. 2.2.0 made `dlstsq` and `dminnorm` faster (25% to 50% less time, see
`CHANGELOG.md`): the timings of those two functions and the conclusions that follow from them must be redone. The updated
table of timings on random matrices is in `docs/C_API.md`. The accuracy on public matrices was checked again with the code
of 2.2.0: the conclusions do not change.

## 1. How the timings are taken

The code is in `cpp/examples/benchmark_timing.hpp`.

- **Rounds.** The methods being compared run in turn, in random order. A slow moment of the machine thus hits all of them.
- **Median and quartiles**, not the best time.
- **Ratio within the same round**, with a 95% confidence interval that makes no assumption on the distribution of the
  times.
- **Several processes.** Two runs of the program differ more than the rounds of a single one, because the memory is laid
  out differently. The interval given below is therefore the one across processes.
- **Copying the data does not count.** LAPACK overwrites the matrix: the time to copy it is excluded, in LAPACK's favour.
- The library and LAPACK use the same copy of OpenBLAS.

## 2. Random matrices

Ratio of the time of the library to that of LAPACK: median of the processes (minimum and maximum across processes). 5
processes of 11 rounds, 3 of 7 for n = 3000. Least squares have 2n equations. Virtual machine with 4 Xeon cores at
2.1 GHz, OpenBLAS 0.3.26.

| n | threads | `dsolve` / `dgesv` | `dminnorm` / `dgesv` | `dlstsq` / `dgels` |
|---|---|---|---|---|
| 500 | 1 | 1.21 (1.20-1.71) | 5.64 (5.46-6.60) | 2.13 (2.03-2.34) |
| 500 | 4 | 1.29 (1.23-1.49) | 3.88 (3.44-4.26) | 1.63 (1.50-1.73) |
| 1000 | 1 | 1.43 (1.37-1.48) | 6.24 (5.98-6.85) | 2.36 (2.28-2.39) |
| 1000 | 4 | 1.13 (1.11-1.19) | 3.45 (3.18-3.83) | 2.19 (2.14-2.36) |
| 2000 | 1 | 1.44 (1.37-1.48) | 6.77 (6.49-7.58) | 2.47 (2.44-2.48) |
| 2000 | 4 | 0.89 (0.81-0.91) | 2.92 (2.74-3.34) | 2.48 (2.43-2.61) |
| 3000 | 1 | 1.46 (1.45-1.48) | 8.03 (8.03-8.39) | 2.46 (2.43-2.47) |
| 3000 | 4 | 0.79 (0.77-0.87) | 2.83 (2.74-2.86) | 2.53 (2.52-2.54) |

- **Least squares** stay about 2.5 times slower than `dgels` for n >= 2000: this is the largest margin to recover.
- **With 4 threads `dsolve` beats `dgesv`** for n >= 2000, but it is not to its credit: here `dgesv` gains nothing from
  the extra threads (n = 3000: 0.40 s with one, 0.46 s with four).

## 3. Public matrices

`scripts/get_matrices.py` downloads from the SuiteSparse Matrix Collection **all** the real Harwell-Boeing matrices with at
most 2500 rows and columns: there are 151. The rule avoids choosing the matrices after seeing the results. They are sparse,
but here they are treated as dense.

The rank has no single right answer. The terms of comparison are the singular values of A and those of A with the rows
divided by their norm. If the two ranks differ, the rank depends on the units in which the equations are written.

### Accuracy

126 matrices are square and of full rank after normalising the rows. Worst error over three systems with a known solution:

| Method | Worst backward error | Median error | Error > 1e-3 | Rank < n |
|---|---|---|---|---|
| `dsolve` | 7.5e-14 | 1.9e-13 | 1 | 1 |
| `dsolve 1e-14` | 1.6e-16 | 1.9e-13 | 0 | 0 |
| `dminnorm` | 3.7e-14 | 5.3e-13 | 2 | 2 |
| `dminnorm 1e-14` | 1.9e-16 | 5.3e-13 | 0 | 0 |
| `dlstsq` | 2.6e-16 | 2.8e-12 | 3 | 3 |
| `dlstsq 1e-14` | 2.6e-16 | 2.8e-12 | 1 | 1 |
| `dgesv` | 7.9e-17 | 8.8e-13 | 1 |  |
| `dgesvx` | 2.2e-17 | 1.4e-13 | 0 |  |
| `dgelsd` | 6.1e-15 | 2.8e-11 | 9 | 9 |

- **Against `dgesv`** the implicit LX is at least 10 times more accurate on 33 matrices out of 126, and at least 100 times
  on 13. The reason is the scale of the rows: `dgesv` chooses the pivot by comparing different equations, the implicit LX
  within a single equation. Multiplying an equation by a constant does not change its pivots. Extreme case `mcca`: error
  3e-16 against 1e-7.
- **Against `dgesvx`**, which rescales the matrix and refines the solution, the accuracy is the same: with `dep_tol = 1e-14`
  the ratio of the errors is between 0.1 and 10 on all 126. The advantage is thus over LAPACK's simple method, not over the
  LU factorization itself.
- **The default threshold costs one matrix out of 126.** For `fs_183_3` (condition number 6e12) `dsolve` finds rank 182
  instead of 183 and solves a nearby system. The returned rank reveals it, and with `dep_tol = 1e-14` the result is right.
  For `dminnorm` there are two such matrices, for `dlstsq` three.
- **`dlstsq` looks at the columns**, so it is sensitive to their scale: on a square system `dsolve` is preferable.

Matrices on which the ranks do not agree:

| Matrix | m x n | SVD | SVD, rows of norm 1 | cond., rows of norm 1 | `dsolve` | `dminnorm` | `dlstsq` | `dsolve` 1e-14 |
|---|---|---|---|---|---|---|---|---|
| fs_183_1 | 183 x 183 | 183 | 183 | 4e+12 | 183 | 182 | 183 | 183 |
| fs_183_3 | 183 x 183 | 182 | 183 | 6e+12 | 182 | 182 | 183 | 183 |
| fs_760_2 | 760 x 760 | 395 | 754 | 4e+13 | 748 | 748 | 760 | 760 |
| fs_760_3 | 760 x 760 | 378 | 731 | 2e+16 | 731 | 730 | 760 | 760 |
| gre_216b | 216 x 216 | 215 | 215 | 3e+13 | 216 | 216 | 212 | 216 |
| lns_131 | 131 x 131 | 125 | 131 | 9e+05 | 131 | 131 | 131 | 131 |
| lns_511 | 511 x 511 | 467 | 511 | 8e+05 | 511 | 511 | 510 | 511 |
| lnsp_131 | 131 x 131 | 125 | 131 | 9e+05 | 131 | 131 | 131 | 131 |
| lnsp_511 | 511 x 511 | 467 | 511 | 8e+05 | 511 | 511 | 510 | 511 |
| mahindas | 1258 x 1258 | 1257 | 1258 | 6e+06 | 1258 | 1258 | 1258 | 1258 |
| mcca | 180 x 180 | 142 | 180 | 3e+01 | 180 | 180 | 180 | 180 |
| mcfe | 765 x 765 | 758 | 765 | 4e+01 | 765 | 765 | 765 | 765 |
| nnc1374 | 1374 x 1374 | 1308 | 1308 | 3e+14 | 1309 | 1308 | 1374 | 1374 |
| nnc261 | 261 x 261 | 260 | 260 | 2e+14 | 260 | 260 | 261 | 261 |
| plat1919 | 1919 x 1919 | 1916 | 1916 | 3e+16 | 1918 | 1918 | 1918 | 1918 |
| west0156 | 156 x 156 | 154 | 156 | 2e+08 | 156 | 156 | 155 | 156 |

`plat1919`, `nnc1374`, `nnc261`, `gre_216b`, `fs_760_2` and `fs_760_3` are singular to machine precision or nearly so: no
answer is certain. For `mcca`, `mcfe`, `lns_*`, `lnsp_*`, `west0156` and `mahindas`, on the other hand, the singular values
of A are misleading: they are only badly scaled, and `dsolve` finds full rank.

### Timings

3 processes of 7 rounds, one thread. On the 77 square matrices with n >= 500 the ratio `dsolve` / `dgesv` has median 1.60
and ranges from 1.29 to 3.44. On the four least-squares matrices (`illc*`, `well*`) `dlstsq` / `dgels` ranges from 1.89 to
2.49.

The high values are the cost of the rule that makes doubtful equations wait (`docs/ROBUSTNESS.md`, section 2). It does not
show on random matrices, but it does on some of these, because many equations are examined again several times. Ratio to
`dgesv` with and without the rule, a single run of 7 rounds:

| matrix | n | with | without |
|---|---|---|---|
| nnc1374 | 1374 | 3.28 | 1.56 |
| fs_760_3 | 760 | 3.07 | 1.43 |
| plat1919 | 1919 | 2.53 | 1.56 |
| nos7 | 729 | 1.29 | 1.41 |

The rule stays: without it, the rank of random matrices is sometimes wrong. But the intermediate thresholds can probably be
reduced.

### As sparse matrices

`benchmark_sparse` on the 42 of these matrices with n >= 800, full rank and not diagonal. Median of 3 runs. For the sparse
implicit LX the fastest of the three pivots tried counts, chosen after seeing the times: so the comparison favours it.

- It is 1.5 to 78 times slower than UMFPACK, 13 in the median. The generated matrices of the "Sparsity" section of the
  README gave 20 to 140.
- It is almost always faster than the dense implicit LX: 5 times in the median, up to 91.
- All the relative residuals are below 2e-7; those of UMFPACK are usually 2-10 times smaller.

The verdict does not change: for a sparse matrix a sparse LU solver is preferable.

## 4. Repeating the measurements

```
cmake -S cpp -B build -DABSPACK_BLAS=ON && cmake --build build --target benchmark_abspack benchmark_matrices
export OPENBLAS_NUM_THREADS=1
build/benchmark_abspack --csv run1.csv                       # several times, a new file each time
python scripts/benchmark_summary.py time run*.csv

python scripts/get_matrices.py matrices                      # 20 MB; the matrices do not go in the repository
build/benchmark_matrices --accuracy accuracy.csv matrices/*.mtx
python scripts/benchmark_summary.py accuracy accuracy.csv
build/benchmark_matrices --time time1.csv --rounds 7 matrices/*.mtx
```

Timings should be taken with the machine idle. The data of these tables are in `docs/results/`:
`harwell_boeing_accuracy.csv`, `harwell_boeing_time.md`, `harwell_boeing_sparse.txt` and `random_time.md`.
