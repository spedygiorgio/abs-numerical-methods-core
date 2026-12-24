# ABS benchmark suite

139 linear algebra problems with a known answer, chosen for the situations in which the ABS methods are interesting:
ill-conditioned, underdetermined and rank-deficient systems, constraints that arrive one at a time, integer systems.
Sizes go from 1 x 5 to 1033 x 320 and 1000 x 1000.

| File | Content |
|---|---|
| `manifest.json` | one entry per problem: source, type, size, true rank, condition number, files with their checksums |
| `BENCHMARK_REPORT.md` | numerical profile of all the problems, and the metrics to record |
| `RESULTS.md`, `results.json` | ABSPACK and LAPACK measured on the whole suite |
| `scripts/` | the programs below |
| `data/` | the problems. **Not in the repository**: the first program writes them |

## Use

```
pip install -r benchmarks_suite/requirements.txt
python benchmarks_suite/scripts/fetch_and_generate.py    # downloads and writes data/: 3 minutes on 4 cores
python benchmarks_suite/scripts/validate.py              # independent check of every file: a few seconds
python benchmarks_suite/scripts/run_methods.py           # measures ABSPACK and LAPACK: half a minute
```

The last one needs the [Python package](https://github.com/spedygiorgio/abs-numerical-methods-python) of the library.

The data are not in the repository because some of them come from packages with another licence (GPL), and because they can
be reproduced: the downloads have a fixed version and checksum (`scripts/sources.py`), the random numbers come
from a generator written in the scripts, and everything is computed with 500 bits and rounded once. The files are therefore
the same, bit by bit, on every machine; the checksums in `manifest.json` prove it.

## Fields of the manifest

| Field | Meaning |
|---|---|
| `problem_type` | `square`, `overdetermined`, `underdetermined`, `rank_deficient`, `diophantine` or `incremental` |
| `true_rank` | the rank in theory. `rank_of_stored_matrix` is that of the rounded numbers in the file, computed in modular arithmetic; it is larger when rounding has destroyed the dependence |
| `cond_2_approx` | condition number of the matrix in the file. `cond_2_before_rounding`, when present, is the one before rounding |
| `ground_truth_type` | `exact_analytic`: known by formula. `nist_certified`: certified by NIST, 15 digits. `integer_exact`: verified with integers. `svd_f64_reference`: no formula; computed with 500 bits, which is more accurate than the name suggests, and compared with the SVD in doubles |
| `consistent` | whether `A x = b` has a solution. If not, `x_exact` solves the least-squares problem and `residual_2_of_x_exact` is its residual |
| `x_error_from_rounded_data` | relative difference between `x_exact` and the exact solution of the *rounded* system. An error of this size is not the fault of the method |
| `residual_tolerance` | `validate.py` requires `norm_2(A x_exact - b)` to stay below it |
| `recommended_abs_variants` | see the next table |
| `files`, `sha256` | `A.mtx` (Matrix Market), `b.vec`, `x_exact.vec` (one number per line), and others for some problems |

If the solutions are many, `x_exact` is the one of minimum norm. For the integer problems it is any integer solution: `nullspace.mtx`
gives all the others, and `certificate.json` proves that there is none.

| Variant | C function | Python |
|---|---|---|
| `implicit_lx` | `absp_dsolve` | `solve` |
| `modified_huang`, `modified_huang_reprojection` | `absp_dminnorm`, which always reprojects | `minnorm` |
| `abs_least_squares` | `absp_dlstsq`, `absp_dlstsq_refined` | `lstsq`, `lstsq_refined` |
| `implicit_lx_incremental` | `absp_dstream_*` | `Stream` |
| `iabs_diophantine` | `absp_isolve` | `isolve` |
| `implicit_lu` | only in C++, `absla/classic.hpp`, `Method::ImplicitLU` | |

## What the results say

The tables are in [RESULTS.md](RESULTS.md), measured with the default tolerances of ABSPACK and of NumPy.

**Where the ABS methods do well**

* **Badly scaled equations.** The normal equations of the interior point method have condition numbers up to 6e34, almost all due to the
  scale of the rows. ABS methods judge each equation on its own scale: implicit LX and modified Huang solve all the ten systems of full rank
  with an error below 2e-9. QR with pivoting and SVD lose every digit, or nearly, on seven of them. LU and Cholesky do as well as ABS, and
  so does the SVD if the rows are scaled first.
* **Filip.** `lstsq` reaches the certified values to 2e-8, which is all that the stored data allow. NumPy's default tolerance finds rank 10 and
  loses every digit; with SciPy's smaller one QR gives 3e-8 and SVD 1e-6.
* **Dependent constraints.** In the EURO STOXX 50 portfolio one constraint is a combination of the others. The stream recognises it and goes
  on; LU of the whole system stops there, because the matrix is singular.
* **Constraints one at a time.** In the FTSE 100 portfolios the last constraint costs 8 to 11 times less than a new
  LU factorization. A QR factorization updated
  by SciPy costs about the same as the ABS stream, but the test on the dependent rows must be written by hand.
* **Refinement.** `lstsq_refined` reaches the floor on every problem of full rank that it accepts. It refuses 19, all with a condition
  number above 1e17.
* **Integer systems.** All twelve answers are right, including the three systems that have only real solutions. Rounding the real
  solution works on two of the nine that have integer ones.

**Where they do worse**

* **Augmented systems.** With mu = 1e-8 (and already 1e-4 for ADLITTLE) the default tolerance, 1e-11, discards equations that are
  needed: the methods fail on four systems of ten, LU on none. With `dep_tol=1e-30` implicit LX solves them all. These are the
  results before the default of `absp_dsolve` took the units of the unknowns into account: now only ADLITTLE with mu = 1e-8 fails
  (rank 192 of 194, `docs/ROBUSTNESS.md`).
* **Nearly dependent rows.** On IR500R with 2^-20 and on Pei's matrix with alpha = 1e-12 ABS declares a smaller rank, while LU keeps a few
  digits. `lstsq_refined` solves both.
* **Refinement of the normal equations.** `lstsq_refined` refuses five of the ten interior point systems of full rank, with condition numbers from 1e22,
  that plain implicit LX and LU solve. The suite found that it used to accept them, with an error of 0.1 on ADLITTLE with mu = 1e-8. This is
  corrected in core pull request 95: older versions, 2.1.0 included, still have the defect.
* **BRANDY.** Nobody finds the rank, 193: implicit LX says 192, modified Huang 190, QR and SVD 139.
* **Speed.** With 1000 unknowns implicit LX takes about 1.5 times the time of LU, modified Huang about 15 times. With 100 or 200 unknowns the times are
  similar, and include those of the Python calls.

## Sources

Each entry of the manifest gives its source and address.

1. **Classical matrices and ABS literature**: Lauchli, Pei, Hilbert, Pascal, Kahan; Micchelli-Fiedler (arXiv:math/0105167); the
   problems IDF2, IDF3, IR500R and IR500C of the Bergamo experiments (arXiv:math/0105075); synthetic matrices of known rank.
2. **Regression**: Longley, Filip, Wampler 1-5 (NIST StRD), well1033 and illc1033 (Matrix Market).
3. **Optimisation**: Newton systems of an interior point method on six Netlib problems, in normal and augmented form; minimum
   variance portfolios of 48 and 79 real shares, to which up to 66 constraints are added (CRAN package FRAPO).
4. **Actuarial**: age-period-cohort model on the Taylor-Ashe triangle (CRAN package ChainLadder); Whittaker-Henderson graduation
   of the mortality of England and Wales, males, 2011 (Human Mortality Database, through the CRAN package StMoMo).
5. **Inverse problems and integer systems**: baart, shaw, phillips and gravity of Hansen's Regularization Tools; 12 systems of
   Diophantine equations, three of which have real solutions but no integer one.

## What we chose or changed

* **Right-hand sides computed by us.** When a solution is known by formula, `b` is `A x_exact` rounded once. This holds for Hansen's problems too:
  the integral that his package uses for baart and phillips is in `b_integral.vec`.
* **IDF3** has no absolute value. The paper prints one, but its tables report rank 2, which is right only without it.
* **IR500R, IR500C** follow the construction in the paper, with square matrices of order 100 and our own random numbers.
* **Example 7.1 of Golpar-Raboky and Mahdavi-Amiri**: the matrix is theirs, the right-hand side ours.
* **Lots in the cutting stock and cash-flow problems** (10 rolls, 1000 bonds) are our addition: they make the systems incompatible in
  the integers.
* **The Newton systems** are those of our own interior point method, run with 500 bits until the complementarity `mu` is 1e-4 and 1e-8. Its optimal
  values equal those published by Netlib for all six problems. The dependent rows of BRANDY (rank 193 of 220) are kept.
* **Portfolio.** After the budget, return and market constraints, the most negative weight is fixed to zero, one at a time, as an
  active-set method does. Our sequence never releases a constraint, so its end is not the optimum with `w >= 0`.
* **Slices of well1033 and illc1033**: the first 200 rows and the columns that they touch, which have incomplete rank.

## Known limits

* The test problems of Zielke (1986) and the examples in the book of Abaffy and Spedicato (1989) are missing: we do not have the texts.
* For 1000 x 1000 and for matrices whose rank is changed by rounding, `x_error_from_rounded_data` is not computed.
* The largest problem has 1000 unknowns: the suite measures accuracy and rank better than speed.
