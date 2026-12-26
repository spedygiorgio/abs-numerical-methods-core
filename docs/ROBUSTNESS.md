# Robustness: what was checked, found and corrected

December 2026, before version 2.1.0. The goal was to find wrong answers returned as good ones, the worst error a
numerical library can make. The permanent test is `cpp/tests/test_robustness.cpp`: 175 checks, 96 of which fail on
the previous code.

## 1. How

- **Random tests.** Small matrices with integer entries, with repeated, zero or contradictory equations. For
  integers the right answer is known without rounding, or the solution checks itself: an optimal solution comes
  with its multipliers, an impossible system with its proof.
- **Units of measure.** Multiplying the data by 1e-300 ... 1e300 must not change the answer.
- **Matrices of known rank**, the product of two random matrices, up to 600 x 600.
- **Static analysis** (gcc, clang-tidy, cppcheck): no real error. **Sanitizers** for memory and undefined behaviour:
  no error. **Coverage**: the tests execute 98% of the lines.

## 2. The rank

The most important defect. An equation is dependent when its new part is smaller than `dep_tol` times its norm. But
if one of the previous equations had a new part of 1e-5, the noise of the following ones is about
eps / 1e-5 = 2e-11 and exceeds the threshold of 1e-11: the noise is taken for an equation and the solution is wrong.

Raising the threshold moves the problem to ill-conditioned matrices. The remedy is the **order**: a small new part
is often an accident of the order. The equation waits until all the others have been processed, then it is examined
again with smaller and smaller thresholds (`defer_lx` in `cpp/src/scalar.hpp`). In this way the equations with a
large new part come first, and the noise that reaches the doubtful ones stays small.

For Huang the new part can only decrease, because the projection is orthogonal. For the implicit LX the projection
is oblique and the new part can also grow. The code does not assume that it decreases: every equation is accepted or
discarded according to the new part it has at that moment. That this is enough is a measurement (below), not a
theorem.

Wrong ranks on random n x n matrices of rank 2n/3, with the default threshold:

| n | before, `absp_dsolve` | now: `dsolve`, `dminnorm`, `dlstsq`, `dnullspace` |
|---|---|---|
| 100 | 5 of 4000 | 0 of 20,000 |
| 300 | 3 of 400 | 0 of 4000 |
| 600 | 11 of 200 (measured in another experiment) | 0 of 500 |

The time does not change (n = 1500: 0.11 s against 0.12 s), nor does the accuracy on ill-conditioned matrices of
full rank (Hilbert, Vandermonde, condition numbers from 1e6 to 1e12). On some real matrices with many doubtful
equations, however, the time doubles (`docs/MEASUREMENTS.md`, section 3).

Streams of equations cannot reorder. There the default threshold becomes 1e-10:

| wrong ranks | basic solution, 1e-11 | 1e-10 | minimum norm, 1e-11 | 1e-10 |
|---|---|---|---|---|
| n = 100, 3000 matrices | 6 | 0 | 2 | 0 |
| n = 200, 500 matrices | 3 | 1 | 1 | 1 |

Checking the table of editable streams after each change costs little. Replacing a row, one thread, milliseconds
(median of 40):

| m x n | without the check (before) | with the check |
|---|---|---|
| 400 x 400 | 0.7 | 0.8-0.9 |
| 800 x 800 | 2.9 | 3.0-3.4 |
| 800 x 1600 | 4.5 | 5.7-6.0 |

The error of the streams therefore becomes rare, but not impossible. If you already have all the equations, use
`absp_dsolve`.

**Units of the unknowns and the certificate** (from 2.2.0; `absp_dsolve` and `absp_dnullspace`, double precision, default
tolerance). The threshold is relative to the norm of the whole row. With the rows (1e12, 0) and (1e12, 1) the second one leaves 1,
which is 1e-12 of its norm, and was discarded although it is exact. Two mechanisms now examine such equations again.

*The second opinion*, while the computation runs. Before an equation is discarded the comparison is repeated with the unknowns in
units that make the coefficients of comparable size (geometric scaling). The equation is kept if its new part is

1. above 1e-15 of the row, in the original units;
2. above 1e-11 of the row, in the new units;
3. counting only the entries above 2.2e-10 (1e6 eps) times the terms added to compute them.

*The certificate*, at the end. The second opinion judges a new part computed with the table as it is at that moment, errors
included, and its factor 1e6 covers them only by measure. At the end the doubtful equations (those that might be more than noise,
and those above `dep_tol` but below 1e-9, which used to be accepted at once) are judged again. For an equation `a`, `y` solves
`y'P = a` on the pivot unknowns (`P`: the accepted equations), and for each free unknown

    S_q = (a - y'P) z_q    against    bound_q = (|a| + |y|'|P|) |z_q| ,

where `z_q` is the null vector of the table. The errors of the table cancel to first order in `S_q`, so its error is that of one
formula, about u bound_q (u = 1.1e-16), whatever happened before. An entry counts if it exceeds 2e-15 bound_q (18 u). The
equations are chosen one at a time, the most certain first, eliminating each from the others; then they are added to the table
and the rest is certified again. The certificate costs a factorization of the accepted equations: it is computed when that costs
at most half of the elimination, or 3e7 flops (n up to about 300). Otherwise the second opinion decides, as before.

Why 18 u: the same elimination repeated in quadruple precision (scripts in the project's measurements) gives, for the dependent
equations, |S_q| below 7 u bound_q in every family tried (random, graded, badly scaled, small integer systems, augmented interior
point systems); for the true equations the largest entry is above 60 u bound_q. The same measure shows why the second opinion
needs its factor 1e6: the error of the new part computed during the elimination reaches 4e17 u times its terms on ADLITTLE.

| | before | second opinion | with the certificate |
|---|---|---|---|
| integer systems up to 12 x 12, columns times 2^-30 ... 2^30, rank too low (30,000 systems) | 4180 | 1112 | 425 |
| integer systems up to 40 x 40, columns times 2^-30 ... 2^30 (4000) | 1057 | 396 | 18 |
| random 100 x 100 of rank 66, columns times 1e-8 ... 1e8 (2000) | 173 | 0 | 0 |
| random of rank 2n/3, rows graded from 1 to 1e-7 ... 1e-9, rank too high (36,000) | 29 | 29 | 0 |
| ranks too high in all the other families | 0 to 3 | the same | the same |
| Harwell-Boeing, 151 matrices | fs_183_3, fs_760_2, fs_760_3, nnc261, nnc1374 rank deficient, errors 0.02 to 0.5 | full rank, errors 3e-6 to 8e-3 | full rank, errors 4e-6 to 1e-2 |
| augmented interior point systems that failed | ADLITTLE 1e-4 and 1e-8, AFIRO 1e-8, SHARE2B 1e-8 | ADLITTLE 1e-8 (rank 192 of 194) | ADLITTLE 1e-8 (rank 193 of 194) |

The other 146 matrices give the same rank and an error of the same order. A tolerance given by the caller gives the same results as
before, bit by bit (9000 calls compared). On matrices of full rank the time does not change; on large sparse matrices with many
dependent equations it can grow, up to about 1.5 times (`fs_760_2`, `fs_760_3`), and small matrices that need the certificate take
up to twice as long (`gre_216b`: 1.2 ms instead of 0.6).

*Why so many conditions.* Condition 3 alone, the first idea, was right on random matrices but accepted false equations in 0.1% of
small integer systems: when an entry of the table should be zero and is noise, the terms are noise as well. Condition 2 stops them,
but alone it gave a few more false equations on graded rows. Without condition 1 a column that should be zero, and holds rounding
errors of about 1e-17, is taken for a good column in very small units; the price of condition 1 is most of the ranks still too low
in the table. The scaling by the largest entry of each row and column, simpler, recovers the units badly on sparse matrices. A cheap
version of the certificate without `y` (the new part recomputed with the final table) is not enough: it rejects all the true
equations of rows graded down to 1e-11. The margins of the second opinion are measured, not proved; the certificate rests on the
first-order argument above and on its measure.

**Single precision** (from 2.2.0). The eps is 5e8 times larger and the thresholds were measured again, on real and
complex random matrices of reduced and full rank. The noise of the implicit LX grows with the number of steps, that
of Huang hardly at all, because it repeats the projections:

| wrong ranks, real matrices of reduced rank | LX, 1e-5 | 1e-4 | 3e-4 | 1e-3 | Huang, 1e-5 | 3e-5 |
|---|---|---|---|---|---|---|
| n = 30, 1000 matrices | 0 | 0 | 0 | 0 | 0 | 0 |
| n = 100, 150 matrices | 4 | 0 | 0 | 0 | 0 | 0 |
| n = 300, 12 matrices | 11 | 1 | 0 | 0 | 0 | 0 |

With n = 1200, only two matrices per case, the LX still gets a few ranks wrong at 3e-4 and, on complex matrices, at
1.2e-3. Hence the default thresholds: 2e-6 min(m,n), at least 2e-5, for the LX; 3e-5 for Huang. The price is that a
full-rank matrix with condition number above about 1e4 may be declared rank-deficient: those need double precision,
or a smaller `dep_tol`.

## 3. The other defects corrected

| Where | What happened |
|---|---|
| all the functions | with data above 1e155 or below 1e-160 the squares went out of range: rank 0, sometimes with a successful status |
| `absp_dlp` | very small costs or right-hand sides: a point far from the optimum returned as optimal (costs times 1e-9: error 0.3) |
| `absp_dkkt` | `Z'GZ` singular, but computed as 1e-16: a solution of the order of 1e16 with a successful status |
| inequalities | an unknown fixed by the equations: false proof that the system is impossible |
| editable streams | after passing through an ill-conditioned matrix, errors of 1e-8 remained, and two equal equations looked independent |
| `absp_dstochastic`, methods with a starting point | false incompatibility with a distant starting point, or with a certain equation among random ones |
| generic engine | a contradiction in an equation in small units was hidden by the large right-hand side of another one |

Corrected after 2.1.0 (issue #40), with tests in `test_robustness.cpp`:

| Where | What happened |
|---|---|
| `absp_dfeasible`, `absp_dqp` | the accepted violation was relative to 1 + \|b\| + \|x\|: with data below about 1e-10 a wrong answer was returned as good |
| `absp_dqp` with ill-conditioned `G` | the path passes far from the solution and its errors made compatible constraints look impossible: 665 cases of 3000 with condition number 1e8 and all the constraints through the origin, now 0 |

What almost all of them have in common: an error was compared with the wrong quantity. A number is "zero" relative to
the size of the **terms that were added** to obtain it, not relative to the result or to other equations.

After the corrections, with new random numbers: 8000 linear systems, 16,000 constrained problems (inequalities,
quadratic, KKT, linear), 3000 sequences of changes, 12,000 random systems and 3000 integer systems, without errors.

## 4. Memory safety

Checked on 2026-12-23, on Linux x86-64 with GCC 13, looking only for illegal use of memory and undefined behaviour:

- **All the test programs** under AddressSanitizer and UndefinedBehaviorSanitizer, with the checks of the standard
  library on every `vector[i]`, and under Valgrind (memcheck), which also finds numbers read before they were written.
- **Random calls of the C interface**: all the computing functions, sizes from 0 to 45, arrays allocated with exactly the
  declared size, ordinary and extreme numbers (1e-300, 1.7e308, 5e-324), repeated rows, tolerances from 0 to infinity. 56,000 groups
  of calls under the sanitizers and 5,600 under Valgrind.
- **Memory that ends**: 100,000 more groups where one request of memory, chosen at random, fails.
- **Threads**: six threads that use the library together, under ThreadSanitizer, without OpenMP and with the built-in products.
- **The packages**: the tests of the Python package with the library compiled with the sanitizers; those of the R package with
  the sanitizers and with Valgrind, and one call of its main functions with the garbage collector run at every allocation. The `unsafe`
  parts of the Rust package were read, not run under a tool.

The existing tests showed no error. The random calls and the reading of the code found these, now corrected and repeated in
`cpp/tests/test_memory.cpp`:

| Where | What happened | In 2.1.0 |
|---|---|---|
| `absp_dstream_rank_one` | no equations and `dep_tol` >= 1: the pivot was read from an empty array | yes |
| implicit LX: `absp_dstream_add`, `absp_dfeasible`, `absp_dlp` | with `dep_tol` = 0 or a norm that overflows, the comparison with NaN let an equation enter when no column was left | yes (`absp_dlp`: no) |
| `absp_ihermite` | 0 rows and 2^32 columns: the size of a matrix wrapped around to 0 | yes |
| minimum-norm streams, `absp_dsparse_kkt` | in the same conditions, a rank larger than the number of unknowns | not checked |
| streams | after `ABSP_NO_MEMORY` the arrays could disagree, and a later call could read outside them (found by reading) | yes, by reading |
| Rust, `null_space` | the same product of sizes, from safe code (found by reading) | not published |
| C++ headers | NaN in the data given to `std::sort` and similar cases, which the C interface refuses (found by reading) | not checked |

The same calls showed that `absp_dlp` and `absp_dstochastic` could answer `ABSP_INTERNAL`, "unexpected failure", on extreme data, and the
second also on small integers with `dep_tol` = 0. Nothing was read outside the arrays: a check made for the data of the caller failed on
the scaled ones, or a rounding error was used as a divisor. Corrected on 2026-12-24 (`test_no_internal_error` in
`cpp/tests/test_robustness.cpp`); about 170,000 random calls of the two functions, small integers, ordinary and extreme numbers, no longer give that answer.

The CI repeats the tests under the sanitizers and under Valgrind at every change. The random calls are not in the repository.

## 5. Limits that remain

- A condition number above about 1e12 may be declared rank-deficient: a smaller `dep_tol` is needed.
- `absp_isolve` answers "no integer solution" as soon as one equation proves it, even if a later one contradicts
  the others and there is not even a real solution.
- The methods of the C++ headers alone keep the given order: for the rank, what was said of the streams applies.

**A basis chosen in the order of the rows** (from 2.3.0; `dminnorm`, `dlstsq` and the other three types). Huang's method takes
the rows as they come, postponing those that are almost combinations of the previous ones. This does not see a basis that is
almost dependent only as a whole, as happens with the first rows of a staircase matrix: the other equations are then solved badly.
On 300 compatible staircase systems of 200 x 30 (six real numbers in each row), 27 were refused as incompatible; with one row and
one column in seven proportional to the one before, 145 had a wrong rank and solution. The smallest singular value of the basis is
now estimated, and if it is small the factorization is repeated in the order given by Gram-Schmidt with column pivoting; all the
600 cases are then right. The test is `test_staircase` in `cpp/tests/test_c_api.c`. `absp_dsolve`, which uses implicit LX, is not
affected by this change.
