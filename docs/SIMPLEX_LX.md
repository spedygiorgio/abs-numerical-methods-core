# The simplex method on the Abaffian of implicit LX

Code: `cpp/include/absla/simplex_lx.hpp` (`solve_simplex`, class `SimplexLx`). Tests: `test_simplex`. Benchmark: `benchmark_simplex`,
output in `docs/results/benchmark_simplex.txt`.

The method was proposed by Xia (1995), Zhang and Xia (1995) and Spedicato, Xia and Zhang (1997). We do not have those papers: the formulas come from
the review [math/0105056](https://arxiv.org/abs/math/0105056), section 7. The complete algorithm (first phase, upper bounds,
rule against cycling, checks) is ours.

## In short

- **The ABS simplex method is the tableau method of Dantzig in condensed form.** With the basic columns first, the Abaffian of implicit LX is H^T = [0, -T; 0, I] with
  T = A_B^-1 A_N, and the update of the papers is the pivot of the tableau. This explains why A is not needed after the start.
- **On dense problems the operation count of the papers holds, and is even too cautious.** They find an advantage for m > n/3, but leave out the
  reduced costs. Counting them, the ABS form is never more expensive. Measured: equal to a dense revised simplex method for m = n/10, 3 times faster for m = n/3, 27
  times for m = 0.9 n.
- **On sparse problems it does not compete with the solvers in use.** HiGHS is up to 60 times faster, because T fills up.
- **Compared with our interior point method it is 10 to 30 times faster** on the test problems with more than 100 equations, and the answer is a vertex, exact to rounding error.
- **It suits sequences of similar problems.** T is ready for the next one: after a 10% change of b or c about 10 times less time than from the start.

## Cost of an iteration

Random dense problems, n = 1000 variables, one thread. The other method is a textbook revised simplex method that keeps the inverse of A_B and
prices all the columns; the two make the same iterations.

| m | ABS, microseconds | revised | ratio |
|---|---|---|---|
| 100 | 23 | 26 | 1.1 |
| 200 | 39 | 65 | 1.7 |
| 333 | 60 | 180 | 3.0 |
| 500 | 91 | 351 | 3.9 |
| 700 | 59 | 565 | 9.5 |
| 900 | 33 | 906 | 27 |

ABS updates m (n - m) numbers. The revised method uses the same number to price the columns, and about 2 m^2 more for the direction and
the inverse. With partial pricing (only some reduced costs at each iteration) it would spend less, and take more iterations: not tried.

## Test problems

From the files distributed with HiGHS. Milliseconds (iterations), steepest edge for ABS, one thread. Matrices are stored dense.

| | size | ABS simplex | interior point (ABS Huang) | HiGHS |
|---|---|---|---|---|
| israel | 174 x 316 | 8.7 (214) | 163 (19) | 3.1 (133) |
| e226 | 223 x 472 | 29 (330) | 397 (17) | 8.0 (345) |
| stair | 356 x 538 | 32 (95) | 963 (14) | 14 (292) |
| etamacro | 400 x 734 | 129 (632) | 2460 (24) | 11 (466) |
| standmps | 467 x 1258 | 234 (263) | 6287 (24) | 3.7 (157) |
| scrs8 | 490 x 1275 | 570 (537) | 5477 (19) | 9.5 (379) |
| shell | 536 x 1527 | 337 (276) | 7287 (18) | 12 (300) |

All the optimal values agree with HiGHS, and so do the answers "no solution" (`klein1`, `forest6`, `bgetam`, `box1`) and "unbounded" (`gas11`), each with a proof. On
`qap04` the simplex method finds the optimum in 0.4 ms, while the interior point method stalls because no point is strictly inside.

- Steepest edge needs fewer iterations than Dantzig's rule on nearly all of them (a third on `etamacro`), but each one costs about twice. In time the two are close.
- In the test problems of `test_simplex`, 118 iterations are enough for 30 modified problems, instead of 2495 starting each time from nothing.

## Points to know

- **Accuracy.** Errors accumulate in T. It is computed again from A after 500 iterations, or when A x = b is not satisfied any more; the
  final x and y never come from T but from the columns of the basis, and the answer is accepted only if its errors are below 1e-8.
- **Very small reduced costs.** `gas11` is unbounded because of a cost much smaller than the others. A tolerance proportional to the largest cost calls it optimal. The last
  check therefore compares each reduced cost with the terms of its own sum.
- **First basis.** It takes the largest pivots, not the slack variables. This avoids artificial variables, but on problems of the form
  A x <= b with b >= 0 the slack basis is already feasible and is a better start: give it with `set_basis`.

## Not done

- The alternative form for m < n/3 (Spedicato and Xia 1999), for lack of the paper.
- A C interface.
