# The block nonlinear ABS algorithm of the 1989 book

`nonlinear_block.hpp` implements the scaled block nonlinear ABS algorithm (Algorithms 15 and 16) of chapter 13 of
Abaffy and Spedicato, *ABS Projection Algorithms* (1989, key AS89), due to Abaffy and Galantai (1986).

`nonlinear.hpp` takes one equation at a time. Here a cycle takes blocks of equations; one block of all the equations
is Newton's method, blocks of one are Brown's and Brent's methods. Choices: the sizes of the blocks; the directions
(Huang, implicit LU, or `Conjugate`, where `V = A P` is orthonormal); the point where the derivatives of a block are
taken, between the start of the cycle and the newest point; a scaling matrix `V`; and, for implicit LU with blocks of
one, pivoting of the equations instead of the variables.

```cpp
BlockNonlinearOptions opt;
opt.block_size = 5;
NonlinearResult r = solve_block_nonlinear(sys, x0, opt);
```

## Theorems checked (`test_nonlinear_block`)

- one block of size `n` gives Newton's iterates; blocks of one give those of `nonlinear.hpp`;
- on a linear system one cycle is exact for every choice, and leading linear equations are solved exactly (Remark 13.1);
- quadratic convergence for block sizes 1 and 4, three points, with and without scaling (Theorems 13.1 and 13.4).

## Table 13.1 again

Cycles from the standard point `x1` and from `100 x1`, with the stopping rules of section 13.6. The book ran in about
12 digits on a Burroughs 6800; its third method (the Brent code of More and Cosnard) is not reproduced.

| Problem | modified Huang, book | ours | implicit LU, book | ours |
|---|---|---|---|---|
| Powell singular, 4 | 21 / 28 | 21 / 28 | 25 / 32 | 19 / 26 |
| Schubert, 10 | 4 / 12 | 4 / 12 | 4 / 11 | 4 / 11 |
| Brown almost linear, 10 | 7 / 25 | 4 / 21 | 7 / 91 | 7 / fails |
| Brown almost linear, 40 | 11 / 9 | 4 / 8 | 8 / diverges | 8 / fails |
| Trigonometric, 4 | 25 / 29 | fails / 4 | 41 / 42 | fails / 4 |

The first two rows agree, also in the final residual of modified Huang on Powell's function (5.5e-11 and 5.1e-11 here,
0.54e-10 and 0.51e-10 in the book). The book does not print the definitions of the problems; the trigonometric
function, taken here from More, Garbow and Hillstrom, is clearly not the one it used (Cosnard 1975, Spedicato 1977).

## Do blocks help?

On the four problems of size 40 of `benchmark_nonlinear_block` (`results/benchmark_nonlinear_block.txt`), the size of
the blocks changes the number of cycles little, except on Brown's almost linear function, where small blocks are much
better than large ones (one block is Newton's method, which fails there). Taking the derivatives at the start of the
cycle instead of the newest point is never clearly better, and breaks down on Brown's function. So the equation by
equation methods of `nonlinear.hpp` remain the recommended ones; the block form is useful when the equations are
cheaper to evaluate in groups. It is in C++ only.

## Misprints noted

In (13.65) the first term on the right should have `f(y_k)`, not `f(y_r)`. In Theorem 13.3 the bound should
presumably be `tau / cos(beta)`, as in (13.45), not `tau cos(beta)`.
