# Integer ABS: Diophantine systems, Hermite form, WZ, ZW and octant factorizations

Code: `cpp/include/absla/diophantine.hpp`, `interlocking.hpp`, `lattice_reduction.hpp`, `bigint.hpp`.
Test: `cpp/tests/test_diophantine.cpp`. Experiments: `cpp/examples/benchmark_diophantine.cpp`, full results
in `docs/results/benchmark_diophantine.txt`.

Sources:

* **NM01**: Esmaeili, Mahdavi-Amiri, Spedicato, *A class of ABS algorithms for Diophantine linear systems*,
  Numer. Math. 90 (2001) 101-115.
* **CEJOR10**: Spedicato, Bodon, Xia, Mahdavi-Amiri, CEJOR 18 (2010) 73-95, section 12.
* **GRM21**: Golpar-Raboky, Mahdavi-Amiri, *A generalization of the ABS algorithms and its application to some
  special real and integer matrix factorizations*, IJNAO 12(2), 301-314.

The Smith normal form (Golpar-Raboky and Mahdavi-Amiri 2012) is in `smith.hpp`, described in `SMITH_NORMAL_FORM.md`.

## The problem and the method

We look for **all the integer solutions** of Ax = b, with A and b integer. At each step, with s = Hᵢaᵢ and
τ = aᵢᵀxᵢ − bᵢ:

1. δ = gcd(s), and an integer vector z with zᵀs = δ (Rosser's algorithm);
2. p = Hᵢᵀz, so aᵢᵀp = δ;
3. if δ does not divide τ there are no integer solutions; otherwise xᵢ₊₁ = xᵢ − (τ/δ) p;
4. Hᵢ₊₁ = Hᵢ − s zᵀHᵢ / δ, which stays integer.

This is the fundamental theorem of the linear Diophantine equation, extended to an integer system (NM01, theorems 4.1
and 4.2).

```cpp
#include "absla/diophantine.hpp"
using namespace absla;
IntegerMatrix A({{3, -5, 7, 2}, {2, 4, -6, 8}});
DiophantineResult r = solve_diophantine(A, {BigInt(4), BigInt(10)});
// r.status: Solved, NoIntegerSolution or Inconsistent
// all the solutions: r.x + r.null_space^T q, with q any integer vector
```

## What comes from the papers and what is ours

| Part | Origin |
|---|---|
| `solve_diophantine_abaffian`: H of order n × n | NM01, algorithm on page 110 |
| `gcd_combination`, `Rosser` rule | NM01, section 3 |
| `Blankinship` rule (subtract the smallest from all the others) | classical method, cited in NM01 |
| `solve_diophantine`: **compact form**, with n − i rows that are always a basis | our proof, in the opening comment of `diophantine.hpp` |
| `hermite_normal_form`: L = AP and reduction of the columns | NM01, section 6 |
| dependent rows and the matrix U with AU = [L 0] in Hermite form | our addition |
| LLL reduction of the basis (`lattice_reduction.hpp`) | classical algorithm, **not ABS** |
| `generalized_abs`, `wz_factorization`, `zw_factorization`, `octant_factorization` | GRM21, algorithm 2 |

The compact form is probably close to the "extended integer ABS" of Khorramizadeh and Mahdavi-Amiri, cited in GRM21,
but we do not have those papers and cannot confirm it.

The formulas that were unreadable in the text extracted from the PDFs (matrices, integer part in the Hermite form, MATLAB
code) were read from the page images: none of them had to be reconstructed.

## Checks

The integer computations are exact, so the checks are equalities. On 600 small random systems (406 solvable, 74 with real
solutions only, 120 incompatible) the answer agrees with the classical criterion of the minors, computed independently;
the rows returned are a basis (gcd of the minors = 1) and the Hermite form is the same with all the options.

NM01's counterexample to Egerváry's claim (section 5) is reproduced: same matrix H, and no pair of its rows is a basis.

## How much the numbers grow

NM01 and CEJOR10 leave the growth of the intermediate integers open. We measured it on random systems with entries
between −9 and 9 (average of three systems). The table gives the **bits of the largest number** among x, the directions p
and the rows of H; above 63 bits ordinary integers are not enough.

| method | n = 20, m = 10 | n = 40, m = 20 | n = 80, m = 40 | n = m = 20 | n = m = 40 | n = m = 80 |
|---|---|---|---|---|---|---|
| NM01, H of order n × n | 64 | 248 | – | 335 | 1564 | – |
| compact, Blankinship | 123 | 486 | – | 462 | 2174 | – |
| compact, Rosser | 74 | 295 | 2181 | 360 | 2029 | 49097 |
| compact, Rosser, **LLL at every step** | 11 | 13 | 16 | 74 | 171 | 388 |

Times in milliseconds, a single core:

| method | n = 40, m = 20 | n = 80, m = 40 | n = m = 40 | n = m = 80 |
|---|---|---|---|---|
| NM01, H of order n × n | 41 | – | 479 | – |
| compact, Rosser | 2 | 192 | 19 | 3397 |
| compact, Rosser, LLL at every step | 69 | 3045 | 78 | 3371 |

What follows, on these systems:

* **arbitrary precision is necessary**: already with n = 20 the pure method exceeds 64 bits;
* Rosser grows less than Blankinship in the underdetermined cases, but by itself it does not control the growth;
* with LLL at every step the numbers stay small and the solution is short too (about 5 bits instead of 2181 with
  n = 80, m = 40). This is why it is the default;
* LLL costs: from about 1 to 35 times the time of the pure compact method in the cases from n = 40 up. If all that
  matters is whether the system is solvable, `Reduction::None` is preferable;
* in square systems part of the growth is unavoidable: the product of the δ is |det A|, which has hundreds of bits.

The table does not count the internal numbers of LLL (Gram determinants), which are larger than the entries of the
basis. The solution is short but **it is not guaranteed to be the one of minimum norm**.

The row of LLL at every step was measured again on 23 December 2026: the Gram-Schmidt numbers are now computed once per
step instead of three times (about 30% less time, same results).

**Reducing less often is not enough.** We tried calling LLL only when an entry of H exceeds 8, 16, 30 or 60 bits, and at
the end. With n = 40, m = 20 the time does not change (between 70 and 75 ms instead of 62); with n = 80, m = 40 it grows
from 2.9 to 4.0, 5.4, 8.7 and 17 seconds, because every reduction works on larger numbers. Only in square systems is
something gained (from 73 to 47 ms with n = 40 and 60 bits). The option was not added.

## Comparison with FLINT and PARI

`examples/benchmark_exact_libraries.cpp`, FLINT 3.0.1 and PARI 2.15.4, a single core, entries between −9 and 9. The two
libraries are used only by this program: `absla` does not use them. All the results are verified exactly, and the Hermite
forms of ABS and FLINT agree. Milliseconds; in brackets the bits of the largest entry of x.

| all the integer solutions | n = 20, m = 10 | n = 40, m = 20 | n = 80, m = 40 | n = 160, m = 80 | n = m = 40 | n = m = 80 |
|---|---|---|---|---|---|---|
| ABS | 2.2 (4) | 69 (5) | 3063 (4) | – | 81 (4) | 3511 (4) |
| ABS without LLL | 0.25 (76) | 2.0 (298) | 165 (2172) | – | 17 (4) | 3161 (4) |
| FLINT (Hermite, then LLL on the basis) | 0.8 (90) | 2.3 (163) | 93 (373) | 1868 (797) | 2.8 (4) | 26 (4) |
| PARI (`matsolvemod`) | 1.1 (4) | 5.2 (5) | 75 (4) | 1371 (8) | 5.1 (4) | 42 (4) |

| Hermite form, L and U | n = 20, m = 10 | n = 40, m = 20 | n = 80, m = 40 | n = m = 40 | n = m = 80 |
|---|---|---|---|---|---|
| ABS | 2.2 | 71 | 3043 | 82 | 3527 |
| FLINT | 0.09 | 0.6 | 4.5 | 2.7 | 27 |
| PARI (`ZM_hnflll`) | 1.6 | 23 | 513 | 23 | 341 |

**When to choose something else.**

* Up to about n = 20 the ABS method takes a few milliseconds and has no dependencies: it is fine.
* With n = 40 PARI is about 15 times faster, with n = 80 from 40 to 80 times, and its solution is as short as ours. For
  systems of this size or larger PARI is preferable, or FLINT if a long x does not matter.
* For the Hermite form alone FLINT is much faster at every size (from 25 to 670 times); its U, however, has long entries in
  the underdetermined cases, while those of ABS and PARI do not.
* The licences differ from ours: FLINT is LGPL, PARI is GPL.

The time of the ABS method is almost all in LLL, which here uses only exact integers. An LLL with floating-point
Gram-Schmidt, as in FLINT and PARI, would be the next step: we have not tried it.

## Remarks on GRM21

1. **Remark 1 is not correct as written.** It requires the *diagonal* blocks A(αₖ, βₖ) to be unimodular.
   Counterexample: A = [1 1 0; 1 −1 1; 0 0 1] with 1 × 1 blocks. The blocks are 1, −1, 1, but the second pivot is −2
   and the third direction is (−1/2, 1/2, 1), not integer. The right condition is the one of remarks 2-4, on the
   *nested* submatrices. Moreover the last block does not matter, because its inverse is never used.
2. **Example 1, sign error**: the entry P(1,1) is printed −1, but it must be +1; with −1 one does not obtain C(1,1) = 0.2.
   The rest of the example agrees, up to rounding to one digit.
3. **Pivots and positions are not consistent in the text.** The MATLAB code (figure 2) uses the indices β both for the
   pivots and for the columns of P; example 2 uses α for the pivots and β for the columns. `generalized_abs` takes the
   two lists separately, and so reproduces example 2 (differences below 1e-3, due to the data printed with 4 decimals).
4. **The octant factorization of example 2 is the ZW one with the columns permuted**: P and C are the same matrices,
   with the columns in another order. It therefore exists exactly when the ZW exists. The condition of theorem 6
   concerns instead the other choice of pivots, that of the MATLAB code.

The real factorizations do no pivoting for stability: they are useful when the form matters, not as an alternative to
LU. The integer ones exist only for special matrices (nested blocks of determinant ±1): for a general integer matrix the
Hermite form is used.

## What is missing

* the scaled version (replacing aᵢ with Aᵀvᵢ): it amounts to applying the method to VᵀAx = Vᵀb, with V integer and
  unimodular;
* integer inequalities and integer linear programming, which NM01 mentions as a development.

Since version 2.1 the C interface has `absp_isolve` and `absp_ihermite`, and the Python package `isolve` and `hermite`
(`docs/C_API.md`). The WZ, ZW and octant forms remain in C++ only.
