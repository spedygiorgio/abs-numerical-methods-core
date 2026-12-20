# Original code extracted from the papers

Only **arXiv math/0105167** (Li, Liu, Del Popolo, Dalian 2001) contains source code: C++
(MFC/Visual C++ 6 era) for the implicit LU ABS algorithms of the ABSDLL01 library.
The files in `math_0105167/` are reconstructed from the TeX `verbatim` blocks; lines the paper
typeset as text (some comments and declarations such as `double r;`) were turned back into
code. **No fix was applied**: they do not compile as they are.

| File | Content |
|---|---|
| `iLUa.cpp` | implicit LU, no pivoting |
| `iLUaPivotC.cpp` | implicit LU with column pivoting |
| `iLUaPivotR.cpp` | implicit LU with row pivoting |
| `main.cpp` | test driver: Micchelli-Fiedler matrix a_ij = abs(i-j), n = 1000 |

## Why they do not compile

- `CMatrix`, `CVector`, `CErrorException` (from `absalg.h` / ABSDLL.dll) are not in the paper.
- MFC/Windows only: `BOOL`, `AfxMessageBox`, `AfxLoadLibrary`, `stdafx.h`, `iostream.h`.
- `function BOOL ...` is not C++ (pseudo-keyword `function`).
- 1-based indexing on `new int[n]` (`Index[n]` is out of bounds).
- `for(i3=1; ...)` reuses a variable declared in a previous `for` (old MSVC scoping rule).
- `main.cpp`: `er` undeclared, empty `if` branch, malformed `cout`.
- `iLUaPivotR.cpp`: missing `;` after `double mpt=0`.

## Algorithmic issues noticed

- `iLUaPivotC` swaps components of `v_x` instead of the working copy `v_x1`, and does not
  swap the corresponding rows of the Abaffian `H` when columns are exchanged.
- `iLUaPivotR` swaps `v_x` too (harmless only because x_1 = 0).

The modern implementation in `cpp/` avoids explicit swaps: column pivoting is done by choosing
the parameter z_i = w_i = e_k, which is equivalent and needs no permutation bookkeeping.
