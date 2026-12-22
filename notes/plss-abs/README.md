# Note: "PLSS is a scaled ABS method"

Short mathematical note (English, LaTeX) showing that PLSS, the projected linear systems solver
of Brust and Saunders (SIAM J. Sci. Comput. 45 (2023) A1012-A1037, arXiv:2207.07615), generates
in exact arithmetic the same iterates as the scaled ABS class of Abaffy, Broyden and Spedicato
with the generalized Huang parameters `H_1 = W`, `v_i = s_i` (the sketch column),
`z_i = w_i = A^T v_i`.

| File | Content |
|---|---|
| `plss_abs.tex` | the note (single file, inline bibliography: ready for arXiv as is) |
| `plss_abs.pdf` | compiled PDF |
| `verify/verify_plss_abs.py` | numerical check, iterate by iterate (numpy only); numbers of Tables 1-2 |
| `../../cpp/tests/test_plss.cpp` | the same check with the C++ library (`ctest -R test_plss`) |
| `lean/` | machine-checked proof of the identity of iterates in Lean 4 with Mathlib (`lean/README.md`) |

Build the PDF: `latexmk -pdf plss_abs.tex` (or `pdflatex plss_abs.tex` twice).

Run the check: `python3 verify/verify_plss_abs.py`. Optionally, to compare with the authors' own
code (not redistributed here: their repository has no licence), clone
https://github.com/johannesbrust/PLSS and pass its path as the first argument.

Not submitted anywhere. arXiv submission is the author's decision.
