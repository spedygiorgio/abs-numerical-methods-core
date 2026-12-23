# Papers

Read them on arXiv through the links below. The files are not kept here: these submissions carry
the arXiv non-exclusive licence, which lets arXiv distribute them but does not extend to others.

| arXiv | Title | Authors | Code inside? |
|---|---|---|---|
| [math/0105056](https://arxiv.org/abs/math/0105056) | ABS Algorithms for Linear Systems and Optimization (survey + bibliography) | Spedicato, Bodon, Del Popolo, Xia | No (results tables only) |
| [math/0105074](https://arxiv.org/abs/math/0105074) | ABS Algorithms for Linear Equations and ABSPACK | Spedicato, Xia, Bodon, Del Popolo | No (ABSPACK results appendix) |
| [math/0105075](https://arxiv.org/abs/math/0105075) | Computational Experiments with ABS Algorithms for Overdetermined Linear Systems | Bodon, Del Popolo, Luksan, Spedicato | No (results tables: Huang 6/7, mod. Huang, implicit QR5 vs LAPACK) |
| [math/0105076](https://arxiv.org/abs/math/0105076) | Computational Experiments with ABS Algorithms for KKT Linear Systems | Bodon, Del Popolo, Luksan, Spedicato | No (results tables: mod. Huang, implicit LU8/LU9 vs LAPACK) |
| [math/0105167](https://arxiv.org/abs/math/0105167) | C++ Codes of Implicit LU Algorithms for ABSDLL01 | Li, Liu, Del Popolo | **Yes**: `iLUa`, `iLUaPivotC`, `iLUaPivotR`, test `main` |
| [math/0106029](https://arxiv.org/abs/math/0106029) | Numerical Performance of ABS Codes for Nonlinear Systems of Equations | Bodon, Del Popolo, Luksan, Spedicato | No (describes Fortran 77 codes, sources not included) |
| [math/0105168](https://arxiv.org/abs/math/0105168) | An ABS Algorithm for a Class of Systems of Stochastic Linear Equations | Han, Xia, Del Popolo | No (algorithm only; implemented in `stochastic.hpp`, see `docs/STOCHASTIC.md`) |
| [astro-ph/0209241](https://arxiv.org/abs/astro-ph/0209241) | ABS Methods and ABSPACK for Linear Systems and Optimization, a Review | Spedicato, Bodon, Del Popolo, Mahdavi-Amiri | No (results tables) |

The results tables in math/0105056, 0105074, 0105075, 0105076 and astro-ph/0209241 (test
matrices IDF2, IDF3, IR50, IR500, condition numbers, errors, ranks) are useful as reference
benchmarks for a re-implementation.
