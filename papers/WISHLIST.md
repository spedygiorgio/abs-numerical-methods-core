# Wish list: literature to recover, comparisons to make

Updated on 2026-12-26. Only works that we do **not** have are listed in sections 1-3 (and the pages of the 1989 book, before them), most useful first, with what each one
would let us do. What we have is in `LITERATURE.md`; section 4 says what has been found since the first version of this list. Section 5 lists the
comparisons with other software, made and still to make.
A work that is found leaves its number free: the other numbers do not change.

**Bergamo** means that the report is in the catalogue of the library of the University of Bergamo (series *Quaderni del Dipartimento
di Matematica*, "DMSIA", on paper only). The shelf mark is `S UBG IV` followed by year and number, for example `S UBG IV 93.24`. The library
does not normally make scans, so it is better to ask for a few reports at a time, starting from section 1.
"Not in the catalogue" means that the list of 450 titles received from the library on 2026-12-22 does not contain the report.

## Pages of the 1989 book still to read

The book (AS89) is at hand as a paper copy: these pages only need to be photographed. So far we have chapter 8 (pp. 117-152),
chapter 13 (pp. 192-207), the references (pp. 208-215) and the table of contents; what the others would give is judged from the
titles. Chapters 1-4 are not needed. Photographs are never committed to the repository.

| Order | Pages | Chapter | What it is for |
|---|---|---|---|
| 1 | from 218 | subject index | whether the algorithms of issue #54 are treated somewhere |
| 2 | 172-180 | 11, sparse ND and banded matrices | implicit LU on ND (nested dissection) matrices, which the library does not have (the band part is covered by AB91, `docs/BANDED.md`) |
| 3 | 153-171 | 9 and 10, least squares, performance of modified Huang | to repeat the experiments of the book |
| 4 | 50-92 | 5 and 6, Huang, implicit LU and LL^T | variants and relations with other methods (Pyle, Sloboda, computing the inverse) |
| 5 | 93-116 | 7, the scaled class | tests of further theorems |
| 6 | 181-191 | 12, error analysis | mostly documentation |

## 1. Needed by open work

| # | Work | Where | What it is for |
|---|---|---|---|
| 2 | Li, Deng, Wang (1996), *ABS-type methods with ordering strategies for solving nonlinear equations*, DMSIA 12/96 | Bergamo, 96.12 | the published ordering rule, to compare with ours, issue #61 |
| 3 | Chen, Deng, Spedicato, *Truncated difference ABS-type algorithm for nonlinear systems of equations*, Optim. Methods Softw. (13, 2000, 263-274 according to GS07; 10, 1999, 1-12 according to math/0105056) | Bergamo, 93.21 (report with nearly the same title), or the journal | truncated nonlinear methods, issue #61 |
| 4 | Deng, Chen (1990), *Truncated nonlinear ABS algorithm and its convergence property*, Computing 45, 169-173 | journal | the same, issue #61 |
| 5 | Abaffy, Spedicato (1983), *On the symmetric algorithm in the ABS class of direct methods for linear systems*, DMSIA 13/83 | Bergamo, 83.13 | symmetric algorithm, issue #54 |
| 6 | Abaffy, Spedicato (1987), *Numerical experiments with the symmetric algorithm in the ABS class for linear systems*, Optimization 18, 197-212 | Bergamo, 85.18, or the journal | its experiments, issue #54 |
| 7 | Abaffy (1988), *Formulation of the conjugate gradient type algorithm of Fridman for indefinite symmetric systems in the subclass of the generalized symmetric ABS algorithms*, DMSIA 3/88 | not in the catalogue | generalised symmetric algorithms, issue #54. Its main result, Fridman's method as an ABS method, is theorem 8.5 of AS89 |
| 30 | Abaffy, Spedicato (1985), *A generalization of the ABS algorithm for linear systems*, DMSIA 4/85 | Bergamo, 85.4 | from its title, the generalised ABS class on which the generalised symmetric algorithms of issue #54 are built |
| 31 | Abaffy, Broyden, Spedicato (1983), *Numerical performance of the pseudosymmetric algorithm in the ABS class*, Report SOFTMAT 1983/80 | cited by AS89; not in the catalogue | the pseudosymmetric algorithm of issue #54 |
| 32 | Abaffy (1984), *A generalization of the ABS class*, Proc. Second Conference on Automata, Languages and Mathematical Systems, Budapest, 7-11 | proceedings | issue #54 |

## 2. To check or complete methods that we already have

| # | Work | Where | What it is for |
|---|---|---|---|
| 8 | Giudici, Vespucci (1993), *Numerical behaviour of the implicit QR algorithm in the ABS class for nonlinear least squares problems*, DMSIA 24/93 | Bergamo, 93.24 | experiments on nonlinear least squares. SH92 has none that we can repeat. Probably close to Giudici's dissertation (1993), which would then be less necessary |
| 9 | Bodon (2001), *ABS codes for nonlinear least squares problems*, preprint, University of Bergamo | cited by BLS01 without a number | the Fortran listings of `nlls_huang`, `nlls_iqr`, `nlls_iqr0` |
| 10 | Huang Z. (1993), *A class of ABS methods for nonlinear least squares problems*, Ricerca Operativa 26, 67-78, also DMSIA 3/92 | Bergamo, 92.3, or the journal | the class of which SH92 is a member |
| 11 | Spedicato, Bodon (1992), *Numerical behaviour of the implicit QR algorithm in the ABS class for linear least squares*, Ricerca Operativa 22, 43-55, also DMSIA 13/89 | Bergamo, 89.13, or the journal | experiments with the double reprojection; the code is already found (BOD89) |
| 12 | Spedicato, Xia, Zhang (1997), *The implicit LX method of the ABS class*, Optim. Methods Softw. 8, 99-110 | journal | original source of our main method; we use it as described in the reviews |
| 13 | Xia (1995), *ABS reformulation of some versions of the simplex method for linear programming*, DMSIA 10/95; Zhang, Xia (1995), *Application of the implicit LX algorithm to the simplex method*, DMSIA 9/95 | Bergamo, 95.10 and 95.9 | sources of `simplex_lx.hpp`, written from a review |
| 14 | *Numerical experiments with the simplex method for the LP problem based upon Fletcher's factors update and the ABS implicit LU and LX algorithms*, DMSIA 6/2002 | Bergamo, 2002.6 | experiments to compare with `docs/SIMPLEX_LX.md` |
| 15 | Bodon, *Numerical experiments on the block implicit LU algorithm*, DMSIA 5/2001; Bodon, Luksan, Spedicato, *Computational experiments with conjugate type ABS algorithms*, DMSIA 26/2001; Spedicato, Bodon, *Numerical experiments of the ABS algorithms with iterative refinement on linear least squares problems*, DMSIA 7/2002 | Bergamo, 2001.5, 2001.26, 2002.7 | sources of the tables of SB04 |
| 16 | Bodon (1993), *Numerical results on the ABS algorithms for linear systems of equations*, DMSIA 9/93 | Bergamo, 93.9 | the full table of block Huang, which we know only from NATO94 |
| 17 | Li Z.F. (1996), *Truncated block ABS methods for large linear systems*, DMSIA 26/96, and *On the convergence of truncated ABS algorithms for large linear systems*, DMSIA 29/96; Spedicato, Li (2000), *On some classes of iterative ABS-like methods for large-scale linear systems* | Bergamo, 96.26; 29/96 is not in the catalogue. For the third, Spedicato, Li, *Towards ABS methods for large-scale sparse linear systems*, 98.1, may be similar | convergence conditions missing in `docs/TRUNCATED.md` |
| 18 | Khorramizadeh, Mahdavi-Amiri (2009), *Integer extended ABS algorithms and possible control of intermediate results for linear Diophantine systems*, 4OR 7, 145-167, [doi:10.1007/s10288-008-0082-8](https://doi.org/10.1007/s10288-008-0082-8) | journal | to confirm that our compact integer form is theirs, and how they limit the growth of the numbers |
| 19 | Zhao (1991), *ABS algorithms for solving linear inequalities*, DMSIA 21/91; Zhang (1995), *An algorithm for the least Euclidean norm solution of a linear system of inequalities via the Huang ABS algorithm and the Goldfarb-Idnani strategy*, DMSIA 2/95 | Bergamo, 91.21 and 95.2 | cited by EMS01; the second had the idea behind `find_feasible_point` |
| 20 | Spedicato, Zhao (1992), *On sparse symmetric and positive definite quasi-Newton updates*, DMSIA 2/92; Spedicato, Li (1997), *A class of sparse symmetric quasi-Newton updates with least-change column-correction*, DMSIA 17/97 | Bergamo, 92.2 and 97.17 | related to SZ93, where the way to keep the matrix positive definite does not work well; the second may do better |
| 21 | Abaffy, Spedicato (1988), *Orthogonally scaled and optimally stable algorithms in the scaled ABS class for linear systems*, DMSIA 8/88 | Bergamo, 88.8 | optimally stable subclass |
| 22 | Spedicato, Huang Z. (1995), *Optimally stable ABS methods for nonlinear underdetermined systems*, Optim. Methods Softw. 5, 17-26, also DMSIA 20/92 | journal; the report is not in the catalogue | nonlinear systems with fewer equations than unknowns |
| 23 | Jeney (1996), *Numerical comparison of multistep Quasi-Newton ABS methods with the multistep Broyden method*, Publ. Univ. Miskolc, Series D, 36, 47-54; Galántai, Jeney (1996), *Quasi-Newton ABS methods for solving nonlinear algebraic systems of equations*, JOTA 89, 561-573 | journals | the numbers behind the conclusions of GS07 (`docs/NONLINEAR_MULTISTEP.md`) |
| 24 | Spedicato, Vespucci (1993), *Variations on the Gram-Schmidt and the Huang algorithms for linear systems: a numerical study*, Applications of Mathematics 2, 81-100 | journal | variants of Huang |
| 33 | Spedicato, Bodon (1987), *Numerical experiments in the ABS class for nonlinear systems of algebraic equations*, Report SOFTMAT 1987/1 | cited by AS89; not in the catalogue | the experiments on about 30 problems of which Table 13.1 of AS89 is a part |
| 34 | Cosnard (1975), Report TR 239, University of Grenoble; Spedicato (1977), Report IAC III/29, Rome | cited by AS89 | the definitions of the test problems of Table 13.1; our trigonometric function is not theirs |
| 35 | Abaffy, Galantai (1986), *Conjugate direction methods for linear and nonlinear systems of algebraic equations*, Colloq. Math. Soc. Janos Bolyai 50, 481-502 | proceedings | the original block nonlinear algorithm and the proof of Theorem 13.3 |
| 36 | Abaffy (1988), *Reorthogonalized methods in the ABSg class*, DMSIA 17/88 | Bergamo, 88.17 | stability of the generalised class |
| 37 | Mirnia (1996), *Iterative refinement in ABS methods*, DMSIA 32/96 | Bergamo, 96.32 | the experiments behind table 5.1 of SXZM98 (implicit LX and modified Huang with refinement) |
| 38 | Spedicato, Chen, Bodon (1996), *ABS methods for KT equations*, in Di Pillo, Giannessi (eds), *Nonlinear Optimization and Applications*, Plenum; Bodon et al. (2000), *Computational experiments with ABS algorithms for KKT linear systems*, DMSIA 20/2000 | book; Bergamo, 2000.20 | the full results behind tables 6.1-6.5 of SXZM98 |
| 39 | Yang Zhao (1989), *ABS algorithms for solving certain systems of indefinite equations*, DMSIA 6/89 | Bergamo, 89.6 | special methods for KT-type indefinite systems |
| 40 | Broyden (1996), *A breakdown of the block CG method*, Optim. Methods Softw. 7, 41-55 | journal | cited by BRO98 for the Lanczos forms of the conjugate residual and biconjugate residual algorithms being breakdown-free |

## 3. Historical, or older code

The listings of 1989-2004 are found, so the older ones are less urgent than before.

| # | Work | Where |
|---|---|---|
| 25 | Abaffy, Spedicato (1983), *A code for general linear systems*, Monografia di Software Matematico 21, IAC (CNR), Rome. Code | IAC-CNR |
| 26 | Abaffy, Broyden, Spedicato (1984), *A class of direct methods of quasi-Newton type for general linear systems*, Monografia di Software Matematico 33, IAC, Rome. Code | IAC-CNR |
| 27 | Bodon (1987), *Algoritmi ABS per minimi quadrati ed equazioni nonlineari*, PhD dissertation, University of Genoa. The other known listing of **nonlinear** codes is number 9 | University of Genoa |
| 28 | Abaffy (1987), *The description of a package for sparse linear systems using six algorithms in the ABSg class*, Report 192, Numerical Optimisation Centre, Hatfield | University of Hertfordshire |
| 41 | Hatfield reports cited by AB91: Abaffy, Dixon (1987), *On solving sparse band systems with three algorithms of the ABS family*, TR 191; Zhu (1987), TR 196, and Deng (1987), TR 197, on the implicit LL^T algorithm for nested dissection systems | University of Hertfordshire |
| 29 | Galántai (2004), *Projectors and Projection Methods*, Kluwer | book |

## 4. Found

Keys are those of `LITERATURE.md`. None of these files is in the repository.

| Work | Key | Found |
|---|---|---|
| Abaffy, Spedicato (1989), *ABS Projection Algorithms*: paper copy. Read so far: chapter 8 (pp. 117-152), chapter 13 (pp. 192-207) and the references. It does not define the generalised symmetric and pseudosymmetric algorithms of issue #54. The pages still to read are listed above, before section 1. The table of contents has no section on those algorithms outside chapter 8 | AS89 | 2026-12-25 |
| Two chapters of Spedicato (ed.) (1991), NATO ASI F77: Spedicato on general linear systems (pp. 93-109) and Abaffy on sparse systems (pp. 111-131) | SPE91, AB91 | 2026-12-26 |
| Three chapters of Winter Althaus, Spedicato (eds) (1998), NATO ASI C508: Broyden on look-ahead block CG (pp. 197-215), Brezinski, Redivo Zaglia, Sadok on breakdowns of Lanczos-type methods (pp. 255-270) and the ABS review (pp. 291-319) | BRO98, BRS98, SXZM98 | 2026-12-26 |
| Bodon, Luksan, Spedicato (2001), nonlinear least squares, DMSIA 27/2001: text and the first table of the appendix | BLS01 | 2026-12-24 |
| Spedicato, Huang (1992), nonlinear least squares, Optim. Methods Softw. 1, 233-242 | SH92 | 2026-12-23 |
| Spedicato, Zhao (1993), sparse quasi-Newton, Optim. Methods Softw. 2, 311-319 | SZ93 | 2026-12-23 |
| Esmaeili, Mahdavi-Amiri, Spedicato (2001), integer inequalities, Optim. Methods Softw. 16, 179-192 | EMS01 | 2026-12-23 |
| Golpar-Raboky, Mahdavi-Amiri (2012), Smith normal form, JOTA 152, 75-96 | GRMA12 | 2026-12-23 |
| Five Bergamo reports with the ABSPACK codes: DMSIA 14/89, 24/2000, 25/2000, 3/2002, 10/2004 | BOD89, BOD00a, BOD00b, BOD02, SB04 | 2026-12-23 |
| Galántai, Spedicato (2007), survey of nonlinear ABS | GS07 | 2026-12-21 |
| Abaffy, Broyden, Spedicato (1984), the founding paper, Numer. Math. 45, 361-376 | ABS84 | 2026-12-20 |
| Abaffy, Spedicato (1990), the scaled class, Ann. Inst. Stat. Math. 42, 187-201 | AS90 | 2026-12-20 |
| Broyden (1985), stability of Huang's method, JOTA 47, 401-412 | BROY85 | 2026-12 |

## 5. Comparisons with other software

The question is always the same: is there a use for which an ABS code is the one to choose? Outcomes are given as they are, also when ABS loses.

### Made

| Field | Compared with | Outcome | Where |
|---|---|---|---|
| Dense systems and least squares | LAPACK, Eigen | same accuracy, equal speed at best | `README.md`, `docs/MEASUREMENTS.md` |
| Equations that arrive one at a time | QR from scratch, QR updated by SciPy | 100 times cheaper than from scratch, level with the updated QR | `README.md`, `benchmarks_suite/` |
| Quadratic programming, one program | quadprog, DAQP, qpOASES | level with DAQP from 50 unknowns, up to 1.9 times slower than the fastest below 20 | `docs/QP_SOLVERS.md` |
| Quadratic programs in sequence (control) | the same | DAQP 2.0 to 3.4 times faster than `QpSequence`: **not a niche for ABS** | `docs/QP_SOLVERS.md` |
| Smoothing of mortality tables (Whittaker-Henderson) | R package WH 3.0.0 | same fits; equal speed on one dimension, 1.4 to 2.3 times slower on two | `docs/WHITTAKER_HENDERSON.md` |
| Linear programming, interior point | Cholesky, refined Cholesky | more accurate with nearly dependent constraints, 2 to 3 times slower | `README.md` |
| Linear programming, simplex | HiGHS | HiGHS up to 60 times faster on sparse problems | `docs/SIMPLEX_LX.md` |
| Linear inequalities | HiGHS | Goldfarb-Idnani with the Huang matrix is faster on small dense problems; large sparse ones not tried | `docs/LINEAR_INEQUALITIES.md` |
| Sparse direct solution | UMFPACK | 20 to 140 times slower | `README.md`, `docs/MEASUREMENTS.md` |
| Band matrices | LAPACK `dgbsv` | 1.1 to 1.4 times faster with up to 2 diagonals on each side, slower from 5 | `README.md` |
| Band matrices with full rows and columns at the end | `dgbsv` and Schur complement, KLU | up to 1.5 times slower than LAPACK, more accurate when the band is ill-conditioned, works when it is singular | `docs/BANDED.md` |
| Least squares and minimum norm, band matrices | SuiteSparseQR, normal equations | same accuracy as SuiteSparseQR and about 2 times faster (Householder reflections) | `docs/BANDED.md` |
| Iterative methods | CG, GMRES, LSQR | converge where the others stall; full re-orthogonalisation does the same for less | `README.md` |
| Minimum norm, iterative (ABS-Craig) | Craig with full re-orthogonalisation | with adaptive reprojection 350 of 360 systems solved; Craig 252 if only the residuals are re-orthogonalised (C, Python, R), 360 with the directions too (C++), and with about half the products | `docs/REPROJECTION.md` |
| Symmetric indefinite systems | MINRES | not faster: about 12% more products to reach the same error (median, 109 SuiteSparse matrices). With diagonal scaling only, the best error it can reach is at least 10 times smaller in 62 of 218 systems and 10 times larger in 11; with an incomplete factorisation, 5 against 22 | `docs/CONJUGATE_TYPE.md` |
| Randomised methods | LSQR, randomised Kaczmarz | better than LSQR only on dense matrices with many more rows than columns | `docs/RANDOMISED.md` |
| Nonlinear equations | Newton, Broyden, MINPACK `hybrj` | more reliable from far starting points, except on ill-conditioned problems | `docs/NONLINEAR_ROBUST.md` |
| Nonlinear least squares | Levenberg-Marquardt, MINPACK `lmder` (figures of the 2001 report) | cheaper when the residual is large, less reliable far from the solution | `docs/NONLINEAR_LEAST_SQUARES.md` |
| Integer systems, Hermite and Smith forms | FLINT, PARI | fine up to about 20 unknowns (Smith: about 10), then much slower | `docs/INTEGER_ABS.md`, `docs/SMITH_NORMAL_FORM.md` |

### Still to make

| Field | What is missing | What it would tell |
|---|---|---|
| Quadratic programming | the Maros-Meszaros collection; large sparse programs; G only semidefinite (`solve_qp` refuses it) | whether the results on random programs hold on real ones |
| Quadratic programming on small processors | DAQP and qpOASES on embedded hardware | our code allocates memory at each step: the gap would probably grow |
| Whittaker-Henderson with tiny weights | variances and REML in the larger form | whether the form is of use to WH, whatever the solver |
| Linear inequalities | large sparse problems against HiGHS | the only case measured is the least favourable to HiGHS |
| Nonlinear least squares | MINPACK `lmder` run by us, with the same stopping rule | today's comparison uses the figures of the report and is only indicative |
| Matrices of tables 6 and 7 of SB04 | the Harwell-Boeing matrices can now be downloaded | comparison with the published ABSPACK figures |
| GPU | blocked implicit LX and block Huang against the dense solvers of the GPU, issue #41 | whether the products of large blocks pay |
