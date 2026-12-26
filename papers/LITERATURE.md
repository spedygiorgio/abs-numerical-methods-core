# Journal literature (local copies, not in the repository)

Journal PDFs are copyrighted, so they are kept only on the local machine (`papers/*.pdf`
is in `.gitignore`). The arXiv preprints are linked from `papers/README.md`.

| Key | Reference | Local file | Use |
|---|---|---|---|
| ABS84 | Abaffy, Broyden, Spedicato, *A class of direct methods for linear systems*, Numer. Math. 45 (1984) 361-376 | `BF01391414.pdf` | basic class, Theorems 1-19, implicit LU, symmetric methods |
| AS90 | Abaffy, Spedicato, *A class of scaled direct methods for linear systems*, Ann. Inst. Stat. Math. 42 (1990) 187-201 | `BF00050789.pdf` | scaled class, A-conjugate directions |
| AS89 | Abaffy, Spedicato, *ABS Projection Algorithms: Mathematical Techniques for Linear and Nonlinear Algebraic Equations*, Ellis Horwood, Chichester, 1989 | paper copy; chapters 8 and 13 and the references photographed | the main source of the theory. Chapter 8: `docs/CONJUGATE_TYPE.md`; chapter 13: `docs/NONLINEAR_BLOCK.md` |
| Huang75 | Huang, *A direct method for the general solution of a system of linear equations*, JOTA 16 (1975) | `BF00933852.pdf` | origin of the Huang method |
| NM87 | Abaffy, Galántai, Spedicato, *The local convergence of ABS methods for nonlinear algebraic equations*, Numer. Math. 51 (1987) 429-439 | `BF01397545.pdf` | nonlinear ABS class |
| Comp89 | Spedicato, Bodon, *Solving linear least squares by orthogonal factorization and pseudoinverse computation via the modified Huang algorithm*, Computing 42 (1989) 195-205 | `BF02239748.pdf` | LS, pseudoinverse |
| MP93 | Spedicato, Bodon, *Solution of linear least squares via the ABS algorithm*, Math. Programming 58 (1993) 111-136 | `BF01581261.pdf` | LS algorithms 1-6, pseudocode of 1 and 5 |
| JCAM00 | Spedicato, Xia, Zhang, *ABS algorithms for linear equations and optimization*, JCAM 124 (2000) 155-170 | `1-s2.0-S0377042700004192-main.pdf` | review: subclasses, LX, KT, optimisation |
| NM01 | Esmaeili, Mahdavi-Amiri, Spedicato, *A class of ABS algorithms for Diophantine linear systems*, Numer. Math. 90 (2001) 101-115 | `s002110100269.pdf` | integer ABS |
| MCM07 | Pang, Spedicato, Xia, Wang, *A method for solving the system of linear equations and linear inequalities*, Math. Comput. Modelling 46 (2007) 823-836 | `1-s2.0-S0895717707000234-main.pdf` | inequalities |
| CEJOR10 | Spedicato, Bodon, Xia, Mahdavi-Amiri, *ABS methods for continuous and integer linear equations and optimization*, CEJOR 18 (2010) 73-95 | `s10100-009-0128-9.pdf` | most recent review, numerical tables |
| NATO94 | Spedicato (ed.), *Algorithms for Continuous Optimization*, NATO ASI 434, Kluwer 1994 (ch. 11 Spedicato-Xia, ABS for nonlinear optimization) | `978-94-009-0369-2.pdf` | nonlinear optimisation |
| JCAM00b | Luksan, Spedicato, *Variable metric methods for unconstrained optimization and nonlinear least squares*, JCAM 124 (2000) 61-95 | `1-s2.0-S0377042700004209-main.pdf` | background (not ABS) |
| SIAM91 | Ariyawansa, review of the ABS book, SIAM Review 33 (1991) | `Ariyawansa-SIAMReview-1991.pdf` | context |

| BROY85 | Broyden, *On the numerical stability of Huang's and related methods*, JOTA 47 (1985) 401-412 | `BF00942188.pdf` | stability of Huang, optimally stable methods |

`DSP_MaMIMO_Trans_published.pdf` (Massive MIMO, IEEE TSP 2018) does not mention ABS methods.

## Reports of the University of Bergamo with code listings (scans, 2026-12-23)

Scans sent by the university library, kept outside the repository together with our transcriptions: the
listings need permission before they can be published. Findings and plan: `docs/ROADMAP.md`, section 6.

| Key | Reference | Use |
|---|---|---|
| BOD89 | Bodon, *A code for linear full rank least square problems based upon an implicit QR ABS algorithm*, DMSIA 89/14 | complete implicit QR code |
| BOD00a | Bodon, *ABS codes for linear determined, underdetermined and overdetermined systems*, DMSIA 24/2000 | seven codes (Huang, implicit LU, implicit QR, least squares) |
| BOD00b | Bodon, *ABS codes for linear KKT systems*, DMSIA 25/2000 | three codes |
| BOD02 | Bodon, *ABS codes for linear least squares*, DMSIA 3/2002 | refinement, minimum-norm solutions |
| SB04 | Spedicato, Bodon, *Abspack1: a package of ABS algorithms for solving linear determined, underdetermined and overdetermined systems*, DMSIA 10/2004, 153 pp. | whole package: theory, 25 codes, tables, stopping rules; the listings are printed twice in the scan (PDF pages 17-85 and 86-153) |

## Chapters photographed from books at hand (2026-12-26)

From G. Winter Althaus, E. Spedicato (eds), *Algorithms for Large Scale Linear Algebraic Systems*, NATO ASI C508, Kluwer 1998.
Photographs kept outside the repository.

| Key | Reference | Use |
|---|---|---|
| SXZM98 | Spedicato, Xia, Zhang, Mirnia, *ABS algorithms for linear equations and applications to optimization*, pp. 291-319 | review: implicit LU and LX, column exchange for the simplex method (formula 4.9, the one in `simplex_lx.hpp`), iterative refinement, KT equations, feasible directions |
| BRS98 | Brezinski, Redivo Zaglia, Sadok, *Problems of breakdown and near-breakdown in Lanczos-based algorithms*, pp. 255-270 | not ABS: how to jump over the breakdowns of BiCG and CGS; `bicg` here only stops and says so |
| BRO98 | Broyden, *Look-ahead block-CG algorithms*, pp. 197-215 | not ABS: when a look-ahead block CG can break down; the author suggests avoiding look-ahead with the Lanczos forms of the conjugate residual (symmetric indefinite) and biconjugate residual (nonsymmetric) algorithms, breakdown-free in theory and, as far as the author knew, never tested; neither is here in that form |

From E. Spedicato (ed.), *Computer Algorithms for Solving Linear Algebraic Equations*, NATO ASI F77, Springer 1991.

| Key | Reference | Use |
|---|---|---|
| SPE91 | Spedicato, *ABS algorithms for general linear systems*, pp. 93-109 | survey: basic, scaled and block algorithms, subclasses, least squares, pseudoinverse |
| AB91 | Abaffy, *ABS algorithms for sparse linear systems*, pp. 111-131 | structure of the Abaffian for nested dissection, band, upper band, bordered and cyclic matrices (implicit LL^T, LU, QR, Huang); tables 1-2 on Harwell-Boeing GRE matrices in single precision |

## Reprojection of the conjugate directions (2026-12-26)

Free on the web, linked and not copied here.

| Key | Reference | Use |
|---|---|---|
| ABA16 | Abaffy, *Reprojection of the conjugate directions in ABS classes, Part I*, Acta Polytechnica Hungarica 13(3) (2016) 7-24, [PDF](https://epa.hu/02400/02461/00065/pdf/EPA02461_acta_polytechnica_hungarica_2016_03_007-024.pdf) | adaptive reprojection ("twice is enough") and its error bound, `docs/REPROJECTION.md` |
| ABA17 | Abaffy, *Part II*, University of Bergamo, working paper 1/2017, [PDF](https://aisberg.unibg.it/bitstream/10446/86246/1/Binder_wp_meq_q1-2017.pdf) | experiments on 22 conjugate direction methods |
| AM24 | Abaffy, Moriggia, *Twice is enough method for A^T A conjugate directions and for biconjugate directions*, Miskolc Math. Notes 25 (2024) 5-19, [PDF](https://aisberg.unibg.it/retrieve/39eb6168-32da-415b-958a-0fc5043855b5/MMN.2024.4418_TwiceIsEnough.pdf) (CC BY) | the rule as implemented, `kappa = 1.25` |

## Academia.edu download (2026-12-21)

Downloaded as an Academia.edu bundle (`Academia.edu_Bundle_-_*.zip`, kept local only; it also
contains an installer, `Academia Library Setup.exe`, that is not needed). All files below are
born-digital or have a good text layer (pdftotext works); none contains a source-code listing.

### New and useful for the project

| Key | Reference | Local file | Use |
|---|---|---|---|
| GS07 | Galántai, Spedicato, *ABS methods for nonlinear systems of algebraic equations*, Unibg Serie Ricerca (2007), 27 pp. | `ABS_methods_for_nonlinear_systems_of_alg.pdf` | survey of nonlinear ABS (Brent, Brown, block, reprojection), phase 6 |
| SY90 | Spedicato, Yang, *Optimally conditioned scaled ABS algorithms for linear systems*, JOTA 67 (1990) | `Optimally_conditioned_scaled_ABS_algorit.pdf` | choice of the scaling parameter that minimises the condition of the update matrix; implemented in `optimal_scaling.hpp`, see `docs/OPTIMAL_SCALING.md` |
| AMP04 | Amini, Mahdavi-Amiri, Peyghami, *ABS-type methods for full row rank systems using a new rank two update*, Bull. Austral. Math. Soc. 70 (2004) 17-34 | `ABS_type_methods_for_solving_full_row_ra.pdf` | two equations per step, ceil(m/2) steps; implemented in `two_step.hpp`, see `docs/TWO_STEP.md` |
| ASA17 | Asadbeigi, Paripour, Babolian, Javadi, *General solution of full row rank linear systems using a new compression ABS model*, Math. Sci. 11 (2017) 333-343 (open access) | `General_solution_of_full_row_rank_linear.pdf` | two-step ABS, Abaffian shrinks by two rows per step; implemented in `two_step.hpp`, see `docs/TWO_STEP.md` |
| AM04 | Amini, *Solving rank one revised linear systems by the scaled ABS method*, ANZIAM J. 46 (2004) 225-236 | `Solving_rank_one_revised_linear_systems.pdf` | update of the general solution after a rank-one change; done in `rank_one.hpp` and `IncrementalLx`, see `docs/RANK_ONE_UPDATE.md` |
| BER89 | Bertocchi, *Numerical experiments with ABS algorithms for linear systems on a parallel machine*, JOTA 60 (1989) | `Numerical_experiments_with_ABS_algorithm.pdf` | sequential vs parallel, full and band matrices; historical baseline for the blocked LX |
| SBD-IPM | Spedicato, Bonomi, Del Popolo, *ABS solution of normal equations of second kind and application to the primal-dual interior point method for LP* (three versions: Serie Ricerca with Bonomi only, and two later drafts) | `Application_of_Abs_Methods_to_the_Primal.pdf`, `ABS_Solution_of_equations_of_second_kind.pdf`, `ABS_Solution_of_Normal_Equations_of_Seco.pdf` | Huang on `A D A^T` in IPM, claims residuals up to 16 orders lower; tested in `normal_equations.hpp`, see `docs/NORMAL_EQUATIONS.md`; the 2007 report is open access at http://hdl.handle.net/10446/295 |
| EMS01 | Esmaeili, Mahdavi-Amiri, Spedicato, *ABS solution of a class of linear integer inequalities and integer LP problems*, Optim. Methods Softw. 16 (2001) 179-192, doi 10.1080/10556780108805835 | local only | implemented in `integer_inequalities.hpp`, see `docs/INTEGER_ABS.md` |
| GRMA12 | Golpar-Raboky, Mahdavi-Amiri, *Diophantine quadratic equation and Smith normal form using scaled extended integer Abaffy-Broyden-Spedicato algorithms*, JOTA 152 (2012) 75-96, doi 10.1007/s10957-011-9911-6 | local only | implemented in `smith.hpp`, see `docs/SMITH_NORMAL_FORM.md` |
| SZ93 | Spedicato, Zhao, *Explicit general solution of the Quasi-Newton equation with sparsity and symmetry*, Optim. Methods Softw. 2 (1993) 311-319 | local only | implemented in `sparse_secant.hpp`, see `docs/SPARSE_SECANT.md` |
| SH92 | Spedicato, Huang, *An orthogonally scaled ABS method for nonlinear least squares problems*, Optim. Methods Softw. 1 (1992) 233-242, doi 10.1080/10556789208805521 | local only | the variant `Columns` of `nonlinear_least_squares.hpp`, see `docs/NONLINEAR_LEAST_SQUARES.md` |
| BLS01 | Bodon, Luksan, Spedicato, *Numerical performance of ABS codes for nonlinear least squares*, report DMSIA 27/2001, Bergamo | local only (photos) | `large_ls_problems.hpp`, `benchmark_large_ls.cpp`, see `docs/NONLINEAR_LEAST_SQUARES.md` |
| ESM04 | Esmaeili, Mahdavi-Amiri, Spedicato, *Explicit ABS solution of a class of linear inequality systems and LP problems*, Bull. Iranian Math. Soc. 30 (2004) 21-38 | `Explicit_Abs_Solution_of_a_Class_of_Line.pdf` | inequalities, phase 6 |
| GRM21 | Golpar-Raboky, Mahdavi-Amiri, *A generalization of the ABS algorithms and its application to some special real and integer matrix factorizations*, IJNAO 12 (2021) 301-314 | `A_generalization_of_the_ABS_algorithms_a.pdf` | factorizations, integer ABS (recent, active group) |
| SLC18 | Shirabayashi, Lopes, Castelani, *A note on the equivalence of Broyden and block ABS methods*, AMO 20 (2018) | `A_Note_On_The_Equivalence_Of_Broyden_And.pdf` | nonlinear block ABS = Broyden; phase 6 |
| HDX09 | Han, Del Popolo, Xia, *An ABS algorithm for a class of systems of stochastic linear equations*, arXiv:0901.4036 | `An_Abs_Algorithm_for_a_Class_of_Systems.pdf` | revised version of math/0105168; implemented in `stochastic.hpp`, see `docs/STOCHASTIC.md` (free on arXiv) |
| Fuzzy | Fariborzi Araghi, Hosseinzadeh (2012) fuzzy Sylvester and dual fuzzy systems; Ghanbari, Ghorbani-Moghadam (2019) fuzzy QP | `ABS_Method_for_Solving_Fuzzy_Sylvester_M.pdf`, `Solution_of_General_Dual_Fuzzy_Linear_Sy.pdf`, `Solving_fuzzy_quadratic_programming_prob.pdf` | applications of Huang; low priority |
| LP-IJSR | Sorosh, Jebran, Fakhri, *Linear programming using ABS method*, IJSR (2019/20), 4 pp. | `Linear_Programming_Using_ABS_Method.pdf` | low-quality venue, low priority |

### Duplicates of files already in the repository

- `ABS_Algorithms_for_Linear_Systems_and_Op.pdf` = arXiv math/0105056
- `Abs_Algorithms_for_Linear_Equations_and.pdf` = arXiv math/0105074
- `Computational_Experiments_with_Abs_Algor.pdf` = arXiv math/0105076
- `Numerical_Performance_of_Abs_Codes_for_N.pdf` = arXiv math/0106029
- `ABS_methods_and_ABSPACK_for_linear_syste.pdf` = arXiv astro-ph/0209241
- `ABS_methods_for_continuous_and_integer_l.pdf` = CEJOR10
- `A_class_of_ABS_algorithms_for_Diophantin.pdf` = NM01 (another copy)
- `The_local_convergence_of_ABS_methods_for.pdf` = NM87
- the bundle's own main paper (`PDFs/ABS_algorithms_for_linear_equations_and.pdf` in the zip) = JCAM00

### Not about ABS methods

Suggested by Academia because of the word "abs": they are about **absolute value equations**
`Ax - |x| = b`, unrelated to ABS algorithms. `An_overview_of_absolute_value_equations.pdf`,
`A_new_concave_minimization_algorithm_for.pdf`, `An_efficient_method_for_optimal_correcti.pdf`,
`An_improved_generalized_Newton_method_fo.pdf`, `Generalized_AOR_Method_for_Solving_Absol.pdf`,
`Generalized_symmetric_accelerated_over_r.pdf`, `Mixed_Integer_Linear_Programming_Method.pdf`,
`On_the_unique_solvability_and_numerical.pdf`, `Some_techniques_for_solving_absolute_val.pdf`.
They can be deleted.
