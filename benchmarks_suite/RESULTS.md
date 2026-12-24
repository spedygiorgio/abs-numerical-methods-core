# Results of ABSPACK and LAPACK on the suite

Written by `scripts/run_methods.py`: do not edit by hand. The numbers behind the tables are in `results.json`.

Intel(R) Xeon(R) Processor @ 2.10GHz, one thread, Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, ABSPACK 2.2.0.dev0. Times change from one machine to another: only those of the same table can be compared.

## Forward error

norm_inf(x - x*) / norm_inf(x*). **Floor** is the error that the rounding of the stored data makes unavoidable (see BENCHMARK_REPORT.md). `!r` after a number: the method found the wrong rank r. A word: the method refused the problem. `basic`: the method returns another solution, not the one of minimum norm, and its normalized residual is given instead. Empty: the method does not apply.

| Problem | kappa | Floor | ABS implicit LX | ABS modified Huang | ABS least squares | ABS least squares, refined | LAPACK LU | LAPACK Cholesky | LAPACK QR with pivoting | LAPACK SVD | normal equations |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `c1_lauchli_over_n10_eps1e-4` | 3e4 | 0e0 | 9e-16 | 0e0 | 2e-16 | 0e0 |  |  | 4e-16 | 2e-15 | 2e-7 |
| `c1_lauchli_under_n10_eps1e-4` | 3e4 | 8e-17 | basic, 0e0 | 1e-12 | 1e-12 | 1e-21 |  |  | 1e-11 | 2e-11 | 2e-12 |
| `c1_lauchli_over_n10_eps1e-6` | 3e6 | 0e0 | 2e-15 | 0e0 | 2e-15 | 0e0 |  |  | 3e-15 | 8e-15 | 1e-3 |
| `c1_lauchli_under_n10_eps1e-6` | 3e6 | 0e0 | basic, 0e0 | 1e-10 | 1e-10 | 0e0 |  |  | 8e-10 | 5e-10 | 1e-10 |
| `c1_lauchli_over_n10_eps1e-8` | 3e8 | 0e0 | 9e-16 | 0e0 | 1e-15 | 0e0 |  |  | 1e-15 | 2e-15 | LinAlg |
| `c1_lauchli_under_n10_eps1e-8` | 3e8 | 0e0 | basic, 0e0 | 2e-8 | 2e-8 | 2e-25 |  |  | 8e-8 | 8e-9 | LinAlg |
| `c1_lauchli_over_n10_eps1e-10` | 3e10 | 0e0 | 9e-16 | 4e-16 | 4e-16 | 0e0 |  |  | 1e-15 | 4e-16 | LinAlg |
| `c1_lauchli_under_n10_eps1e-10` | 3e10 | 0e0 | basic, 0e0 | 9e-11 | 9e-7 | 3e-27 |  |  | 8e-6 | 1e-7 | LinAlg |
| `c1_lauchli_over_n100_eps1e-4` | 1e5 | 0e0 | 8e-14 | 0e0 | 1e-13 | 0e0 |  |  | 3e-14 | 3e-14 | 2e-6 |
| `c1_lauchli_under_n100_eps1e-4` | 1e5 | 6e-17 | basic, 0e0 | 2e-12 | 4e-12 | 0e0 |  |  | 3e-11 | 4e-11 | 2e-12 |
| `c1_lauchli_over_n100_eps1e-6` | 1e7 | 0e0 | 2e-13 | 0e0 | 1e-13 | 0e0 |  |  | 1e-13 | 9e-14 | 3e-2 |
| `c1_lauchli_under_n100_eps1e-6` | 1e7 | 5e-17 | basic, 0e0 | 4e-10 | 5e-10 | 0e0 |  |  | 2e-11 | 2e-9 | 3e-10 |
| `c1_lauchli_over_n100_eps1e-8` | 1e9 | 0e0 | 2e-14 | 0e0 | 7e-14 | 0e0 |  |  | 1e-13 | 1e-15 | LinAlg |
| `c1_lauchli_under_n100_eps1e-8` | 1e9 | 0e0 | basic, 0e0 | 2e-8 | 9e-8 | 2e-26 |  |  | 3e-8 | 4e-7 | LinAlg |
| `c1_lauchli_over_n100_eps1e-10` | 1e11 | 0e0 | 2e-13 | 7e-15 | 4e-14 | 0e0 |  |  | 7e-14 | 1e-13 | LinAlg |
| `c1_lauchli_under_n100_eps1e-10` | 1e11 | 0e0 | basic, 0e0 | 1e-10 | 7e-6 | 3e-28 |  |  | 3e-6 | 6e-5 | LinAlg |
| `c1_pei_n20_alpha1e-2` | 2e3 | 8e-17 | 6e-14 | 4e-13 | 6e-13 | 0e0 | 3e-13 | 3e-13 | 1e-12 | 1e-12 |  |
| `c1_pei_n20_alpha1e-6` | 2e7 | 6e-17 | 3e-9 | 6e-9 | 4e-9 | 0e0 | 8e-9 | 8e-9 | 1e-8 | 1e-8 |  |
| `c1_pei_n20_alpha1e-10` | 2e11 | 9e-17 | 5e-15 | 9e-11 | 7e-5 | 1e-16 | 1e-4 | 1e-4 | 9e-5 | 9e-5 |  |
| `c1_pei_n20_alpha1e-12` | 2e13 | 9e-17 | 2e1 !1 | 9e-13 !1 | 2e-16 !1 | 1e-16 | 5e-4 | 5e-4 | 4e-3 | 4e-3 |  |
| `c1_pei_n50_alpha1e-2` | 5e3 | 4e-17 | 4e-13 | 1e-12 | 2e-12 | 0e0 | 6e-13 | 6e-13 | 3e-13 | 3e-13 |  |
| `c1_pei_n50_alpha1e-6` | 5e7 | 5e-17 | 4e-9 | 7e-9 | 3e-8 | 0e0 | 9e-9 | 9e-9 | 1e-8 | 1e-8 |  |
| `c1_pei_n50_alpha1e-10` | 5e11 | 4e-17 | 6e-5 | 7e-5 | 1e-4 | 0e0 | 8e-5 | 8e-5 | 1e-3 | 1e-3 |  |
| `c1_pei_n50_alpha1e-12` | 5e13 | 4e-17 | 5e1 !1 | 1e-12 !1 | 2e-16 !1 | 0e0 | 1e-2 | 1e-2 | 2e-2 | 2e-2 |  |
| `c1_pei_n100_alpha1e-2` | 1e4 | 5e-17 | 4e-12 | 7e-12 | 4e-12 | 0e0 | 5e-12 | 5e-12 | 4e-11 | 1e-10 |  |
| `c1_pei_n100_alpha1e-6` | 1e8 | 2e-17 | 4e-8 | 6e-8 | 5e-8 | 0e0 | 3e-8 | 3e-8 | 5e-9 | 5e-7 |  |
| `c1_pei_n100_alpha1e-10` | 1e12 | 2e-17 | 9e-4 | 2e-4 | 5e-4 | 0e0 | 3e-4 | 3e-4 | 2e-3 | 3e-3 |  |
| `c1_pei_n100_alpha1e-12` | 1e14 | 5e-17 | 1e2 !1 | 1e-12 !1 | 1e-16 !1 | 1e-16 | 4e-2 | 4e-2 | 6e-3 !20 | 2e-15 !1 |  |
| `c1_hilbert_n6` | 2e7 | 2e-10 | 3e-10 | 8e-11 | 4e-11 | 2e-10 | 3e-11 | 3e-11 | 2e-10 | 1e-10 |  |
| `c1_hilbert_n8` | 2e10 | 6e-7 | 4e-8 | 1e-8 | 5e-7 | 6e-7 | 7e-7 | 7e-7 | 4e-7 | 9e-7 |  |
| `c1_hilbert_n10` | 2e13 | 5e-4 | 3e-5 | 2e-5 !9 | 7e-6 !9 | 5e-4 | 3e-4 | 3e-4 | 6e-4 | 4e-4 |  |
| `c1_hilbert_n12` | 2e16 | 3e-1 | 1e0 !10 | 3e-5 !10 | 1e-1 !10 | 3e-1 | 7e-1 | 7e-1 | 2e-3 !11 | 6e-5 !11 |  |
| `c1_hilbert_n15` | 3e17 | 6e0 | 1e0 !11 | 2e-4 !11 | 1e0 !11 | NotConverged | 7e0 | LinAlg | 2e-4 !12 | 2e-3 !12 |  |
| `c1_pascal_n6` | 1e5 | 0e0 | 5e-13 | 1e-12 | 2e-12 | 0e0 | 0e0 | 0e0 | 5e-13 | 2e-12 |  |
| `c1_pascal_n8` | 2e7 | 0e0 | 1e-10 | 3e-12 | 4e-10 | 0e0 | 0e0 | 0e0 | 1e-10 | 5e-10 |  |
| `c1_pascal_n10` | 4e9 | 0e0 | 1e-8 | 6e-8 | 2e-8 | 0e0 | 0e0 | 0e0 | 1e-9 | 1e-8 |  |
| `c1_pascal_n12` | 9e11 | 0e0 | 3e-7 | 3e-6 | 6e-6 | 0e0 | 0e0 | 0e0 | 1e-7 | 1e-6 |  |
| `c1_kahan_n30` | 1e5 | 5e-14 | 2e-13 | 4e-13 | 3e-13 | 5e-14 | 3e-13 |  | 3e-13 | 7e-14 |  |
| `c1_kahan_n60` | 2e10 | 5e-10 | 4e-9 | 4e-9 | 1e-9 | 5e-10 | 4e-10 |  | 6e-10 | 8e-7 |  |
| `c1_kahan_n90` | 2e15 | 4e-5 | 1e-5 | 2e0 !89 | 6e-6 | 4e-5 | 1e-5 |  | 2e0 !85 | 2e0 !89 |  |
| `c1_micchelli_fiedler_n10` | 7e1 | 0e0 | 0e0 | 1e-15 | 2e-15 | 5e-32 | 5e-16 |  | 1e-15 | 1e-15 |  |
| `c1_micchelli_fiedler_n50` | 2e3 | 0e0 | 7e-15 | 2e-14 | 2e-14 | 8e-31 | 3e-15 |  | 4e-14 | 4e-14 |  |
| `c1_micchelli_fiedler_n200` | 3e4 | 0e0 | 2e-13 | 1e-13 | 2e-13 | 1e-29 | 1e-14 |  | 7e-14 | 1e-12 |  |
| `c1_micchelli_fiedler_n1000` | 7e5 |  | 2e-12 | 1e-12 | 2e-12 | 1e-28 | 6e-14 |  | 1e-12 | 2e-11 |  |
| `c1_idf2_100x100` | 7e0 | 0e0 | basic, 7e-17 | 8e-14 | 6e-16 |  |  |  | 1e-15 | 3e-15 |  |
| `c1_idf2_200x40` | 2e2 | 0e0 | basic, 6e-18 | 5e-14 | 6e-16 |  |  |  | 5e-15 | 1e-14 | LinAlg |
| `c1_idf2_40x200` | 2e2 | 0e0 | basic, 2e-18 | 9e-14 | 2e-14 |  |  |  | 5e-14 | 2e-13 | LinAlg |
| `c1_idf3_105x95` | 1e0 | 0e0 | basic, 3e-17 | 1e-14 | 4e-16 |  |  |  | 9e-16 | 9e-16 | LinAlg |
| `c1_idf3_95x105` | 1e0 | 0e0 | basic, 0e0 | 3e-14 | 6e-16 |  |  |  | 7e-16 | 4e-15 | LinAlg |
| `c1_ir500r_n100_pow2-20` | 1e13 | 0e0 | 9e-1 !99 | 2e-1 !99 | 2e-1 !99 | 1e-22 | 5e-4 |  | 6e-4 | 1e-3 |  |
| `c1_ir500r_n100_pow2-40` | 1e17 | 4e-1 | 2e-14 !99 | 4e-1 !99 | 4e-1 !99 | NotConverged | 2e0 |  | 4e-1 !99 | 4e-1 !99 |  |
| `c1_ir500c_n100_pow2-20` | 1e13 | 0e0 | 1e-4 | 3e-1 !99 | 3e-1 !99 | 5e-29 | 3e-3 |  | 4e-4 | 3e-4 |  |
| `c1_ir500c_n100_pow2-40` | 1e17 | 0e0 | 1e0 !99 | 1e-1 !99 | 1e-1 !99 | NotConverged | 6e1 |  | 1e-1 !99 | 1e-1 !99 |  |
| `c1_svd_60x40_r25_kappa1e2` | 1e2 |  | basic, 5e-17 | 6e-15 | 2e-15 |  |  |  | 2e-15 | 3e-15 | LinAlg |
| `c1_svd_60x40_r25_kappa1e6` | 1e6 |  | basic, 2e-16 | 1e-10 | 6e-12 |  |  |  | 9e-12 | 5e-12 | LinAlg |
| `c1_svd_60x40_r25_kappa1e10` | 1e10 |  | basic, 2e-16 | 4e-7 | 6e-8 |  |  |  | 2e-8 | 4e-8 | LinAlg |
| `c1_svd_40x60_r25_kappa1e2` | 1e2 |  | basic, 8e-17 | 7e-15 | 3e-15 |  |  |  | 3e-15 | 5e-15 | LinAlg |
| `c1_svd_40x60_r25_kappa1e6` | 1e6 |  | basic, 3e-16 | 3e-11 | 9e-12 |  |  |  | 7e-12 | 2e-11 | LinAlg |
| `c1_svd_40x60_r25_kappa1e10` | 1e10 |  | basic, 2e-16 | 9e-8 | 5e-8 |  |  |  | 2e-8 | 3e-8 | LinAlg |
| `c1_svd_100x100_r60_kappa1e2` | 1e2 |  | basic, 9e-17 | 2e-14 | 3e-15 |  |  |  | 4e-15 | 1e-14 |  |
| `c1_svd_100x100_r60_kappa1e6` | 1e6 |  | basic, 7e-17 | 1e-10 | 3e-11 |  |  |  | 2e-11 | 3e-11 |  |
| `c1_svd_100x100_r60_kappa1e10` | 1e10 |  | basic, 2e-15 | 3e-7 | 8e-8 |  |  |  | 3e-8 | 6e-8 |  |
| `c1_svd_200x120_r80_kappa1e2` | 1e2 |  | basic, 7e-17 | 1e-14 | 3e-15 |  |  |  | 2e-15 | 6e-15 | LinAlg |
| `c1_svd_200x120_r80_kappa1e6` | 1e6 |  | basic, 6e-16 | 8e-11 | 1e-11 |  |  |  | 6e-12 | 7e-12 | LinAlg |
| `c1_svd_200x120_r80_kappa1e10` | 1e10 |  | basic, 2e-16 | 1e-5 | 9e-8 |  |  |  | 3e-8 | 7e-8 | LinAlg |
| `c2_nist_longley` | 5e9 | 5e-16 |  |  | 3e-13 | 5e-16 |  |  | 6e-13 | 6e-13 | 9e-9 |
| `c2_nist_filip` | 2e15 | 2e-8 |  |  | 2e-8 | 2e-8 |  |  | 1e0 !10 | 1e0 !10 | LinAlg |
| `c2_nist_wampler1` | 6e6 | 0e0 | 3e-13 | 4e-13 | 8e-11 | 0e0 |  |  | 2e-10 | 2e-10 | 2e-7 |
| `c2_nist_wampler2` | 6e6 | 8e-16 | 1e-15 | 1e-14 | 3e-16 | 8e-16 |  |  | 6e-15 | 4e-12 | 2e-11 |
| `c2_nist_wampler3` | 6e6 | 0e0 |  |  | 2e-10 | 0e0 |  |  | 2e-10 | 3e-10 | 2e-7 |
| `c2_nist_wampler4` | 6e6 | 0e0 |  |  | 7e-9 | 0e0 |  |  | 8e-10 | 2e-8 | 2e-7 |
| `c2_nist_wampler5` | 6e6 | 0e0 |  |  | 7e-7 | 0e0 |  |  | 3e-8 | 2e-6 | 2e-7 |
| `c2_well1033` | 2e2 | 0e0 |  |  | 4e-15 | 0e0 |  |  | 4e-15 | 2e-14 | 2e-12 |
| `c2_well1033_slice200` | 2e4 | 0e0 |  |  | 3e-14 |  |  |  | 9e-13 | 8e-12 | LinAlg |
| `c2_illc1033` | 2e4 | 0e0 |  |  | 5e-13 | 0e0 |  |  | 2e-13 | 4e-13 | 1e-8 |
| `c2_illc1033_slice200` | 6e5 | 0e0 |  |  | 4e-12 |  |  |  | 1e-11 | 2e-10 | LinAlg |
| `c3_afiro_normal_mu1e-4` | 1e14 | 3e-13 | 8e-14 | 4e-13 | 6e-6 | 3e-13 | 1e-13 | 1e-13 | 9e-4 | 3e-4 |  |
| `c3_afiro_augmented_mu1e-4` | 7e14 | 2e-12 | 7e-12 | 9e-11 | 4e-11 | 2e-12 | 6e-12 |  | 3e-1 !77 | 3e-1 !77 |  |
| `c3_afiro_normal_mu1e-8` | 1e22 | 3e-13 | 4e-13 | 1e-13 | 9e2 | NotConverged | 8e-14 | 8e-14 | 2e-1 !20 | 2e-1 !20 |  |
| `c3_afiro_augmented_mu1e-8` | 7e22 | 6e-9 | 8e-1 !77 | 3e-1 !77 | 3e-1 !77 | 6e-9 | 2e-8 |  | 3e-1 !69 | 3e-1 !69 |  |
| `c3_sc50a_normal_mu1e-4` | 8e15 | 2e-13 | 9e-13 | 6e-13 | 2e-5 | 2e-13 | 4e-12 | 4e-12 | 4e-5 !49 | 5e-5 !49 |  |
| `c3_sc50a_augmented_mu1e-4` | 8e8 | 6e-15 | 3e-15 | 5e-15 | 1e-14 | 7e-15 | 1e-15 |  | 1e-12 | 3e-12 |  |
| `c3_sc50a_normal_mu1e-8` | 8e23 | 2e-12 | 4e-12 | 2e-11 | 1e3 | NotConverged | 8e-12 | 8e-12 | 3e-1 !45 | 3e-1 !45 |  |
| `c3_sc50a_augmented_mu1e-8` | 8e16 | 3e-10 | 3e-10 | 3e-10 | 3e-10 | 3e-10 | 3e-10 |  | 8e-4 !124 | 8e-4 !125 |  |
| `c3_adlittle_normal_mu1e-4` | 6e26 | 2e-12 | 2e-12 | 2e-12 | 8e4 | NotConverged | 2e-12 | 2e-12 | 3e-1 !55 | 3e-1 !55 |  |
| `c3_adlittle_augmented_mu1e-4` | 1e28 | 5e-9 | 5e-2 !193 | 5e-2 !193 | 5e-2 !193 | NotConverged | 9e-9 |  | 1e0 !75 | 1e0 !75 |  |
| `c3_adlittle_normal_mu1e-8` | 6e34 | 1e-12 | 1e-12 | 7e-13 | 1e13 | NotConverged | 3e-12 | 3e-12 | 3e-1 !55 | 3e-1 !55 |  |
| `c3_adlittle_augmented_mu1e-8` | 1e36 | 2e-6 | 3e-1 !179 | 2e-1 !178 | 2e-1 !178 | NotConverged | 4e-5 |  | 1e0 !67 | 1e0 !67 |  |
| `c3_blend_normal_mu1e-4` | 5e11 | 2e-11 | 7e-11 | 2e-10 | 8e-8 | 2e-11 | 4e-11 | 4e-11 | 7e-9 | 1e-9 |  |
| `c3_blend_augmented_mu1e-4` | 6e10 | 3e-16 | 5e-14 | 1e-14 | 5e-14 | 3e-16 | 2e-12 |  | 3e-12 | 2e-9 |  |
| `c3_blend_normal_mu1e-8` | 3e19 | 2e-11 | 5e-11 | 8e-11 | 7e0 | 2e-11 | 8e-11 | 8e-11 | 5e-2 !68 | 5e-2 !68 |  |
| `c3_blend_augmented_mu1e-8` | 3e18 | 3e-12 | 4e-11 | 7e-11 | 6e-10 | 3e-12 | 2e-11 |  | 3e-3 !180 | 3e-3 !180 |  |
| `c3_share2b_normal_mu1e-4` | 2e16 | 5e-11 | 9e-10 | 1e-9 | 3e-8 | 5e-11 | 2e-10 | 2e-10 | 2e-1 !92 | 2e-1 !92 |  |
| `c3_share2b_augmented_mu1e-4` | 3e16 | 1e-13 | 4e-12 | 4e-11 | 6e-11 | 1e-13 | 9e-12 |  | 5e-1 !252 | 5e-1 !252 |  |
| `c3_share2b_normal_mu1e-8` | 2e24 | 8e-11 | 4e-10 | 4e-10 | 1e0 | NotConverged | 3e-10 | 3e-10 | 2e-1 !86 | 2e-1 !86 |  |
| `c3_share2b_augmented_mu1e-8` | 3e24 | 3e-9 | 7e-1 !255 | 5e-1 !253 | 5e-1 !253 | 3e-9 | 2e-7 |  | 1e0 !219 | 1e0 !219 |  |
| `c3_brandy_normal_mu1e-4` | 3e22 | 7e-6 | basic, 4e-14 !192 | 1e0 !190 | 7e6 !190 |  |  |  | 1e0 !139 | 1e0 !139 |  |
| `c3_brandy_augmented_mu1e-4` | 3e21 |  | basic, 8e-22 !491 | 5e-2 !491 | 5e-2 !491 |  |  |  | 5e-2 !459 | 5e-2 !459 |  |
| `c3_brandy_normal_mu1e-8` | 2e30 | 2e-6 | basic, 3e-14 !192 | 1e0 !190 | 7e14 !190 |  |  |  | 1e0 !139 | 1e0 !139 |  |
| `c3_brandy_augmented_mu1e-8` | 3e29 |  | basic, 7e-22 !491 | 5e-2 !491 | 5e-2 !491 |  |  |  | 9e-1 !428 | 9e-1 !426 |  |
| `c3_markowitz_eurostoxx_w264` | 2e4 | 0e0 | basic, 3e-17 | 2e-13 | 6e-15 |  |  |  | 4e-13 | 1e-12 |  |
| `c3_markowitz_ftse_w264` | 4e4 | 0e0 | 4e-15 | 4e-15 | 5e-15 | 2e-33 | 2e-15 |  | 2e-12 | 6e-12 |  |
| `c3_markowitz_ftse_w81` | 5e4 | 0e0 | 6e-16 | 4e-15 | 4e-15 | 3e-32 | 9e-15 |  | 2e-12 | 3e-12 |  |
| `c4_apc_taylor_ashe_full` | 9e0 | 0e0 |  |  | 2e-15 |  |  |  | 2e-16 | 3e-16 | LinAlg |
| `c4_apc_taylor_ashe_corner` | 2e1 | 0e0 |  |  | 3e-16 |  |  |  | 4e-16 | 1e-15 | LinAlg |
| `c4_whittaker_normal_lambda1e2` | 6e2 | 1e-16 | 3e-16 | 1e-15 | 3e-16 | 1e-16 | 3e-16 | 3e-16 | 5e-16 | 3e-15 |  |
| `c4_whittaker_lsq_lambda1e2` | 2e1 | 1e-16 |  |  | 3e-16 | 1e-16 |  |  | 5e-16 | 2e-15 | 3e-16 |
| `c4_whittaker_normal_lambda1e6` | 5e4 | 2e-13 | 9e-13 | 5e-13 | 4e-13 | 2e-13 | 9e-13 | 9e-13 | 1e-12 | 3e-12 |  |
| `c4_whittaker_lsq_lambda1e6` | 2e2 | 6e-17 |  |  | 2e-15 | 1e-16 |  |  | 3e-15 | 2e-15 | 2e-13 |
| `c4_whittaker_normal_lambda1e10` | 7e7 | 2e-10 | 4e-10 | 7e-10 | 6e-10 | 2e-10 | 6e-10 | 6e-10 | 5e-11 | 1e-9 |  |
| `c4_whittaker_lsq_lambda1e10` | 9e3 | 0e0 |  |  | 1e-14 | 6e-19 |  |  | 7e-15 | 1e-13 | 1e-9 |
| `c5_baart_n16` | 8e18 | 3e1 | 2e0 !10 | 2e-2 !10 | 2e-1 !10 | NotConverged | 2e1 |  | 1e-2 !11 | 1e-2 !11 |  |
| `c5_baart_n32` | 2e19 | 4e2 | 3e0 !11 | 3e-2 !10 | 5e-1 !11 | NotConverged | 1e2 |  | 2e-2 !11 | 2e-2 !11 |  |
| `c5_baart_n64` | 5e19 | 7e1 | 7e0 !11 | 3e-2 !11 | 8e-1 !11 | NotConverged | 4e2 |  | 4e-2 !11 | 4e-2 !11 |  |
| `c5_baart_n128` | 1e20 | 3e2 | 2e1 !11 | 6e-2 !11 | 9e-1 !11 | NotConverged | 3e2 |  | 5e-2 !11 | 6e-2 !10 |  |
| `c5_shaw_n16` | 5e11 | 3e-6 | 9e-6 | 4e-7 | 4e-6 | 3e-6 | 2e-5 |  | 2e-6 | 1e-5 |  |
| `c5_shaw_n32` | 1e18 | 9e0 | 2e0 !20 | 7e-4 !19 | 4e-1 !19 | NotConverged | 3e1 |  | 1e-4 !20 | 2e-3 !20 |  |
| `c5_shaw_n64` | 9e18 | 7e1 | 3e0 !21 | 2e-3 !20 | 4e0 !20 | NotConverged | 1e2 |  | 7e-5 !20 | 9e-4 !20 |  |
| `c5_shaw_n128` | 2e20 | 2e2 | 8e0 !21 | 4e-2 !20 | 1e0 !20 | NotConverged | 2e2 |  | 8e-4 !20 | 3e-4 !20 |  |
| `c5_phillips_n16` | 1e3 | 2e-15 | 1e-14 | 3e-14 | 3e-14 | 2e-15 | 1e-14 |  | 3e-14 | 6e-14 |  |
| `c5_phillips_n32` | 3e4 | 2e-13 | 5e-13 | 6e-13 | 4e-13 | 2e-13 | 1e-12 |  | 9e-13 | 2e-12 |  |
| `c5_phillips_n64` | 4e5 | 9e-13 | 1e-11 | 3e-12 | 2e-11 | 9e-13 | 7e-12 |  | 9e-12 | 4e-11 |  |
| `c5_phillips_n128` | 7e6 | 4e-11 | 1e-10 | 1e-10 | 5e-10 | 4e-11 | 1e-10 |  | 4e-10 | 2e-10 |  |
| `c5_gravity_n16` | 2e4 | 1e-13 | 1e-12 | 4e-13 | 2e-12 | 1e-13 | 5e-13 |  | 2e-13 | 1e-13 |  |
| `c5_gravity_n32` | 3e9 | 5e-8 | 2e-7 | 1e-7 | 2e-7 | 5e-8 | 2e-7 |  | 5e-8 | 1e-7 |  |
| `c5_gravity_n64` | 3e17 | 4e0 | 2e0 !51 | 4e-2 !49 | 1e0 !49 | NotConverged | 3e1 |  | 4e-4 !47 | 3e-3 !47 |  |
| `c5_gravity_n128` | 2e19 | 9e1 | 5e0 !54 | 6e-2 !52 | 2e0 !52 | NotConverged | 3e2 |  | 2e-3 !48 | 3e-3 !47 |  |

## Time

Milliseconds, median. Only the problems with at least 100 rows or columns: on the smaller ones the time is that of the Python calls.

| Problem | Size | ABS implicit LX | ABS modified Huang | ABS least squares | ABS least squares, refined | LAPACK LU | LAPACK Cholesky | LAPACK QR with pivoting | LAPACK SVD | normal equations |
|---|---|---|---|---|---|---|---|---|---|---|
| `c1_lauchli_over_n100_eps1e-4` | 101 x 100 | 0.263 | 0.254 | 0.299 | 0.462 |  |  | 0.322 | 0.678 | 0.252 |
| `c1_lauchli_under_n100_eps1e-4` | 100 x 101 | 0.314 | 0.329 | 0.399 | 0.421 |  |  | 0.624 | 0.604 | 0.24 |
| `c1_lauchli_over_n100_eps1e-6` | 101 x 100 | 0.193 | 0.189 | 0.293 | 0.392 |  |  | 0.25 | 0.519 | 0.205 |
| `c1_lauchli_under_n100_eps1e-6` | 100 x 101 | 0.421 | 0.409 | 0.451 | 0.496 |  |  | 0.623 | 0.65 | 0.276 |
| `c1_lauchli_over_n100_eps1e-8` | 101 x 100 | 0.197 | 0.226 | 0.365 | 0.499 |  |  | 0.27 | 0.576 |  |
| `c1_lauchli_under_n100_eps1e-8` | 100 x 101 | 0.353 | 0.362 | 0.375 | 0.492 |  |  | 0.411 | 0.537 |  |
| `c1_lauchli_over_n100_eps1e-10` | 101 x 100 | 0.194 | 0.212 | 0.342 | 0.484 |  |  | 0.273 | 0.597 |  |
| `c1_lauchli_under_n100_eps1e-10` | 100 x 101 | 0.535 | 0.598 | 0.547 | 0.739 |  |  | 0.565 | 0.811 |  |
| `c1_pei_n100_alpha1e-2` | 100 x 100 | 0.28 | 0.285 | 0.282 | 0.388 | 0.204 | 0.152 | 0.3 | 0.531 |  |
| `c1_pei_n100_alpha1e-6` | 100 x 100 | 0.351 | 0.37 | 0.363 | 0.537 | 0.24 | 0.184 | 0.325 | 0.534 |  |
| `c1_pei_n100_alpha1e-10` | 100 x 100 | 0.551 | 0.552 | 0.551 | 0.885 | 0.374 | 0.285 | 0.496 | 0.821 |  |
| `c1_pei_n100_alpha1e-12` | 100 x 100 | 0.17 | 0.146 | 0.081 | 0.856 | 0.311 | 0.188 | 0.333 | 0.575 |  |
| `c1_micchelli_fiedler_n200` | 200 x 200 | 0.967 | 1.98 | 2.08 | 2.38 | 0.729 |  | 1.46 | 4.09 |  |
| `c1_micchelli_fiedler_n1000` | 1000 x 1000 | 42.6 | 386 | 387 | 404 | 28.3 |  | 185 | 311 |  |
| `c1_idf2_100x100` | 100 x 100 | 0.212 | 0.17 | 0.125 |  |  |  | 0.458 | 0.78 |  |
| `c1_idf2_200x40` | 200 x 40 | 0.156 | 0.113 | 0.098 |  |  |  | 0.284 | 0.355 |  |
| `c1_idf2_40x200` | 40 x 200 | 0.301 | 0.154 | 0.133 |  |  |  | 0.398 | 0.389 |  |
| `c1_idf3_105x95` | 105 x 95 | 0.254 | 0.179 | 0.13 |  |  |  | 0.52 | 0.883 |  |
| `c1_idf3_95x105` | 95 x 105 | 0.174 | 0.119 | 0.0999 |  |  |  | 0.347 | 0.599 |  |
| `c1_ir500r_n100_pow2-20` | 100 x 100 | 0.223 | 0.262 | 0.422 | 0.533 | 0.279 |  | 0.338 | 1.29 |  |
| `c1_ir500r_n100_pow2-40` | 100 x 100 | 0.229 | 0.246 | 0.417 |  | 0.302 |  | 0.386 | 1.3 |  |
| `c1_ir500c_n100_pow2-20` | 100 x 100 | 0.215 | 0.265 | 0.442 | 0.502 | 0.294 |  | 0.345 | 1.38 |  |
| `c1_ir500c_n100_pow2-40` | 100 x 100 | 0.223 | 0.256 | 0.392 |  | 0.268 |  | 0.342 | 1.29 |  |
| `c1_svd_100x100_r60_kappa1e2` | 100 x 100 | 0.241 | 0.272 | 0.365 |  |  |  | 0.436 | 0.869 |  |
| `c1_svd_100x100_r60_kappa1e6` | 100 x 100 | 0.363 | 0.457 | 0.576 |  |  |  | 0.487 | 0.816 |  |
| `c1_svd_100x100_r60_kappa1e10` | 100 x 100 | 0.373 | 0.521 | 0.66 |  |  |  | 0.438 | 0.813 |  |
| `c1_svd_200x120_r80_kappa1e2` | 200 x 120 | 0.592 | 0.718 | 1.05 |  |  |  | 1.04 | 2.04 |  |
| `c1_svd_200x120_r80_kappa1e6` | 200 x 120 | 0.627 | 1.21 | 1.29 |  |  |  | 0.888 | 1.7 |  |
| `c1_svd_200x120_r80_kappa1e10` | 200 x 120 | 0.655 | 1.36 | 1.42 |  |  |  | 0.848 | 1.62 |  |
| `c2_well1033` | 1033 x 320 |  |  | 12.4 | 16.2 |  |  | 17.3 | 19.7 | 3.99 |
| `c2_well1033_slice200` | 200 x 126 |  |  | 0.736 |  |  |  | 1.01 | 2.07 |  |
| `c2_illc1033` | 1033 x 320 |  |  | 16 | 19.9 |  |  | 17.4 | 19.4 | 3.91 |
| `c2_illc1033_slice200` | 200 x 126 |  |  | 0.718 |  |  |  | 0.94 | 1.83 |  |
| `c3_sc50a_augmented_mu1e-4` | 128 x 128 | 0.32 | 0.503 | 0.391 | 0.62 | 0.451 |  | 0.734 | 1.95 |  |
| `c3_sc50a_augmented_mu1e-8` | 128 x 128 | 0.431 | 0.636 | 0.614 | 0.97 | 0.636 |  | 1.03 | 2.23 |  |
| `c3_adlittle_augmented_mu1e-4` | 194 x 194 | 0.601 | 1.64 | 2.62 |  | 0.764 |  | 1.47 | 2.92 |  |
| `c3_adlittle_augmented_mu1e-8` | 194 x 194 | 0.582 | 1.03 | 1.87 |  | 0.768 |  | 1.46 | 2.29 |  |
| `c3_blend_augmented_mu1e-4` | 188 x 188 | 0.62 | 1.23 | 1.11 | 1.62 | 0.733 |  | 1.29 | 3.62 |  |
| `c3_blend_augmented_mu1e-8` | 188 x 188 | 0.554 | 1.33 | 1.2 | 1.84 | 0.709 |  | 1.32 | 3.06 |  |
| `c3_share2b_augmented_mu1e-4` | 258 x 258 | 1.18 | 4.04 | 4.03 | 4.61 | 1.25 |  | 2.73 | 6.11 |  |
| `c3_share2b_augmented_mu1e-8` | 258 x 258 | 1.21 | 4.53 | 7.78 | 5.53 | 1.41 |  | 3.03 | 5.84 |  |
| `c3_brandy_normal_mu1e-4` | 220 x 220 | 1.02 | 2.66 | 5.89 |  |  |  | 2.25 | 3.95 |  |
| `c3_brandy_augmented_mu1e-4` | 523 x 523 | 6.94 | 27 | 46.6 |  |  |  | 20.3 | 35.5 |  |
| `c3_brandy_normal_mu1e-8` | 220 x 220 | 1.05 | 2.72 | 6.05 |  |  |  | 2.24 | 4.08 |  |
| `c3_brandy_augmented_mu1e-8` | 523 x 523 | 9.25 | 32.3 | 54.6 |  |  |  | 24.7 | 38.6 |  |
| `c3_markowitz_ftse_w264` | 134 x 134 | 0.338 | 0.499 | 0.483 | 0.7 | 0.49 |  | 0.697 | 2.03 |  |
| `c3_markowitz_ftse_w81` | 145 x 145 | 0.352 | 0.602 | 0.618 | 0.867 | 0.579 |  | 0.809 | 2.27 |  |
| `c4_whittaker_normal_lambda1e2` | 101 x 101 | 0.184 | 0.211 | 0.195 | 0.283 | 0.25 | 0.156 | 0.29 | 1.11 |  |
| `c4_whittaker_lsq_lambda1e2` | 199 x 101 |  |  | 0.421 | 0.511 |  |  | 0.524 | 1.61 | 0.285 |
| `c4_whittaker_normal_lambda1e6` | 101 x 101 | 0.227 | 0.405 | 0.367 | 0.504 | 0.231 | 0.17 | 0.325 | 1.21 |  |
| `c4_whittaker_lsq_lambda1e6` | 199 x 101 |  |  | 0.631 | 0.815 |  |  | 0.598 | 1.71 | 0.31 |
| `c4_whittaker_normal_lambda1e10` | 101 x 101 | 0.233 | 0.431 | 0.422 | 0.535 | 0.224 | 0.153 | 0.324 | 1.19 |  |
| `c4_whittaker_lsq_lambda1e10` | 199 x 101 |  |  | 0.766 | 1.02 |  |  | 0.588 | 1.67 | 0.3 |
| `c5_baart_n128` | 128 x 128 | 0.422 | 0.47 | 0.396 |  | 0.353 |  | 0.695 | 0.955 |  |
| `c5_shaw_n128` | 128 x 128 | 0.478 | 0.573 | 0.476 |  | 0.463 |  | 0.727 | 1.02 |  |
| `c5_phillips_n128` | 128 x 128 | 0.435 | 0.976 | 0.83 | 1.16 | 0.449 |  | 0.687 | 1.76 |  |
| `c5_gravity_n128` | 128 x 128 | 0.504 | 0.743 | 0.849 |  | 0.432 |  | 0.774 | 1.11 |  |

## Constraints added one at a time

The new portfolio after every constraint. *Update* methods start from the Cholesky factor of the covariance matrix, whose time is not counted.

| Problem | Constraints | Method | Total, ms | Last constraint, ms | Largest error | Remarks |
|---|---|---|---|---|---|---|
| `c3_markowitz_eurostoxx_w264` | 38 | ABS stream (update) | 1.76 | 0.0402 | 2e-15 |  |
| `c3_markowitz_eurostoxx_w264` | 38 | SciPy QR (update) | 1.99 | 0.0463 | 3e-15 |  |
| `c3_markowitz_eurostoxx_w264` | 38 | ABS KKT (from scratch) | 4.48 | 0.103 | 5e-14 |  |
| `c3_markowitz_eurostoxx_w264` | 38 | LAPACK LU of the KKT matrix (from scratch) | 0.935 | 0.114 | 3e-15 | LinAlgError at constraint 8 |
| `c3_markowitz_ftse_w264` | 55 | ABS stream (update) | 2.75 | 0.0418 | 2e-15 |  |
| `c3_markowitz_ftse_w264` | 55 | SciPy QR (update) | 3.23 | 0.0558 | 2e-15 |  |
| `c3_markowitz_ftse_w264` | 55 | ABS KKT (from scratch) | 13.9 | 0.207 | 1e-13 |  |
| `c3_markowitz_ftse_w264` | 55 | LAPACK LU of the KKT matrix (from scratch) | 15.8 | 0.421 | 8e-14 |  |
| `c3_markowitz_ftse_w81` | 66 | ABS stream (update) | 4.78 | 0.0523 | 2e-12 |  |
| `c3_markowitz_ftse_w81` | 66 | SciPy QR (update) | 5.02 | 0.0787 | 2e-12 |  |
| `c3_markowitz_ftse_w81` | 66 | ABS KKT (from scratch) | 23.1 | 0.209 | 2e-12 |  |
| `c3_markowitz_ftse_w81` | 66 | LAPACK LU of the KKT matrix (from scratch) | 21.1 | 0.491 | 3e-11 |  |

## Null space

norm_F(A Z) / (norm_F(A) norm_F(Z)), and the dimension when it is wrong.

| Problem | True dimension | ABS | SVD |
|---|---|---|---|
| `c1_lauchli_under_n10_eps1e-4` | 1 | 0e0 | 1e-20 |
| `c1_lauchli_under_n10_eps1e-6` | 1 | 0e0 | 2e-22 |
| `c1_lauchli_under_n10_eps1e-8` | 1 | 0e0 | 2e-24 |
| `c1_lauchli_under_n10_eps1e-10` | 1 | 0e0 | 2e-26 |
| `c1_lauchli_under_n100_eps1e-4` | 1 | 0e0 | 1e-20 |
| `c1_lauchli_under_n100_eps1e-6` | 1 | 0e0 | 1e-22 |
| `c1_lauchli_under_n100_eps1e-8` | 1 | 0e0 | 1e-24 |
| `c1_lauchli_under_n100_eps1e-10` | 1 | 0e0 | 1e-26 |
| `c1_idf2_100x100` | 97 | 4e-17 | 6e-17 |
| `c1_idf2_200x40` | 37 | 4e-17 | 7e-17 |
| `c1_idf2_40x200` | 197 | 6e-18 | 2e-17 |
| `c1_idf3_105x95` | 93 | 2e-17 | 5e-17 |
| `c1_idf3_95x105` | 103 | 2e-17 | 9e-17 |
| `c1_svd_60x40_r25_kappa1e2` | 15 | 5e-17 | 8e-17 |
| `c1_svd_60x40_r25_kappa1e6` | 15 | 1e-16 | 7e-17 |
| `c1_svd_60x40_r25_kappa1e10` | 15 | 2e-16 | 7e-17 |
| `c1_svd_40x60_r25_kappa1e2` | 35 | 6e-17 | 6e-17 |
| `c1_svd_40x60_r25_kappa1e6` | 35 | 5e-16 | 5e-17 |
| `c1_svd_40x60_r25_kappa1e10` | 35 | 9e-17 | 8e-17 |
| `c1_svd_100x100_r60_kappa1e2` | 40 | 9e-17 | 6e-17 |
| `c1_svd_100x100_r60_kappa1e6` | 40 | 3e-16 | 6e-17 |
| `c1_svd_100x100_r60_kappa1e10` | 40 | 2e-15 | 6e-17 |
| `c1_svd_200x120_r80_kappa1e2` | 40 | 1e-16 | 5e-17 |
| `c1_svd_200x120_r80_kappa1e6` | 40 | 3e-16 | 6e-17 |
| `c1_svd_200x120_r80_kappa1e10` | 40 | 4e-16 | 6e-17 |
| `c2_well1033_slice200` | 47 | 2e-17 | 7e-17 |
| `c2_illc1033_slice200` | 47 | 8e-18 | 6e-17 |
| `c3_brandy_normal_mu1e-4` | 27 | 9e-15 !28 | 6e-15 !81 |
| `c3_brandy_augmented_mu1e-4` | 27 | 1e-22 !32 | 3e-15 !64 |
| `c3_brandy_normal_mu1e-8` | 27 | 9e-15 !28 | 6e-15 !81 |
| `c3_brandy_augmented_mu1e-8` | 27 | 1e-30 !32 | 1e-14 !97 |
| `c3_markowitz_eurostoxx_w264` | 1 | 0e0 | 8e-17 |
| `c4_apc_taylor_ashe_full` | 4 | 2e-17 | 8e-17 |
| `c4_apc_taylor_ashe_corner` | 1 | 1e-17 | 7e-16 |

## Integer systems

`abspack.isolve`, checked in integer arithmetic: solution, basis of the null space and rank.

| Problem | Integer solution | Answer | Right | Rounding the real solution works | ms |
|---|---|---|---|---|---|
| `c5_int_aardal_example2` | yes | solution | yes | no | 0.169 |
| `c5_int_aardal_video` | yes | solution | yes | no | 0.163 |
| `c5_int_cuww1` | yes | solution | yes | no | 0.0891 |
| `c5_int_cuww5` | yes | solution | yes | no | 0.152 |
| `c5_int_golpar_raboky_71` | yes | solution | yes | no | 0.129 |
| `c5_int_permanganate_water1879` | yes | solution | yes | yes | 0.103 |
| `c5_int_permanganate_water1` | no | no integer solution | yes | no | 0.131 |
| `c5_int_perchloric_acid` | yes | solution | yes | yes | 0.131 |
| `c5_int_cutting_stock_lot1` | yes | solution | yes | no | 0.202 |
| `c5_int_cutting_stock_lot10` | no | no integer solution | yes | no | 0.135 |
| `c5_int_cash_flow_lot1` | yes | solution | yes | no | 0.212 |
| `c5_int_cash_flow_lot1000` | no | no integer solution | yes | no | 0.137 |
