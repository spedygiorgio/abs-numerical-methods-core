//! The C interface, `cpp/include/abspack.h`, declared by hand.  That file documents every argument.
//!
//! The safe functions of this crate cover all of it; this module is public for those who want to avoid copies.
#![allow(clippy::too_many_arguments, missing_docs)]
use std::os::raw::{c_char, c_int, c_void};

pub type Int = i64;
/// Opaque: a stream of equations.
#[repr(C)]
pub struct AbspDstream {
    _private: [u8; 0],
}
/// Opaque: a sequence of quadratic programs.
#[repr(C)]
pub struct AbspDqpSequence {
    _private: [u8; 0],
}
/// Opaque: a matrix of integers of any size.
#[repr(C)]
pub struct AbspIntegers {
    _private: [u8; 0],
}
pub type Product = unsafe extern "C" fn(c_int, *const f64, *mut f64, *mut c_void) -> c_int;
pub type Row = unsafe extern "C" fn(Int, *mut f64, *mut c_void) -> c_int;
pub type Equations = unsafe extern "C" fn(Int, *const f64, *mut f64, *mut c_void) -> c_int;
pub type Residuals = unsafe extern "C" fn(*const f64, *const f64, *mut f64, *mut c_void) -> c_int;
pub type Objective = unsafe extern "C" fn(*const f64, *mut f64, *mut f64, *mut c_void) -> c_int;

// The four functions that exist for every type of number.  Complex numbers are pairs, hence the real type R.
macro_rules! family {
    ($r:ty, $solve:ident, $minnorm:ident, $lstsq:ident, $nullspace:ident) => {
        extern "C" {
            pub fn $solve(
                m: Int, n: Int, nrhs: Int, a: *const $r, lda: Int, b: *const $r, ldb: Int, dep_tol: f64, res_tol: f64,
                x: *mut $r, ldx: Int, rank: *mut Int,
            ) -> c_int;
            pub fn $minnorm(
                m: Int, n: Int, nrhs: Int, a: *const $r, lda: Int, b: *const $r, ldb: Int, dep_tol: f64, res_tol: f64,
                x: *mut $r, ldx: Int, rank: *mut Int,
            ) -> c_int;
            pub fn $lstsq(
                m: Int, n: Int, nrhs: Int, a: *const $r, lda: Int, b: *const $r, ldb: Int, dep_tol: f64, x: *mut $r, ldx: Int,
                rank: *mut Int,
            ) -> c_int;
            pub fn $nullspace(
                m: Int, n: Int, a: *const $r, lda: Int, dep_tol: f64, z: *mut $r, ldz: Int, rank: *mut Int,
            ) -> c_int;
        }
    };
}
family!(f32, absp_ssolve, absp_sminnorm, absp_slstsq, absp_snullspace);
family!(f64, absp_dsolve, absp_dminnorm, absp_dlstsq, absp_dnullspace);
family!(f32, absp_csolve, absp_cminnorm, absp_clstsq, absp_cnullspace);
family!(f64, absp_zsolve, absp_zminnorm, absp_zlstsq, absp_znullspace);

extern "C" {
    pub fn absp_version() -> c_int;
    pub fn absp_blas() -> *const c_char;
    pub fn absp_status_string(status: c_int) -> *const c_char;
    pub fn absp_last_error() -> *const c_char;

    pub fn absp_dlstsq_refined(
        m: Int, n: Int, nrhs: Int, a: *const f64, lda: Int, b: *const f64, ldb: Int, dep_tol: f64, x: *mut f64, ldx: Int,
        rank: *mut Int, change: *mut f64,
    ) -> c_int;
    pub fn absp_dkkt(
        n: Int, k: Int, g_matrix: *const f64, ldg: Int, g: *const f64, c_matrix: *const f64, ldc: Int, c: *const f64,
        dep_tol: f64, res_tol: f64, p: *mut f64, lambda: *mut f64, rank: *mut Int,
    ) -> c_int;
    pub fn absp_dlp(
        m: Int, n: Int, a: *const f64, lda: Int, b: *const f64, c: *const f64, u: *const f64, tol: f64, max_iter: Int,
        x: *mut f64, y: *mut f64, objective: *mut f64, iterations: *mut Int,
    ) -> c_int;
    pub fn absp_dqp(
        n: Int, m: Int, k: Int, g_matrix: *const f64, ldg: Int, g: *const f64, a: *const f64, lda: Int, b: *const f64,
        c: *const f64, ldc: Int, d: *const f64, tol: f64, dep_tol: f64, max_iter: Int, x: *mut f64, y: *mut f64, z: *mut f64,
        iterations: *mut Int,
    ) -> c_int;
    pub fn absp_dqp_create(
        n: Int, m: Int, k: Int, g_matrix: *const f64, ldg: Int, a: *const f64, lda: Int, c: *const f64, ldc: Int, tol: f64,
        dep_tol: f64, max_iter: Int, sequence: *mut *mut AbspDqpSequence,
    ) -> c_int;
    pub fn absp_dqp_next(
        sequence: *mut AbspDqpSequence, g: *const f64, b: *const f64, d: *const f64, x: *mut f64, y: *mut f64, z: *mut f64,
        iterations: *mut Int,
    ) -> c_int;
    pub fn absp_dqp_free(sequence: *mut AbspDqpSequence);
    pub fn absp_dfeasible(
        n: Int, m: Int, k: Int, a: *const f64, lda: Int, b: *const f64, c: *const f64, ldc: Int, d: *const f64, tol: f64,
        dep_tol: f64, max_iter: Int, x: *mut f64, y: *mut f64, z: *mut f64, violation: *mut f64,
    ) -> c_int;
    pub fn absp_dstochastic(
        kind: c_int, m: Int, n: Int, a: *const f64, lda: Int, b_mean: *const f64, b_cov: *const f64, ldb_cov: Int,
        x1_mean: *const f64, x1_cov: *const f64, ldx1_cov: Int, dep_tol: f64, res_tol: f64, sd_tol: f64, x: *mut f64,
        x_cov: *mut f64, ldx_cov: Int, g: *mut f64, ldg: Int, rank: *mut Int,
    ) -> c_int;

    pub fn absp_dstream_create(kind: c_int, n: Int, dep_tol: f64, res_tol: f64, stream: *mut *mut AbspDstream) -> c_int;
    pub fn absp_dstream_add(stream: *mut AbspDstream, a: *const f64, inca: Int, beta: f64, added: *mut c_int) -> c_int;
    pub fn absp_dstream_solution(stream: *const AbspDstream, x: *mut f64, rank: *mut Int) -> c_int;
    pub fn absp_dstream_nullspace(stream: *const AbspDstream, z: *mut f64, ldz: Int) -> c_int;
    pub fn absp_dstream_remove(stream: *mut AbspDstream, i: Int) -> c_int;
    pub fn absp_dstream_rank_one(stream: *mut AbspDstream, u: *const f64, v: *const f64, removed: *mut Int) -> c_int;
    pub fn absp_dstream_set_rhs(stream: *mut AbspDstream, b: *const f64) -> c_int;
    pub fn absp_dstream_free(stream: *mut AbspDstream);

    pub fn absp_dsparse_solve(
        m: Int, n: Int, row_ptr: *const Int, col: *const Int, val: *const f64, b: *const f64, pivoting: c_int, dep_tol: f64,
        res_tol: f64, x: *mut f64, rank: *mut Int, entries: *mut Int,
    ) -> c_int;
    pub fn absp_dbanded_solve(
        m: Int, n: Int, kl: Int, ku: Int, border_rows: Int, border_cols: Int, ab: *const f64, ldab: Int, last_cols: *const f64,
        ldc: Int, last_rows: *const f64, ldr: Int, b: *const f64, dep_tol: f64, res_tol: f64, x: *mut f64, rank: *mut Int,
    ) -> c_int;
    pub fn absp_dbanded_rows(
        m: Int, n: Int, kl: Int, ku: Int, border_rows: Int, border_cols: Int, row: Row, data: *mut c_void, b: *const f64,
        dep_tol: f64, res_tol: f64, x: *mut f64, rank: *mut Int,
    ) -> c_int;
    pub fn absp_dsparse_lstsq(
        m: Int, n: Int, row_ptr: *const Int, col: *const Int, val: *const f64, b: *const f64, dep_tol: f64, x: *mut f64,
        residual: *mut f64, rank: *mut Int,
    ) -> c_int;
    pub fn absp_dsparse_minnorm(
        m: Int, n: Int, row_ptr: *const Int, col: *const Int, val: *const f64, b: *const f64, dep_tol: f64, res_tol: f64,
        x: *mut f64, residual: *mut f64, rank: *mut Int,
    ) -> c_int;
    pub fn absp_dsparse_krylov(
        method: c_int, m: Int, n: Int, row_ptr: *const Int, col: *const Int, val: *const f64, b: *const f64, tol: f64,
        max_iter: Int, restart: Int, x: *mut f64, iterations: *mut Int, residual: *mut f64, history: *mut f64,
    ) -> c_int;
    pub fn absp_dkrylov(
        method: c_int, m: Int, n: Int, product: Product, data: *mut c_void, b: *const f64, tol: f64, max_iter: Int, restart: Int,
        x: *mut f64, iterations: *mut Int, residual: *mut f64, history: *mut f64,
    ) -> c_int;
    pub fn absp_dsparse_kkt(
        n: Int, k: Int, g_row_ptr: *const Int, g_col: *const Int, g_val: *const f64, g: *const f64, c_row_ptr: *const Int,
        c_col: *const Int, c_val: *const f64, c: *const f64, tol: f64, dep_tol: f64, max_iter: Int, p: *mut f64,
        lambda: *mut f64, rank: *mut Int, iterations: *mut Int,
    ) -> c_int;

    pub fn absp_dnonlinear(
        method: c_int, n: Int, whole: c_int, f: Equations, jacobian: Option<Equations>, data: *mut c_void, x0: *const f64,
        safeguards: c_int, tol: f64, max_iter: Int, x: *mut f64, fnorm: *mut f64, iterations: *mut Int, evaluations: *mut Int,
    ) -> c_int;
    pub fn absp_dnonlinear_lstsq(
        method: c_int, m: Int, n: Int, f: Residuals, derivatives: c_int, data: *mut c_void, x0: *const f64, tol: f64,
        max_iter: Int, x: *mut f64, sum_squares: *mut f64, iterations: *mut Int, evaluations: *mut Int,
    ) -> c_int;
    pub fn absp_dminimize(
        n: Int, m: Int, k: Int, f: Objective, derivatives: c_int, data: *mut c_void, a: *const f64, lda: Int, b: *const f64,
        c: *const f64, ldc: Int, d: *const f64, x0: *const f64, tol: f64, max_iter: Int, x: *mut f64, y: *mut f64, z: *mut f64,
        value: *mut f64, iterations: *mut Int, evaluations: *mut Int,
    ) -> c_int;
    pub fn absp_dsparse_secant(
        method: c_int, m: Int, n: Int, row_ptr: *const Int, col: *const Int, val: *const f64, fixed: *const c_int, d: *const f64,
        y: *const f64, new_val: *mut f64, failed: *mut Int,
    ) -> c_int;
    pub fn absp_dsparse_minimize(
        method: c_int, n: Int, row_ptr: *const Int, col: *const Int, f: Objective, data: *mut c_void, x0: *const f64, tol: f64,
        max_iter: Int, x: *mut f64, value: *mut f64, gradient: *mut f64, iterations: *mut Int, evaluations: *mut Int,
    ) -> c_int;

    pub fn absp_isolve(
        m: Int, n: Int, a: *const i64, lda: Int, b: *const i64, reduction: c_int, x: *mut *mut AbspIntegers,
        null: *mut *mut AbspIntegers, rank: *mut Int, equation: *mut Int,
    ) -> c_int;
    pub fn absp_ihermite(
        m: Int, n: Int, a: *const i64, lda: Int, reduction: c_int, l: *mut *mut AbspIntegers, u: *mut *mut AbspIntegers,
        rank: *mut Int, pivot_rows: *mut Int,
    ) -> c_int;
    pub fn absp_iinequalities(
        m: Int, n: Int, a: *const i64, lda: Int, b: *const i64, reduction: c_int, max_points: Int, x: *mut *mut AbspIntegers,
        steps: *mut *mut AbspIntegers, null: *mut *mut AbspIntegers, complete: *mut c_int,
    ) -> c_int;
    pub fn absp_ilp(
        m: Int, n: Int, c: *const i64, a: *const i64, lda: Int, b: *const i64, max_steps: Int, x: *mut *mut AbspIntegers,
        value: *mut *mut AbspIntegers, ray: *mut *mut AbspIntegers, bound: *mut *mut AbspIntegers,
    ) -> c_int;
    pub fn absp_integers_size(m: *const AbspIntegers, rows: *mut Int, columns: *mut Int) -> c_int;
    pub fn absp_integers_get(m: *const AbspIntegers, v: *mut i64, ldv: Int) -> c_int;
    pub fn absp_integers_text(m: *const AbspIntegers, i: Int, j: Int, text: *mut c_char, size: Int, length: *mut Int) -> c_int;
    pub fn absp_integers_free(m: *mut AbspIntegers);
}
