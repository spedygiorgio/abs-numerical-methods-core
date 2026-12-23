// Linear systems, least squares, null spaces, for the four types of number.
use crate::{check, ffi, require, square, Matrix, Result, Tolerances};
use num_complex::{Complex32, Complex64};
use std::os::raw::c_int;

mod sealed {
    use super::*;
    pub type Solve<T> = unsafe fn(i64, i64, i64, *const T, i64, *const T, i64, f64, f64, *mut T, i64, *mut i64) -> c_int;
    pub type Lstsq<T> = unsafe fn(i64, i64, i64, *const T, i64, *const T, i64, f64, *mut T, i64, *mut i64) -> c_int;
    pub type Null<T> = unsafe fn(i64, i64, *const T, i64, f64, *mut T, i64, *mut i64) -> c_int;
    pub trait Functions: Copy + 'static {
        const ZERO: Self;
        const SOLVE: Solve<Self>;
        const MIN_NORM: Solve<Self>;
        const LSTSQ: Lstsq<Self>;
        const NULL: Null<Self>;
    }
}
use sealed::Functions;

/// The types of number: `f32`, `f64`, [`Complex32`] and [`Complex64`].
pub trait Scalar: Functions {}

// num_complex::Complex<R> is #[repr(C)] { re: R, im: R }: the pairs of the C interface.
macro_rules! scalar {
    ($t:ty, $r:ty, $zero:expr, $solve:ident, $minnorm:ident, $lstsq:ident, $null:ident) => {
        impl Functions for $t {
            const ZERO: Self = $zero;
            const SOLVE: sealed::Solve<Self> = |m, n, k, a, lda, b, ldb, d, r, x, ldx, rank| unsafe {
                ffi::$solve(m, n, k, a as *const $r, lda, b as *const $r, ldb, d, r, x as *mut $r, ldx, rank)
            };
            const MIN_NORM: sealed::Solve<Self> = |m, n, k, a, lda, b, ldb, d, r, x, ldx, rank| unsafe {
                ffi::$minnorm(m, n, k, a as *const $r, lda, b as *const $r, ldb, d, r, x as *mut $r, ldx, rank)
            };
            const LSTSQ: sealed::Lstsq<Self> = |m, n, k, a, lda, b, ldb, d, x, ldx, rank| unsafe {
                ffi::$lstsq(m, n, k, a as *const $r, lda, b as *const $r, ldb, d, x as *mut $r, ldx, rank)
            };
            const NULL: sealed::Null<Self> =
                |m, n, a, lda, d, z, ldz, rank| unsafe { ffi::$null(m, n, a as *const $r, lda, d, z as *mut $r, ldz, rank) };
        }
        impl Scalar for $t {}
    };
}
scalar!(f32, f32, 0.0, absp_ssolve, absp_sminnorm, absp_slstsq, absp_snullspace);
scalar!(f64, f64, 0.0, absp_dsolve, absp_dminnorm, absp_dlstsq, absp_dnullspace);
scalar!(Complex32, f32, Complex32 { re: 0.0, im: 0.0 }, absp_csolve, absp_cminnorm, absp_clstsq, absp_cnullspace);
scalar!(Complex64, f64, Complex64 { re: 0.0, im: 0.0 }, absp_zsolve, absp_zminnorm, absp_zlstsq, absp_znullspace);

/// Solution of a linear system or least-squares problem.
#[derive(Clone, Debug, PartialEq)]
pub struct Solution<T> {
    /// The solution; with several right-hand sides, one after the other.
    pub x: Vec<T>,
    /// Numerical rank of the matrix.
    pub rank: usize,
}

// The number of right-hand sides: b holds them one after the other.
pub(crate) fn right_hand_sides<T>(m: usize, b: &[T]) -> Result<usize> {
    if m == 0 {
        require(b.is_empty(), "b must have as many elements as A has rows")?;
        return Ok(1);
    }
    require(b.len() % m == 0, "the length of b must be the number of rows of A, or a multiple of it")?;
    Ok(b.len() / m)
}

fn system<T: Scalar>(f: sealed::Solve<T>, a: &Matrix<T>, b: &[T], tol: Tolerances) -> Result<Solution<T>> {
    let (m, n, k) = (a.rows(), a.cols(), right_hand_sides(a.rows(), b)?);
    let mut x = vec![T::ZERO; n * k];
    let mut rank = 0i64;
    // SAFETY: the sizes of a, b and x are those declared.
    check(unsafe {
        f(
            m as i64,
            n as i64,
            k as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            a.ld(),
            tol.dep(),
            tol.res(),
            x.as_mut_ptr(),
            n.max(1) as i64,
            &mut rank,
        )
    })?;
    Ok(Solution { x, rank: rank as usize })
}

/// Solves `A x = b` for `A` of any shape and rank, by the implicit LX algorithm.  When there are many solutions, `x` is a
/// basic one, with at least n - rank zeros.  `b` may contain several right-hand sides, one after the other.
///
/// Fails with [`ErrorKind::Incompatible`](crate::ErrorKind) if there is no solution: use [`lstsq`] for a best fit.
pub fn solve<T: Scalar>(a: &Matrix<T>, b: &[T]) -> Result<Solution<T>> {
    solve_with(a, b, Tolerances::default())
}
/// [`solve`] with tolerances.
pub fn solve_with<T: Scalar>(a: &Matrix<T>, b: &[T], tol: Tolerances) -> Result<Solution<T>> {
    system(T::SOLVE, a, b, tol)
}
/// As [`solve`], but `x` is the solution of minimum Euclidean norm (modified Huang algorithm).
pub fn min_norm<T: Scalar>(a: &Matrix<T>, b: &[T]) -> Result<Solution<T>> {
    min_norm_with(a, b, Tolerances::default())
}
/// [`min_norm`] with tolerances.
pub fn min_norm_with<T: Scalar>(a: &Matrix<T>, b: &[T], tol: Tolerances) -> Result<Solution<T>> {
    system(T::MIN_NORM, a, b, tol)
}
/// Minimises `||A x - b||`, any shape and rank; of minimum norm when the minimiser is not unique.
pub fn lstsq<T: Scalar>(a: &Matrix<T>, b: &[T]) -> Result<Solution<T>> {
    lstsq_with(a, b, Tolerances::default())
}
/// [`lstsq`] with tolerances (only `dependence` is used; it refers to the columns of `A`).
pub fn lstsq_with<T: Scalar>(a: &Matrix<T>, b: &[T], tol: Tolerances) -> Result<Solution<T>> {
    let (m, n, k) = (a.rows(), a.cols(), right_hand_sides(a.rows(), b)?);
    let mut x = vec![T::ZERO; n * k];
    let mut rank = 0i64;
    // SAFETY: the sizes of a, b and x are those declared.
    check(unsafe {
        T::LSTSQ(
            m as i64,
            n as i64,
            k as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            a.ld(),
            tol.dep(),
            x.as_mut_ptr(),
            n.max(1) as i64,
            &mut rank,
        )
    })?;
    Ok(Solution { x, rank: rank as usize })
}

/// Result of [`lstsq_refined`].
#[derive(Clone, Debug, PartialEq)]
pub struct Refined {
    /// The solution; with several right-hand sides, one after the other.
    pub x: Vec<f64>,
    /// For each right-hand side, an estimate of the relative error before the refinement.
    pub change: Vec<f64>,
}
/// Least squares for `A` of full rank, correct to about 15 digits for the numbers given, up to a condition number of
/// about 1e14.
///
/// Fails with `NotConverged` if the rank is not full or the matrix too ill conditioned; `best` is then the ordinary solution.
pub fn lstsq_refined(a: &Matrix<f64>, b: &[f64]) -> Result<Refined> {
    let (m, n, k) = (a.rows(), a.cols(), right_hand_sides(a.rows(), b)?);
    let (mut x, mut change) = (vec![0.0; n * k], vec![0.0; k]);
    // SAFETY: the sizes of a, b, x and change are those declared.
    let status = unsafe {
        ffi::absp_dlstsq_refined(
            m as i64,
            n as i64,
            k as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            a.ld(),
            -1.0,
            x.as_mut_ptr(),
            n.max(1) as i64,
            std::ptr::null_mut(),
            change.as_mut_ptr(),
        )
    };
    match check(status) {
        Ok(()) => Ok(Refined { x, change }),
        Err(e) => Err(e.with_best(x)),
    }
}

/// A basis of the null space of `A`: the columns of a matrix `Z` with `A Z = 0`, n x (n - rank).  It is not orthogonal.
pub fn null_space<T: Scalar>(a: &Matrix<T>) -> Result<Matrix<T>> {
    null_space_with(a, Tolerances::default())
}
/// [`null_space`] with tolerances (only `dependence` is used).
pub fn null_space_with<T: Scalar>(a: &Matrix<T>, tol: Tolerances) -> Result<Matrix<T>> {
    let n = a.cols();
    let mut z = vec![T::ZERO; square(n)?];
    let mut rank = 0i64;
    // SAFETY: z has room for n x n numbers.
    check(unsafe {
        T::NULL(a.rows() as i64, n as i64, a.as_slice().as_ptr(), a.ld(), tol.dep(), z.as_mut_ptr(), n.max(1) as i64, &mut rank)
    })?;
    let free = n - rank as usize;
    z.truncate(n * free);
    Ok(Matrix::from_columns(n, free, z))
}
