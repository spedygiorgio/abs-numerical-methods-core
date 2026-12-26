//! ABS (Abaffy-Broyden-Spedicato) methods, from the compiled library ABSPACK 2.
//!
//! One family of methods, which take one equation at a time, for problems that usually need different programs:
//!
//! | Problem | Functions |
//! |---|---|
//! | linear systems of any shape and rank, least squares, null space | [`solve`], [`min_norm`], [`lstsq`], [`lstsq_refined`], [`null_space`] |
//! | equations arriving one at a time, removed or changed | [`Stream`] |
//! | linear and quadratic programming, feasible points with proofs | [`linear_program`], [`kkt`], [`quadratic_program`], [`QpSequence`], [`feasible_point`] |
//! | a general function under linear constraints | [`minimize`], [`minimize_with_gradient`] |
//! | random right-hand side | [`stochastic`] |
//! | sparse matrices and matrices known by their products | [`Sparse`], [`krylov`] |
//! | band matrices, also with full rows and columns at the end or given one row at a time | [`BandShape`] |
//! | nonlinear equations and least squares | [`nonlinear`], [`nonlinear_by_equation`], [`nonlinear_lstsq`] |
//! | minimum of a function of many unknowns with a sparse Hessian, sparse quasi-Newton updates | [`minimize_sparse`], [`Sparse::secant`] |
//! | integer solutions, exact, of any size | [`integer_solve`], [`hermite`], [`integer_inequalities`], [`integer_program`] |
//!
//! ```
//! use abspack::{solve, Matrix};
//! let a = Matrix::from_rows(&[[2.0, 1.0], [1.0, -1.0]]);
//! let s = solve(&a, &[5.0, 1.0])?; // x = 2, y = 1
//! assert_eq!(s.rank, 2);
//! # Ok::<(), abspack::Error>(())
//! ```
//!
//! An underdetermined or rank-deficient system is not an error for an ABS method: the functions return one of the solutions and
//! the rank.  Whoever expects a regular matrix must compare the rank with the number of unknowns.
//!
//! All the functions are safe, check the sizes of their arguments, and never print.  A panic inside a function
//! supplied by the caller crosses the library safely and continues in the caller.
#![warn(missing_docs)]

pub mod ffi;

mod dense;
mod integer;
mod matrix;
mod nonlinear;
mod optimisation;
mod sparse;
mod stream;

pub use dense::*;
pub use integer::*;
pub use matrix::Matrix;
pub use nonlinear::*;
pub use num_complex::{Complex32, Complex64};
pub use optimisation::*;
pub use sparse::*;
pub use stream::*;

use std::ffi::CStr;
use std::fmt;
use std::os::raw::c_int;

/// Why a function has no result to give.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ErrorKind {
    /// Wrong size, or NaN or infinity in the data.
    InvalidArgument,
    /// The equations contradict each other.
    Incompatible,
    /// The minimiser does not exist or is not unique.
    Singular,
    /// The iteration stopped before reaching the tolerance; see [`Error::best`].
    NotConverged,
    /// The matrix is not positive definite.
    NotPositiveDefinite,
    /// There are real solutions, but no integer one.
    NoIntegerSolution,
    /// The objective decreases without limit.
    Unbounded,
    /// The rows of the matrix are linearly dependent, or more than the columns: the method does not apply.
    DependentRows,
    /// Not enough memory.
    NoMemory,
    /// An unexpected failure of the library: please report it.
    Internal,
}

/// An error of the library.
#[derive(Clone, Debug, PartialEq)]
pub struct Error {
    /// What happened.
    pub kind: ErrorKind,
    /// One sentence, in English.
    pub message: String,
    /// The best point found by an iterative method that did not converge; otherwise empty.
    pub best: Vec<f64>,
}
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}
impl std::error::Error for Error {}

/// The result of all the functions of this crate.
pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    fn invalid(message: impl Into<String>) -> Self {
        Error { kind: ErrorKind::InvalidArgument, message: message.into(), best: Vec::new() }
    }
    // Must be called before any other call of the library by this thread.
    fn from_status(status: c_int) -> Self {
        let kind = match status {
            1 => ErrorKind::Incompatible,
            2 => ErrorKind::Singular,
            3 => ErrorKind::NotConverged,
            4 => ErrorKind::NotPositiveDefinite,
            5 => ErrorKind::NoIntegerSolution,
            8 => ErrorKind::Unbounded,
            9 => ErrorKind::DependentRows,
            -1000 => ErrorKind::NoMemory,
            s if s < 0 && s > -1000 => ErrorKind::InvalidArgument,
            _ => ErrorKind::Internal,
        };
        // SAFETY: never NULL, zero-terminated, valid until the next call of this thread.
        let message = unsafe { CStr::from_ptr(ffi::absp_last_error()) }.to_string_lossy().into_owned();
        Error { kind, message, best: Vec::new() }
    }
    fn with_best(mut self, x: Vec<f64>) -> Self {
        if self.kind == ErrorKind::NotConverged {
            self.best = x;
        }
        self
    }
}
fn check(status: c_int) -> Result<()> {
    if status == 0 {
        Ok(())
    } else {
        Err(Error::from_status(status))
    }
}
fn require(ok: bool, message: &str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(Error::invalid(message))
    }
}

// n * n, the size of an array for the library.  In a release build n * n would wrap around to a small number: the library
// would then write outside the array.  A matrix with 0 rows can have any number of columns.
fn square(n: usize) -> Result<usize> {
    n.checked_mul(n).ok_or_else(|| Error {
        kind: ErrorKind::NoMemory,
        message: "the result is too large".into(),
        best: Vec::new(),
    })
}

/// Version of the C++ library, as (major, minor, patch).
pub fn version() -> (u32, u32, u32) {
    // SAFETY: no arguments.
    let v = unsafe { ffi::absp_version() } as u32;
    (v / 10000, v / 100 % 100, v % 100)
}
/// What performs the matrix products: `"external BLAS"` or `"built-in"`.
pub fn blas() -> &'static str {
    // SAFETY: a string constant of the library.
    unsafe { CStr::from_ptr(ffi::absp_blas()) }.to_str().unwrap_or("")
}

/// The tolerances of the linear functions.  `Default` lets the library choose; `abspack.h` gives the values.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tolerances {
    /// An equation is dependent when its new part is smaller than this fraction of its norm.
    pub dependence: Option<f64>,
    /// A dependent equation `a'x = b` holds when its error is at most this fraction of `|b| + ||a|| ||x||`.
    pub residual: Option<f64>,
}
impl Tolerances {
    fn dep(&self) -> f64 {
        self.dependence.unwrap_or(-1.0)
    }
    fn res(&self) -> f64 {
        self.residual.unwrap_or(-1.0)
    }
}
