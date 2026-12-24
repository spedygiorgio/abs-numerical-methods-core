use crate::{check, ffi, require, Error, Matrix, Result};
use std::os::raw::c_char;
use std::ptr::{null_mut, NonNull};

/// A matrix of integers of any size, result of the exact functions.
#[derive(Debug)]
pub struct Integers {
    handle: NonNull<ffi::AbspIntegers>,
    rows: usize,
    cols: usize,
}
// SAFETY: the object is never changed after its creation and has no link with a thread.
unsafe impl Send for Integers {}
// SAFETY: as above; the functions that read it do not write into it.
unsafe impl Sync for Integers {}

impl Integers {
    // SAFETY: p must come from the library and must not be released by others.
    unsafe fn from_raw(p: *mut ffi::AbspIntegers) -> Result<Self> {
        let handle = NonNull::new(p).expect("the library returned a matrix");
        let mut m = Integers { handle, rows: 0, cols: 0 };
        let (mut r, mut c) = (0i64, 0i64);
        check(ffi::absp_integers_size(p, &mut r, &mut c))?;
        m.rows = r as usize;
        m.cols = c as usize;
        Ok(m)
    }
    /// Number of rows.
    pub fn rows(&self) -> usize {
        self.rows
    }
    /// Number of columns.
    pub fn cols(&self) -> usize {
        self.cols
    }
    /// The entries, if they all fit in 64 bits; otherwise `None`, and [`Integers::digits`] reads them.
    pub fn to_i64(&self) -> Option<Matrix<i64>> {
        let mut v = vec![0i64; self.rows * self.cols];
        // SAFETY: v has room for all the entries.
        let status = unsafe { ffi::absp_integers_get(self.handle.as_ptr(), v.as_mut_ptr(), self.rows.max(1) as i64) };
        (status == 0).then(|| Matrix::from_columns(self.rows, self.cols, v))
    }
    /// Entry (i, j) in decimal digits, for any library of large integers.  Panics if it does not exist.
    pub fn digits(&self, i: usize, j: usize) -> String {
        assert!(i < self.rows && j < self.cols, "entry ({i}, {j}) of a {} x {} matrix", self.rows, self.cols);
        let mut length = 0i64;
        // SAFETY: the first call only asks for the length, the second has room for it and the final zero.
        unsafe {
            ffi::absp_integers_text(self.handle.as_ptr(), i as i64, j as i64, null_mut(), 0, &mut length);
            let mut text = vec![0u8; length as usize + 1];
            ffi::absp_integers_text(
                self.handle.as_ptr(),
                i as i64,
                j as i64,
                text.as_mut_ptr() as *mut c_char,
                length + 1,
                null_mut(),
            );
            text.truncate(length as usize);
            String::from_utf8(text).expect("digits")
        }
    }
}
impl Drop for Integers {
    fn drop(&mut self) {
        // SAFETY: created by the library and released only here.
        unsafe { ffi::absp_integers_free(self.handle.as_ptr()) }
    }
}

/// All the integer solutions of `A x = b`: `x + N q` for every integer vector `q`.
#[derive(Debug)]
pub struct IntegerSolution {
    /// One solution, n x 1.
    pub x: Integers,
    /// A basis of the integer null space, n x (n - rank).
    pub null: Integers,
    /// Rank of `A`.
    pub rank: usize,
}
/// Solves `A x = b` in integers, exactly.  Fails with `Incompatible` or `NoIntegerSolution`.
///
/// ```
/// use abspack::{integer_solve, Matrix};
/// let s = integer_solve(&Matrix::from_rows(&[[6i64, 10]]), &[4])?;
/// let x = s.x.to_i64().unwrap();
/// assert_eq!(6 * x[(0, 0)] + 10 * x[(1, 0)], 4);
/// # Ok::<(), abspack::Error>(())
/// ```
pub fn integer_solve(a: &Matrix<i64>, b: &[i64]) -> Result<IntegerSolution> {
    require(b.len() == a.rows(), "b must have one element for each row of A")?;
    let (mut x, mut null, mut rank) = (null_mut(), null_mut(), 0i64);
    // SAFETY: sizes checked above.
    unsafe {
        check(ffi::absp_isolve(
            a.rows() as i64,
            a.cols() as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            0,
            &mut x,
            &mut null,
            &mut rank,
            null_mut(),
        ))?;
        let (x, null) = (Integers::from_raw(x), Integers::from_raw(null));
        Ok(IntegerSolution { x: x?, null: null?, rank: rank as usize })
    }
}

/// Hermite normal form `A U = [L 0]`, with `U` an integer matrix of determinant 1 or -1.
#[derive(Debug)]
pub struct Hermite {
    /// m x rank, unique.
    pub l: Integers,
    /// n x n.
    pub u: Integers,
    /// Row at which each column of `L` starts; their number is the rank.
    pub pivot_rows: Vec<usize>,
}
/// Hermite normal form of an integer matrix, exact.
pub fn hermite(a: &Matrix<i64>) -> Result<Hermite> {
    let (mut l, mut u, mut rank, mut pivots) = (null_mut(), null_mut(), 0i64, vec![0i64; a.rows()]);
    // SAFETY: pivots has room for m numbers.
    unsafe {
        check(ffi::absp_ihermite(
            a.rows() as i64,
            a.cols() as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            0,
            &mut l,
            &mut u,
            &mut rank,
            pivots.as_mut_ptr(),
        ))?;
        let (l, u) = (Integers::from_raw(l), Integers::from_raw(u));
        pivots.truncate(rank as usize);
        Ok(Hermite { l: l?, u: u?, pivot_rows: pivots.into_iter().map(|i| i as usize).collect() })
    }
}

/// All the integer solutions of `A x <= b`: each is written in exactly one way as `X_k - M eta + N q`, with `X_k` a column of `points`,
/// `eta >= 0` and `q` integer vectors.
#[derive(Debug)]
pub struct IntegerInequalities {
    /// n x K, the solutions with the smallest slacks; only one of them if they are more than `max_points`.
    pub points: Integers,
    /// False if `points` contains only one of the K solutions.
    pub complete: bool,
    /// n x m: `A M` is diagonal and positive.
    pub steps: Integers,
    /// A basis of the integer null space, n x (n - m).
    pub null: Integers,
}
/// Solves `A x <= b` in integers, exactly, when the rows of `A` are linearly independent (Esmaeili, Mahdavi-Amiri, Spedicato 2001).
/// There is always a solution.  Fails with `DependentRows`.
pub fn integer_inequalities(a: &Matrix<i64>, b: &[i64], max_points: usize) -> Result<IntegerInequalities> {
    require(b.len() == a.rows(), "b must have one element for each row of A")?;
    let (mut x, mut steps, mut null, mut complete) = (null_mut(), null_mut(), null_mut(), 0);
    // SAFETY: sizes checked above.
    unsafe {
        check(ffi::absp_iinequalities(
            a.rows() as i64,
            a.cols() as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            0,
            max_points.min(i64::MAX as usize) as i64,
            &mut x,
            &mut steps,
            &mut null,
            &mut complete,
        ))?;
        // All three are taken before the first `?`, so that none is lost.
        let (x, steps, null) = (Integers::from_raw(x), Integers::from_raw(steps), Integers::from_raw(null));
        Ok(IntegerInequalities { points: x?, complete: complete != 0, steps: steps?, null: null? })
    }
}

/// Result of [`integer_program`].  The objective and its bound are 1 x 1.
#[derive(Debug)]
pub enum IntegerProgram {
    /// The minimum.
    Optimal {
        /// The point, n x 1.
        x: Integers,
        /// `c'x`.
        value: Integers,
        /// The minimum without the condition that x is integer, rounded up.
        bound: Integers,
    },
    /// The work allowed ended: `x` satisfies the inequalities, but may not be the best.
    Stopped {
        /// The best point found, n x 1.
        x: Integers,
        /// `c'x`.
        value: Integers,
        /// No solution has a smaller `c'x`.
        bound: Integers,
    },
    /// `x + k ray` satisfies the inequalities for every integer `k >= 0`, and `c'ray < 0`.
    Unbounded {
        /// A solution of the inequalities, n x 1.
        x: Integers,
        /// The direction, n x 1.
        ray: Integers,
    },
}
/// Minimises `c'x` subject to `A x <= b`, x integer without sign, exactly, when the rows of `A` are linearly independent.
/// `max_steps = 0` is a default that is enough for `|det A|` up to 2 millions (`abspack.h` says more).  Fails with `DependentRows`.
///
/// ```
/// use abspack::{integer_program, IntegerProgram, Matrix};
/// // maximise x + y with 2 x <= 3, 2 y <= 5
/// let r = integer_program(&[-1, -1], &Matrix::from_rows(&[[2i64, 0], [0, 2]]), &[3, 5], 0)?;
/// let IntegerProgram::Optimal { x, .. } = r else { panic!() };
/// assert_eq!(x.to_i64().unwrap().as_slice(), [1, 2]);
/// # Ok::<(), abspack::Error>(())
/// ```
pub fn integer_program(c: &[i64], a: &Matrix<i64>, b: &[i64], max_steps: usize) -> Result<IntegerProgram> {
    require(b.len() == a.rows(), "b must have one element for each row of A")?;
    require(c.len() == a.cols(), "c must have one element for each column of A")?;
    let (mut x, mut value, mut ray, mut bound) = (null_mut(), null_mut(), null_mut(), null_mut());
    // SAFETY: sizes checked above.  With status 0, 3 and 8 the library returns the objects that are read here.
    unsafe {
        let status = ffi::absp_ilp(
            a.rows() as i64,
            a.cols() as i64,
            c.as_ptr(),
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            max_steps.min(i64::MAX as usize) as i64,
            &mut x,
            &mut value,
            &mut ray,
            &mut bound,
        );
        match status {
            0 | 3 => {
                let (x, value, bound) = (Integers::from_raw(x), Integers::from_raw(value), Integers::from_raw(bound));
                let (x, value, bound) = (x?, value?, bound?);
                Ok(if status == 0 {
                    IntegerProgram::Optimal { x, value, bound }
                } else {
                    IntegerProgram::Stopped { x, value, bound }
                })
            }
            8 => {
                let (x, value, ray) = (Integers::from_raw(x), Integers::from_raw(value), Integers::from_raw(ray));
                drop(value);
                Ok(IntegerProgram::Unbounded { x: x?, ray: ray? })
            }
            _ => Err(Error::from_status(status)),
        }
    }
}
