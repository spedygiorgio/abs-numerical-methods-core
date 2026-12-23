use crate::{check, ffi, require, Matrix, Result};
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
