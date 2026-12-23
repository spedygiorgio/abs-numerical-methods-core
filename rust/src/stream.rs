use crate::{check, ffi, require, square, Matrix, Result, Tolerances};
use std::ptr::{null_mut, NonNull};

/// Which solution a [`Stream`] keeps up to date.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StreamKind {
    /// A basic solution.
    Basic,
    /// The solution of minimum norm.
    MinNorm,
    /// A basic solution, and the equations can be removed or changed.
    Editable,
}

/// A linear system whose equations arrive one at a time.  The solution is always up to date.
///
/// ```
/// use abspack::{Stream, StreamKind};
/// let mut s = Stream::new(StreamKind::MinNorm, 2)?;
/// assert!(s.add(&[1.0, 1.0], 2.0)?);           // new
/// assert!(!s.add(&[2.0, 2.0], 4.0)?);          // already implied
/// assert!(s.add(&[1.0, 1.0], 3.0).is_err());   // contradicts: ignored
/// assert_eq!(s.solution()?.0.len(), 2);
/// # Ok::<(), abspack::Error>(())
/// ```
#[derive(Debug)]
pub struct Stream {
    handle: NonNull<ffi::AbspDstream>,
    n: usize,
}
// SAFETY: the object has no link with the thread that created it.  It is not Sync: one thread at a time.
unsafe impl Send for Stream {}

impl Stream {
    /// No equations, n unknowns, solution 0.
    pub fn new(kind: StreamKind, n: usize) -> Result<Self> {
        Self::with_tolerances(kind, n, Tolerances::default())
    }
    /// [`Stream::new`] with tolerances.
    pub fn with_tolerances(kind: StreamKind, n: usize, tol: Tolerances) -> Result<Self> {
        let mut p = null_mut();
        // SAFETY: p receives the object.
        check(unsafe { ffi::absp_dstream_create(kind as i32, n as i64, tol.dep(), tol.res(), &mut p) })?;
        Ok(Stream { handle: NonNull::new(p).expect("the library returned a stream"), n })
    }
    /// Adds the equation `a'x = beta`.  `true` if it is new, `false` if the previous ones imply it.  If it contradicts them it is
    /// ignored, the error is `Incompatible`, and the stream can still be used.
    pub fn add(&mut self, a: &[f64], beta: f64) -> Result<bool> {
        require(a.len() == self.n, "the equation must have one coefficient for each unknown")?;
        let mut added = 0;
        // SAFETY: a has n elements.
        check(unsafe { ffi::absp_dstream_add(self.handle.as_ptr(), a.as_ptr(), 1, beta, &mut added) })?;
        Ok(added != 0)
    }
    /// The present solution and the number of independent equations.
    pub fn solution(&self) -> Result<(Vec<f64>, usize)> {
        let (mut x, mut rank) = (vec![0.0; self.n], 0i64);
        // SAFETY: x has n elements.
        check(unsafe { ffi::absp_dstream_solution(self.handle.as_ptr(), x.as_mut_ptr(), &mut rank) })?;
        Ok((x, rank as usize))
    }
    /// Number of independent equations.
    pub fn rank(&self) -> Result<usize> {
        self.solution().map(|s| s.1)
    }
    /// A basis of the null space of the equations, by columns.
    pub fn null_space(&self) -> Result<Matrix<f64>> {
        let free = self.n - self.rank()?;
        let mut z = vec![0.0; square(self.n)?];
        // SAFETY: z has room for n x n numbers.
        check(unsafe { ffi::absp_dstream_nullspace(self.handle.as_ptr(), z.as_mut_ptr(), self.n.max(1) as i64) })?;
        z.truncate(self.n * free);
        Ok(Matrix::from_columns(self.n, free, z))
    }
    /// [`StreamKind::Editable`] only: removes equation i, counted from 0 among those accepted as new.
    pub fn remove(&mut self, i: usize) -> Result<()> {
        // SAFETY: the library checks i.
        check(unsafe { ffi::absp_dstream_remove(self.handle.as_ptr(), i as i64) })
    }
    /// [`StreamKind::Editable`] only: changes the matrix of the equations held to `A + u v'`.  Returns the number of an equation that
    /// has become dependent and was therefore removed.
    pub fn rank_one(&mut self, u: &[f64], v: &[f64]) -> Result<Option<usize>> {
        require(
            u.len() == self.rank()? && v.len() == self.n,
            "u needs one element for each equation held, v one for each unknown",
        )?;
        let mut removed = -1i64;
        // SAFETY: sizes checked above.
        check(unsafe { ffi::absp_dstream_rank_one(self.handle.as_ptr(), u.as_ptr(), v.as_ptr(), &mut removed) })?;
        Ok(usize::try_from(removed).ok())
    }
    /// [`StreamKind::Editable`] only: new right-hand sides, one for each equation held.
    pub fn set_rhs(&mut self, b: &[f64]) -> Result<()> {
        require(b.len() == self.rank()?, "b needs one element for each equation held")?;
        // SAFETY: size checked above.
        check(unsafe { ffi::absp_dstream_set_rhs(self.handle.as_ptr(), b.as_ptr()) })
    }
}
impl Drop for Stream {
    fn drop(&mut self) {
        // SAFETY: created by the library and released only here.
        unsafe { ffi::absp_dstream_free(self.handle.as_ptr()) }
    }
}
