// Linear and quadratic programming, feasible points, random right-hand side.
use crate::{check, ffi, require, square, Error, Matrix, Result, Tolerances};
use std::ptr::{null, null_mut, NonNull};

/// Linear constraints `A x = b`, `C x <= d`.  Either part may be missing (a matrix with 0 rows and n columns).
#[derive(Clone, Copy, Debug)]
pub struct Constraints<'a> {
    /// Matrix of the equations.
    pub a: &'a Matrix<f64>,
    /// Their right-hand sides.
    pub b: &'a [f64],
    /// Matrix of the inequalities.
    pub c: &'a Matrix<f64>,
    /// Their upper limits.
    pub d: &'a [f64],
}
impl Constraints<'_> {
    pub(crate) fn check(&self, n: usize) -> Result<()> {
        require(self.a.cols() == n && self.c.cols() == n, "A and C must have one column for each unknown")?;
        require(
            self.b.len() == self.a.rows() && self.d.len() == self.c.rows(),
            "b and d must have one element for each row of A and C",
        )
    }
}

/// Result of [`kkt`].
#[derive(Clone, Debug, PartialEq)]
pub struct Kkt {
    /// The minimiser.
    pub p: Vec<f64>,
    /// The multipliers: `G p + C' lambda = g`.
    pub lambda: Vec<f64>,
    /// Rank of `C`.
    pub rank: usize,
}
/// Minimises `1/2 p'G p - g'p` subject to `C p = c`, `G` symmetric.
///
/// Fails with `Incompatible` if the constraints contradict each other, `Singular` if `G` is singular on the null space of `C`.
pub fn kkt(g_matrix: &Matrix<f64>, g: &[f64], c_matrix: &Matrix<f64>, c: &[f64], tol: Tolerances) -> Result<Kkt> {
    let (n, k) = (g.len(), c.len());
    require(g_matrix.rows() == n && g_matrix.cols() == n, "G must be n x n, with n the length of g")?;
    require(c_matrix.rows() == k && c_matrix.cols() == n, "C must have one row for each element of c and n columns")?;
    let (mut p, mut lambda, mut rank) = (vec![0.0; n], vec![0.0; k], 0i64);
    // SAFETY: sizes checked above.
    check(unsafe {
        ffi::absp_dkkt(
            n as i64,
            k as i64,
            g_matrix.as_slice().as_ptr(),
            g_matrix.ld(),
            g.as_ptr(),
            c_matrix.as_slice().as_ptr(),
            c_matrix.ld(),
            c.as_ptr(),
            tol.dep(),
            tol.res(),
            p.as_mut_ptr(),
            lambda.as_mut_ptr(),
            &mut rank,
        )
    })?;
    Ok(Kkt { p, lambda, rank: rank as usize })
}

/// The three possible answers of [`linear_program`], each with its proof.
#[derive(Clone, Debug, PartialEq)]
pub enum LinearProgram {
    /// A minimum exists.
    Optimal {
        /// The minimiser.
        x: Vec<f64>,
        /// The multipliers of the equations.
        y: Vec<f64>,
        /// `c'x`.
        objective: f64,
    },
    /// No point satisfies the constraints.  With `g = A'y` and `s` the sum of `u_j max(g_j, 0)`: `b'y - s = 1`, while a solution
    /// would give `b'y <= s`.
    Infeasible {
        /// The proof.
        y: Vec<f64>,
    },
    /// The objective decreases without limit along `ray`: `A ray = 0`, `ray >= 0`, `c'ray = -1`.
    Unbounded {
        /// The proof.
        ray: Vec<f64>,
    },
}
/// Minimises `c'x` subject to `A x = b`, `0 <= x <= upper` (`None`: no upper bounds; single ones may be infinite), by an
/// interior point method with relative tolerance 1e-8.
pub fn linear_program(a: &Matrix<f64>, b: &[f64], c: &[f64], upper: Option<&[f64]>) -> Result<LinearProgram> {
    let (m, n) = (a.rows(), a.cols());
    require(
        b.len() == m && c.len() == n && upper.map_or(true, |u| u.len() == n),
        "b must have m elements, c and the upper bounds n",
    )?;
    let (mut x, mut y, mut objective) = (vec![0.0; n], vec![0.0; m], 0.0);
    // SAFETY: sizes checked above.
    let status = unsafe {
        ffi::absp_dlp(
            m as i64,
            n as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            c.as_ptr(),
            upper.map_or(null(), |u| u.as_ptr()),
            0.0,
            0,
            x.as_mut_ptr(),
            y.as_mut_ptr(),
            &mut objective,
            null_mut(),
        )
    };
    match status {
        0 => Ok(LinearProgram::Optimal { x, y, objective }),
        1 => Ok(LinearProgram::Infeasible { y }),
        8 => Ok(LinearProgram::Unbounded { ray: x }),
        s => Err(Error::from_status(s).with_best(x)),
    }
}

/// Result of [`quadratic_program`]: `G x + A'y + C'z = g`, `z >= 0`, and `z_i = 0` where `C x < d`.
#[derive(Clone, Debug, PartialEq)]
pub struct QuadraticProgram {
    /// The minimiser.
    pub x: Vec<f64>,
    /// Multipliers of the equations.
    pub y: Vec<f64>,
    /// Multipliers of the inequalities.
    pub z: Vec<f64>,
}
/// Minimises `1/2 x'G x - g'x`, `G` symmetric positive definite, under linear constraints, by a dual active-set method.
/// With `G = I` and `g = x0` the result is the feasible point nearest to `x0`.
///
/// Fails with `Incompatible` if no point satisfies the constraints ([`feasible_point`] gives a proof), `NotPositiveDefinite`.
pub fn quadratic_program(g_matrix: &Matrix<f64>, g: &[f64], constraints: Constraints<'_>) -> Result<QuadraticProgram> {
    let n = g.len();
    constraints.check(n)?;
    require(g_matrix.rows() == n && g_matrix.cols() == n, "G must be n x n, with n the length of g")?;
    let Constraints { a, b, c, d } = constraints;
    let (mut x, mut y, mut z) = (vec![0.0; n], vec![0.0; b.len()], vec![0.0; d.len()]);
    // SAFETY: sizes checked above.
    let status = unsafe {
        ffi::absp_dqp(
            n as i64,
            b.len() as i64,
            d.len() as i64,
            g_matrix.as_slice().as_ptr(),
            g_matrix.ld(),
            g.as_ptr(),
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            c.as_slice().as_ptr(),
            c.ld(),
            d.as_ptr(),
            0.0,
            -1.0,
            0,
            x.as_mut_ptr(),
            y.as_mut_ptr(),
            z.as_mut_ptr(),
            null_mut(),
        )
    };
    match check(status) {
        Ok(()) => Ok(QuadraticProgram { x, y, z }),
        Err(e) => Err(e.with_best(x)),
    }
}

/// Quadratic programs with the same `G`, `A` and `C`, while `g`, `b` and `d` change.  Each one starts from the constraints active at
/// the solution before, which saves most of the work when the programs are similar.
///
/// ```
/// use abspack::{Matrix, QpSequence};
/// let eye = Matrix::from_rows(&[[1.0, 0.0], [0.0, 1.0]]);
/// let c = Matrix::from_rows(&[[1.0, 1.0]]);
/// let mut q = QpSequence::new(&eye, &Matrix::from_columns(0, 2, vec![]), &c)?;   // no equations, x1 + x2 <= d
/// assert!((q.solve(&[1.0, 1.0], &[], &[1.0])?.x[0] - 0.5).abs() < 1e-12);
/// assert!((q.solve(&[1.0, 1.0], &[], &[3.0])?.x[0] - 1.0).abs() < 1e-12);
/// # Ok::<(), abspack::Error>(())
/// ```
#[derive(Debug)]
pub struct QpSequence {
    handle: NonNull<ffi::AbspDqpSequence>,
    n: usize,
    m: usize,
    k: usize,
}
// SAFETY: the object has no link with the thread that created it.  It is not Sync: one thread at a time.
unsafe impl Send for QpSequence {}

impl QpSequence {
    /// The matrices, which are copied.  `a` and `c` need as many columns as `G`, also when they have no rows.
    /// Fails with `NotPositiveDefinite`.
    pub fn new(g_matrix: &Matrix<f64>, a: &Matrix<f64>, c: &Matrix<f64>) -> Result<Self> {
        let n = g_matrix.rows();
        require(g_matrix.cols() == n && a.cols() == n && c.cols() == n, "G must be n x n, A and C must have n columns")?;
        let mut p = null_mut();
        // SAFETY: sizes checked above; p receives the object.
        check(unsafe {
            ffi::absp_dqp_create(
                n as i64,
                a.rows() as i64,
                c.rows() as i64,
                g_matrix.as_slice().as_ptr(),
                g_matrix.ld(),
                a.as_slice().as_ptr(),
                a.ld(),
                c.as_slice().as_ptr(),
                c.ld(),
                0.0,
                -1.0,
                0,
                &mut p,
            )
        })?;
        Ok(QpSequence { handle: NonNull::new(p).expect("the library returned a sequence"), n, m: a.rows(), k: c.rows() })
    }
    /// The program with these data, as in [`quadratic_program`].  After an error the sequence can still be used.
    pub fn solve(&mut self, g: &[f64], b: &[f64], d: &[f64]) -> Result<QuadraticProgram> {
        require(
            g.len() == self.n && b.len() == self.m && d.len() == self.k,
            "g needs one element for each unknown, b and d one for each constraint",
        )?;
        let (mut x, mut y, mut z) = (vec![0.0; self.n], vec![0.0; self.m], vec![0.0; self.k]);
        // SAFETY: sizes checked above.
        let status = unsafe {
            ffi::absp_dqp_next(
                self.handle.as_ptr(),
                g.as_ptr(),
                b.as_ptr(),
                d.as_ptr(),
                x.as_mut_ptr(),
                y.as_mut_ptr(),
                z.as_mut_ptr(),
                null_mut(),
            )
        };
        match check(status) {
            Ok(()) => Ok(QuadraticProgram { x, y, z }),
            Err(e) => Err(e.with_best(x)),
        }
    }
}
impl Drop for QpSequence {
    fn drop(&mut self) {
        // SAFETY: created by the library and released only here.
        unsafe { ffi::absp_dqp_free(self.handle.as_ptr()) }
    }
}

/// The answer of [`feasible_point`].
#[derive(Clone, Debug, PartialEq)]
pub enum Feasibility {
    /// A point that satisfies the constraints.
    Point(Vec<f64>),
    /// There is none, and this proves it: `A'y + C'z = 0`, `z >= 0`, `b'y + d'z = -1`.
    Impossible {
        /// Multipliers of the equations.
        y: Vec<f64>,
        /// Multipliers of the inequalities.
        z: Vec<f64>,
    },
}
/// A point that satisfies the constraints, or a proof that there is none.  Fails with `NotConverged` if it cannot decide.
pub fn feasible_point(constraints: Constraints<'_>) -> Result<Feasibility> {
    let n = constraints.a.cols();
    constraints.check(n)?;
    let Constraints { a, b, c, d } = constraints;
    let (mut x, mut y, mut z) = (vec![0.0; n], vec![0.0; b.len()], vec![0.0; d.len()]);
    // SAFETY: sizes checked above.
    let status = unsafe {
        ffi::absp_dfeasible(
            n as i64,
            b.len() as i64,
            d.len() as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b.as_ptr(),
            c.as_slice().as_ptr(),
            c.ld(),
            d.as_ptr(),
            0.0,
            -1.0,
            0,
            x.as_mut_ptr(),
            y.as_mut_ptr(),
            z.as_mut_ptr(),
            null_mut(),
        )
    };
    match status {
        0 => Ok(Feasibility::Point(x)),
        1 => Ok(Feasibility::Impossible { y, z }),
        s => Err(Error::from_status(s).with_best(x)),
    }
}

/// Which solution [`stochastic`] computes when there are many.
#[derive(Clone, Copy, Debug)]
pub enum Prior<'a> {
    /// The one of smallest total variance.
    MinVariance,
    /// The normal law with this mean and covariance, conditioned on `A x = b`.
    Conditional(&'a [f64], &'a Matrix<f64>),
}
/// Result of [`stochastic`].
#[derive(Clone, Debug, PartialEq)]
pub struct Stochastic {
    /// Mean of the solution.
    pub mean: Vec<f64>,
    /// Its covariance.
    pub covariance: Matrix<f64>,
    /// Rank of `A`.
    pub rank: usize,
}
/// Mean and covariance of the solution of `A x = b`, when `b` is random with the given mean and covariance (`None`: constant).
pub fn stochastic(a: &Matrix<f64>, b_mean: &[f64], b_covariance: Option<&Matrix<f64>>, prior: Prior<'_>) -> Result<Stochastic> {
    let (m, n) = (a.rows(), a.cols());
    let is_square = |c: &Matrix<f64>, k: usize| c.rows() == k && c.cols() == k;
    require(
        b_mean.len() == m && b_covariance.map_or(true, |c| is_square(c, m)),
        "the law of b must have the size of the rows of A",
    )?;
    let (kind, x1, x1_cov, ld) = match prior {
        Prior::MinVariance => (0, null(), null(), 1),
        Prior::Conditional(mean, cov) => {
            require(mean.len() == n && is_square(cov, n), "the prior must have the size of the columns of A")?;
            (1, mean.as_ptr(), cov.as_slice().as_ptr(), cov.ld())
        }
    };
    let (mut mean, mut cov, mut rank) = (vec![0.0; n], vec![0.0; square(n)?], 0i64);
    // SAFETY: sizes checked above; NULL is accepted where it is passed.
    check(unsafe {
        ffi::absp_dstochastic(
            kind,
            m as i64,
            n as i64,
            a.as_slice().as_ptr(),
            a.ld(),
            b_mean.as_ptr(),
            b_covariance.map_or(null(), |c| c.as_slice().as_ptr()),
            a.ld(),
            x1,
            x1_cov,
            ld,
            -1.0,
            -1.0,
            -1.0,
            mean.as_mut_ptr(),
            cov.as_mut_ptr(),
            n.max(1) as i64,
            null_mut(),
            n.max(1) as i64,
            &mut rank,
        )
    })?;
    Ok(Stochastic { mean, covariance: Matrix::from_columns(n, n, cov), rank: rank as usize })
}
