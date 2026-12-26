// Sparse matrices and iterative methods.
use crate::nonlinear::Guard;
use crate::{check, ffi, require, Error, Kkt, Result, Solution, Tolerances};
use std::os::raw::{c_int, c_void};
use std::ptr::{null, null_mut};

/// A sparse matrix by rows (CSR), counting from 0.
#[derive(Clone, Debug, PartialEq)]
pub struct Sparse {
    rows: usize,
    cols: usize,
    row_ptr: Vec<i64>,
    col: Vec<i64>,
    val: Vec<f64>,
}
impl Sparse {
    /// From the three arrays: the entries of row i are those from `row_ptr[i]` to `row_ptr[i + 1] - 1`.  Entries with the same row
    /// and column are added.
    pub fn new(cols: usize, row_ptr: Vec<i64>, col: Vec<i64>, val: Vec<f64>) -> Result<Self> {
        require(
            row_ptr.first() == Some(&0) && row_ptr.windows(2).all(|w| w[0] <= w[1]),
            "row_ptr must start from 0 and not decrease",
        )?;
        require(
            *row_ptr.last().unwrap() as usize == col.len() && col.len() == val.len(),
            "col and val must have as many elements as the last of row_ptr",
        )?;
        require(col.iter().all(|&j| j >= 0 && (j as usize) < cols), "a column does not exist")?;
        Ok(Sparse { rows: row_ptr.len() - 1, cols, row_ptr, col, val })
    }
    /// From entries (row, column, value) in any order.
    pub fn from_triplets(rows: usize, cols: usize, entries: &[(usize, usize, f64)]) -> Result<Self> {
        require(entries.iter().all(|e| e.0 < rows && e.1 < cols), "an entry is outside the matrix")?;
        let mut sorted = entries.to_vec();
        sorted.sort_by_key(|e| (e.0, e.1));
        let mut row_ptr = vec![0i64; rows + 1];
        for e in &sorted {
            row_ptr[e.0 + 1] += 1;
        }
        for i in 0..rows {
            row_ptr[i + 1] += row_ptr[i];
        }
        Self::new(cols, row_ptr, sorted.iter().map(|e| e.1 as i64).collect(), sorted.iter().map(|e| e.2).collect())
    }
    /// Number of rows.
    pub fn rows(&self) -> usize {
        self.rows
    }
    /// Number of columns.
    pub fn cols(&self) -> usize {
        self.cols
    }
    /// `A x`.  Panics if x has not one element for each column.
    pub fn times(&self, x: &[f64]) -> Vec<f64> {
        assert_eq!(x.len(), self.cols);
        let row = |i: usize| self.row_ptr[i] as usize..self.row_ptr[i + 1] as usize;
        (0..self.rows).map(|i| row(i).map(|k| self.val[k] * x[self.col[k] as usize]).sum()).collect()
    }

    /// Solves `A x = b` for any shape and rank, by the implicit LX algorithm on sparse rows.  Meant for rectangular or
    /// rank-deficient matrices of moderate size: for large square ones a sparse LU is much faster.
    pub fn solve(&self, b: &[f64], tol: Tolerances) -> Result<Solution<f64>> {
        require(b.len() == self.rows, "b must have one element for each row")?;
        let (mut x, mut rank) = (vec![0.0; self.cols], 0i64);
        // SAFETY: the arrays were checked by new().
        let status = unsafe {
            ffi::absp_dsparse_solve(
                self.rows as i64,
                self.cols as i64,
                self.row_ptr.as_ptr(),
                self.col.as_ptr(),
                self.val.as_ptr(),
                b.as_ptr(),
                0,
                tol.dep(),
                tol.res(),
                x.as_mut_ptr(),
                &mut rank,
                null_mut(),
            )
        };
        match check(status) {
            Ok(()) => Ok(Solution { x, rank: rank as usize }),
            Err(e) => Err(e.with_best(x)),
        }
    }
    /// Minimises `||A x - b||` by orthogonal transformations, for a matrix whose rows have their non-zeros close together (bands,
    /// splines).  Any shape and rank: of all the solutions, the one of minimum norm.  Also returns `||A x - b||`.
    pub fn lstsq(&self, b: &[f64], tol: Tolerances) -> Result<(Solution<f64>, f64)> {
        require(b.len() == self.rows, "b must have one element for each row")?;
        let (mut x, mut rank, mut residual) = (vec![0.0; self.cols], 0i64, 0.0);
        // SAFETY: the arrays were checked by new().
        check(unsafe {
            ffi::absp_dsparse_lstsq(
                self.rows as i64,
                self.cols as i64,
                self.row_ptr.as_ptr(),
                self.col.as_ptr(),
                self.val.as_ptr(),
                b.as_ptr(),
                tol.dep(),
                x.as_mut_ptr(),
                &mut residual,
                &mut rank,
            )
        })?;
        Ok((Solution { x, rank: rank as usize }, residual))
    }
    /// The solution of `A x = b` of minimum norm, by orthogonal transformations, for a matrix whose columns have their non-zeros
    /// close together (bands, differences).  Any shape and rank.
    pub fn min_norm(&self, b: &[f64], tol: Tolerances) -> Result<Solution<f64>> {
        require(b.len() == self.rows, "b must have one element for each row")?;
        let (mut x, mut rank) = (vec![0.0; self.cols], 0i64);
        // SAFETY: the arrays were checked by new().
        check(unsafe {
            ffi::absp_dsparse_minnorm(
                self.rows as i64,
                self.cols as i64,
                self.row_ptr.as_ptr(),
                self.col.as_ptr(),
                self.val.as_ptr(),
                b.as_ptr(),
                tol.dep(),
                tol.res(),
                x.as_mut_ptr(),
                null_mut(),
                &mut rank,
            )
        })?;
        Ok(Solution { x, rank: rank as usize })
    }
    /// Solves `A x = b`, or the least-squares problem, by an iterative method.
    pub fn krylov(&self, method: Krylov, b: &[f64], opt: KrylovOptions) -> Result<Iterative> {
        require(b.len() == self.rows, "b must have one element for each row")?;
        let mut r = Iterative { x: vec![0.0; self.cols], iterations: 0, residual: 0.0 };
        let mut it = 0i64;
        // SAFETY: the arrays were checked by new().
        let status = unsafe {
            ffi::absp_dsparse_krylov(
                method as c_int,
                self.rows as i64,
                self.cols as i64,
                self.row_ptr.as_ptr(),
                self.col.as_ptr(),
                self.val.as_ptr(),
                b.as_ptr(),
                opt.tol,
                opt.max_iter as i64,
                opt.restart,
                r.x.as_mut_ptr(),
                &mut it,
                &mut r.residual,
                null_mut(),
            )
        };
        r.iterations = it as usize;
        match check(status) {
            Ok(()) => Ok(r),
            Err(e) => Err(e.with_best(r.x)),
        }
    }
    /// Minimises `1/2 p'G p - g'p` subject to `C p = c`, with `G` = self sparse and few constraints, by conjugate gradients
    /// projected on the constraints.  `tol <= 0` means 1e-10, `max_iter = 0` means n.
    pub fn kkt(&self, g: &[f64], c_matrix: &Sparse, c: &[f64], tol: f64, max_iter: usize) -> Result<Kkt> {
        let (n, k) = (g.len(), c.len());
        require(self.rows == n && self.cols == n, "G must be n x n, with n the length of g")?;
        require(c_matrix.rows == k && c_matrix.cols == n, "C must have one row for each element of c and n columns")?;
        let (mut p, mut lambda, mut rank) = (vec![0.0; n], vec![0.0; k], 0i64);
        // SAFETY: sizes checked above.
        let status = unsafe {
            ffi::absp_dsparse_kkt(
                n as i64,
                k as i64,
                self.row_ptr.as_ptr(),
                self.col.as_ptr(),
                self.val.as_ptr(),
                g.as_ptr(),
                c_matrix.row_ptr.as_ptr(),
                c_matrix.col.as_ptr(),
                c_matrix.val.as_ptr(),
                c.as_ptr(),
                tol,
                -1.0,
                max_iter as i64,
                p.as_mut_ptr(),
                lambda.as_mut_ptr(),
                &mut rank,
                null_mut(),
            )
        };
        match check(status) {
            Ok(()) => Ok(Kkt { p, lambda, rank: rank as usize }),
            Err(e) => Err(e.with_best(p)),
        }
    }
    /// Quasi-Newton update: a matrix `B` with the same pattern as this one and `B d = y`.  The stored elements may change, also
    /// those equal to zero, except where `fixed` (in the order of `val`) is true; the others stay zero.  The symmetric methods
    /// need both triangles, equal, and satisfy the equation whenever it is possible if the diagonal is stored and free.
    ///
    /// Fails with `Incompatible` if a row cannot satisfy its equation, `NotPositiveDefinite` if [`Secant::Definite`] finds no
    /// matrix (there is none if `d'y <= 0`), `InvalidArgument` also if an entry is repeated.
    pub fn secant(&self, method: Secant, fixed: Option<&[bool]>, d: &[f64], y: &[f64]) -> Result<Sparse> {
        require(d.len() == self.cols && y.len() == self.rows, "d and y must have the sizes of the matrix")?;
        require(fixed.map_or(true, |f| f.len() == self.val.len()), "fixed must have one element for each entry")?;
        let fixed: Option<Vec<c_int>> = fixed.map(|f| f.iter().map(|&t| t as c_int).collect());
        let mut new = self.clone();
        // SAFETY: the arrays were checked by new(), the other sizes above.
        let status = unsafe {
            ffi::absp_dsparse_secant(
                method as c_int,
                self.rows as i64,
                self.cols as i64,
                self.row_ptr.as_ptr(),
                self.col.as_ptr(),
                self.val.as_ptr(),
                fixed.as_ref().map_or(null(), |f| f.as_ptr()),
                d.as_ptr(),
                y.as_ptr(),
                new.val.as_mut_ptr(),
                null_mut(),
            )
        };
        check(status)?;
        Ok(new)
    }
    pub(crate) fn pattern(&self) -> (&[i64], &[i64]) {
        (&self.row_ptr, &self.col)
    }
}

/// Methods of [`Sparse::secant`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Secant {
    /// Symmetric, one row after the other by an explicit formula (Spedicato, Zhao 1993).
    #[default]
    Explicit = 0,
    /// Symmetric, the nearest to the old matrix (Marwil, Toint).
    LeastChange = 1,
    /// Not symmetric, any shape (Schubert).
    General = 2,
    /// Symmetric positive definite.
    Definite = 3,
}

/// The iterative methods.  The ABS forms are equal in exact arithmetic, lose less accuracy on ill-conditioned problems, and store
/// two vectors for each iteration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Krylov {
    /// `A` symmetric positive definite.
    Cg = 0,
    /// `A` square.
    Gmres = 1,
    /// Any shape, least squares.
    Lsqr = 2,
    /// Any shape, compatible system, minimum norm.
    Craig = 3,
    /// ABS form of `Cg`.
    AbsCg = 4,
    /// ABS form of `Gmres`.
    AbsGmres = 5,
    /// ABS form of `Lsqr`.
    AbsLsqr = 6,
    /// ABS form of `Craig`.
    AbsCraig = 7,
    /// `A` symmetric, also indefinite.
    Fridman = 8,
    /// `A` square, two products with the matrix and no stored vectors.
    Bicg = 9,
}
/// Options of the iterative methods; `Default` leaves the choice to the library.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct KrylovOptions {
    /// Relative residual required; 0 means 1e-8.
    pub tol: f64,
    /// 0 means 2 n (2 max(m, n) for the two Craig).
    pub max_iter: usize,
    /// Iterations after which the stored vectors are forgotten; 0 means never.  `abspack.h` has the details for `Cg` and `Craig`.
    pub restart: i64,
}
/// Result of an iterative method that converged.
#[derive(Clone, Debug, PartialEq)]
pub struct Iterative {
    /// The solution.
    pub x: Vec<f64>,
    /// Iterations.
    pub iterations: usize,
    /// Relative residual (of the normal equations for least squares), computed again from `x`.
    pub residual: f64,
}

type ProductFn<'a> = dyn FnMut(bool, &[f64], &mut [f64]) + 'a;
struct Operator<'a> {
    f: &'a mut ProductFn<'a>,
    m: usize,
    n: usize,
    guard: Guard,
}
unsafe extern "C" fn product(transposed: c_int, x: *const f64, y: *mut f64, data: *mut c_void) -> c_int {
    // SAFETY: data is the Operator below, alive during the call; the library passes arrays of these sizes.
    let op = &mut *(data as *mut Operator<'_>);
    let t = transposed != 0;
    let (nx, ny) = if t { (op.m, op.n) } else { (op.n, op.m) };
    let (x, y) = (std::slice::from_raw_parts(x, nx), std::slice::from_raw_parts_mut(y, ny));
    y.fill(0.0);
    let f = &mut op.f;
    op.guard.run(|| f(t, x, y))
}
/// As [`Sparse::krylov`], for an m x n matrix known by its products: `product(transposed, x, y)` writes `A x`, or `A'x`, into `y`.
/// The transposed product is never asked for by `Cg`, `Gmres`, `AbsCg` and `Fridman`.
pub fn krylov(
    method: Krylov, m: usize, n: usize, mut product_fn: impl FnMut(bool, &[f64], &mut [f64]), b: &[f64], opt: KrylovOptions,
) -> Result<Iterative> {
    require(m > 0 && n > 0, "the matrix must have at least one row and one column")?;
    require(b.len() == m, "b must have one element for each row")?;
    let mut op = Operator { f: &mut product_fn, m, n, guard: Guard::default() };
    let mut r = Iterative { x: vec![0.0; n], iterations: 0, residual: 0.0 };
    let mut it = 0i64;
    // SAFETY: `product` receives `op`, which outlives the call; b and x have the sizes declared.
    let status = unsafe {
        ffi::absp_dkrylov(
            method as c_int,
            m as i64,
            n as i64,
            product,
            &mut op as *mut Operator<'_> as *mut c_void,
            b.as_ptr(),
            opt.tol,
            opt.max_iter as i64,
            opt.restart,
            r.x.as_mut_ptr(),
            &mut it,
            &mut r.residual,
            null_mut(),
        )
    };
    let error = if status == 0 { None } else { Some(Error::from_status(status)) };
    op.guard.resume();
    r.iterations = it as usize;
    match error {
        None => Ok(r),
        Some(e) => Err(e.with_best(r.x)),
    }
}

/// The shape of a bordered band matrix: the last `border_rows` rows and the last `border_cols` columns are full, the rest has `kl`
/// diagonals below the main one and `ku` above.  Both can be larger than the matrix.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BandShape {
    /// Rows, the full ones included.
    pub rows: usize,
    /// Columns, the full ones included.
    pub cols: usize,
    /// Diagonals below the main one.
    pub kl: usize,
    /// Diagonals above the main one.
    pub ku: usize,
    /// Full rows at the end.
    pub border_rows: usize,
    /// Full columns at the end.
    pub border_cols: usize,
}
struct Rows<'a> {
    f: &'a mut (dyn FnMut(usize, &mut [f64]) + 'a),
    n: usize,
    guard: Guard,
}
unsafe extern "C" fn band_row(i: i64, a: *mut f64, data: *mut c_void) -> c_int {
    // SAFETY: data is the Rows below, alive during the call; the library passes an array of n elements.
    let rows = &mut *(data as *mut Rows<'_>);
    let a = std::slice::from_raw_parts_mut(a, rows.n);
    let f = &mut rows.f;
    rows.guard.run(|| f(i as usize, a))
}
impl BandShape {
    /// Solves `A x = b` for any rank, by the implicit LX algorithm with a moving window.  `band` is stored as in LAPACK, by columns:
    /// element (i, j) at `ku + i - j + j (kl + ku + 1)`.  `last_cols` has the full columns, without the full rows; `last_rows` the full
    /// rows, all their elements; both by columns, empty if there are none.
    pub fn solve(&self, band: &[f64], last_cols: &[f64], last_rows: &[f64], b: &[f64], tol: Tolerances) -> Result<Solution<f64>> {
        require(self.border_rows <= self.rows && self.border_cols <= self.cols, "the border is larger than the matrix")?;
        let (m, n, ld) = (self.rows - self.border_rows, self.cols - self.border_cols, self.kl + self.ku + 1);
        require(band.len() == ld * n, "band must have kl + ku + 1 elements for each column")?;
        require(last_cols.len() == m * self.border_cols, "last_cols has the wrong size")?;
        require(last_rows.len() == self.border_rows * self.cols, "last_rows has the wrong size")?;
        require(b.len() == self.rows, "b must have one element for each row")?;
        let (mut x, mut rank) = (vec![0.0; self.cols], 0i64);
        // SAFETY: sizes checked above.
        let status = unsafe {
            ffi::absp_dbanded_solve(
                self.rows as i64,
                self.cols as i64,
                self.kl as i64,
                self.ku as i64,
                self.border_rows as i64,
                self.border_cols as i64,
                band.as_ptr(),
                ld as i64,
                last_cols.as_ptr(),
                m.max(1) as i64,
                last_rows.as_ptr(),
                self.border_rows.max(1) as i64,
                b.as_ptr(),
                tol.dep(),
                tol.res(),
                x.as_mut_ptr(),
                &mut rank,
            )
        };
        match check(status) {
            Ok(()) => Ok(Solution { x, rank: rank as usize }),
            Err(e) => Err(e.with_best(x)),
        }
    }
    /// The same with the rows supplied one at a time and never stored, except the full ones: `row(i, a)` writes the elements of row
    /// i in `a`, at the place of their column.  Meant for matrices full below the diagonal (`kl = rows`) with few diagonals above.
    pub fn solve_rows(&self, mut row: impl FnMut(usize, &mut [f64]), b: &[f64], tol: Tolerances) -> Result<Solution<f64>> {
        require(b.len() == self.rows, "b must have one element for each row")?;
        let mut rows = Rows { f: &mut row, n: self.cols, guard: Guard::default() };
        let (mut x, mut rank) = (vec![0.0; self.cols], 0i64);
        // SAFETY: `band_row` receives `rows`, which outlives the call; b and x have the sizes declared.
        let status = unsafe {
            ffi::absp_dbanded_rows(
                self.rows as i64,
                self.cols as i64,
                self.kl as i64,
                self.ku as i64,
                self.border_rows as i64,
                self.border_cols as i64,
                band_row,
                &mut rows as *mut Rows<'_> as *mut c_void,
                b.as_ptr(),
                tol.dep(),
                tol.res(),
                x.as_mut_ptr(),
                &mut rank,
            )
        };
        rows.guard.resume();
        check(status)?;
        Ok(Solution { x, rank: rank as usize })
    }
}
