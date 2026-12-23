// Nonlinear equations and least squares, and the care needed by the functions of the caller.
use crate::{ffi, require, Error, Result};
use std::any::Any;
use std::os::raw::{c_int, c_void};
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};

/// A panic must not cross the C++ code: it is stopped here, the library is asked to return, and the panic goes on in the
/// function that called the library.
#[derive(Default)]
pub(crate) struct Guard(Option<Box<dyn Any + Send>>);
impl Guard {
    pub(crate) fn run(&mut self, f: impl FnOnce()) -> c_int {
        match catch_unwind(AssertUnwindSafe(f)) {
            Ok(()) => 0,
            Err(panic) => {
                self.0 = Some(panic);
                1
            }
        }
    }
    pub(crate) fn resume(self) {
        if let Some(panic) = self.0 {
            resume_unwind(panic)
        }
    }
}

/// Methods for nonlinear equations.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Method {
    /// Nonlinear implicit LU (Brown).
    #[default]
    ImplicitLu = 0,
    /// Nonlinear Huang (Brent).
    Huang = 1,
    /// Newton, for comparison.
    Newton = 2,
    /// Quasi-Newton ABS: one Jacobian at the start, then corrections.
    QuasiNewton = 3,
}
/// Options of [`nonlinear`] and [`nonlinear_by_equation`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NonlinearOptions {
    /// The method.
    pub method: Method,
    /// Order the equations by nonlinearity and shorten the steps so that the error decreases (recommended).
    pub safeguards: bool,
    /// Solved when all the `|f_i(x)|` are at most this; 0 means 1e-10.  An absolute value.
    pub tol: f64,
    /// 0 means 100.
    pub max_iter: usize,
}
impl Default for NonlinearOptions {
    fn default() -> Self {
        NonlinearOptions { method: Method::default(), safeguards: true, tol: 0.0, max_iter: 0 }
    }
}
/// Result of the nonlinear functions.
#[derive(Clone, Debug, PartialEq)]
pub struct Nonlinear {
    /// The solution.
    pub x: Vec<f64>,
    /// Largest `|f_i(x)|`; for least squares the sum of the squares.
    pub value: f64,
    /// Iterations.
    pub iterations: usize,
    /// Calls of the function.
    pub evaluations: usize,
}

type Whole<'a> = dyn FnMut(&[f64], &mut [f64]) + 'a;
type Single<'a> = dyn FnMut(usize, &[f64]) -> f64 + 'a;
enum System<'a> {
    Whole(&'a mut Whole<'a>, Option<&'a mut Whole<'a>>),
    Single(&'a mut Single<'a>),
}
struct Equations<'a> {
    system: System<'a>,
    n: usize,
    guard: Guard,
}
unsafe extern "C" fn equations(i: i64, x: *const f64, out: *mut f64, data: *mut c_void) -> c_int {
    // SAFETY: data is the Equations of run(); x has n elements, out one if i >= 0, otherwise n.
    let e = &mut *(data as *mut Equations<'_>);
    let x = std::slice::from_raw_parts(x, e.n);
    let (system, n) = (&mut e.system, e.n);
    e.guard.run(|| match system {
        System::Whole(f, _) => f(x, std::slice::from_raw_parts_mut(out, n)),
        System::Single(f) => *out = f(i as usize, x),
    })
}
unsafe extern "C" fn jacobian(_i: i64, x: *const f64, out: *mut f64, data: *mut c_void) -> c_int {
    // SAFETY: as above; with whole = 1 out has n x n elements.
    let e = &mut *(data as *mut Equations<'_>);
    let x = std::slice::from_raw_parts(x, e.n);
    let (system, n) = (&mut e.system, e.n);
    e.guard.run(|| {
        if let System::Whole(_, Some(j)) = system {
            j(x, std::slice::from_raw_parts_mut(out, n * n))
        }
    })
}
fn run(system: System<'_>, x0: &[f64], opt: NonlinearOptions) -> Result<Nonlinear> {
    let n = x0.len();
    require(n > 0, "at least one unknown is needed")?;
    let whole = matches!(system, System::Whole(..));
    let j: Option<ffi::Equations> = if matches!(system, System::Whole(_, Some(_))) { Some(jacobian) } else { None };
    let mut e = Equations { system, n, guard: Guard::default() };
    let (mut x, mut value, mut it, mut ev) = (vec![0.0; n], 0.0, 0i64, 0i64);
    // SAFETY: the callbacks receive `e`, which outlives the call; x0 and x have n elements.
    let status = unsafe {
        ffi::absp_dnonlinear(
            opt.method as c_int,
            n as i64,
            whole as c_int,
            equations,
            j,
            &mut e as *mut Equations<'_> as *mut c_void,
            x0.as_ptr(),
            opt.safeguards as c_int,
            opt.tol,
            opt.max_iter as i64,
            x.as_mut_ptr(),
            &mut value,
            &mut it,
            &mut ev,
        )
    };
    let error = if status == 0 { None } else { Some(Error::from_status(status)) };
    e.guard.resume();
    match error {
        None => Ok(Nonlinear { x, value, iterations: it as usize, evaluations: ev as usize }),
        Some(e) => Err(e.with_best(x)),
    }
}

/// Solves `F(x) = 0`, n equations in n unknowns, from `x0`.  `f(x, out)` writes the n values into `out`; where it is not
/// defined it can write NaN.  Derivatives are computed by differences; [`nonlinear_with_jacobian`] uses exact ones.
///
/// ```
/// use abspack::{nonlinear, NonlinearOptions};
/// let r = nonlinear(|x, f| { f[0] = x[0] * x[0] + x[1] * x[1] - 4.0; f[1] = x[0] * x[1] - 1.0; }, &[2.0, 0.0], NonlinearOptions::default())?;
/// assert!(r.value < 1e-10);
/// # Ok::<(), abspack::Error>(())
/// ```
pub fn nonlinear(mut f: impl FnMut(&[f64], &mut [f64]), x0: &[f64], opt: NonlinearOptions) -> Result<Nonlinear> {
    run(System::Whole(&mut f, None), x0, opt)
}
/// As [`nonlinear`]; `jac(x, out)` writes the Jacobian by columns: `out[i + j * n]` is the derivative of `f_i` with respect to `x_j`.
pub fn nonlinear_with_jacobian(
    mut f: impl FnMut(&[f64], &mut [f64]), mut jac: impl FnMut(&[f64], &mut [f64]), x0: &[f64], opt: NonlinearOptions,
) -> Result<Nonlinear> {
    run(System::Whole(&mut f, Some(&mut jac)), x0, opt)
}
/// As [`nonlinear`], but `f(i, x)` returns one equation.  The ABS methods use the equations one at a time, and in this way need half of
/// the differences of Newton's method.
pub fn nonlinear_by_equation(mut f: impl FnMut(usize, &[f64]) -> f64, x0: &[f64], opt: NonlinearOptions) -> Result<Nonlinear> {
    run(System::Single(&mut f), x0, opt)
}

type ResidualsFn<'a> = dyn FnMut(&[f64], &mut [f64]) + 'a;
struct Residuals<'a> {
    f: &'a mut ResidualsFn<'a>,
    m: usize,
    n: usize,
    guard: Guard,
}
unsafe extern "C" fn residuals(x: *const f64, _d: *const f64, out: *mut f64, data: *mut c_void) -> c_int {
    // SAFETY: data is the Residuals below; x has n elements and out m.  d is always NULL because derivatives = 0.
    let r = &mut *(data as *mut Residuals<'_>);
    let (x, out) = (std::slice::from_raw_parts(x, r.n), std::slice::from_raw_parts_mut(out, r.m));
    let f = &mut r.f;
    r.guard.run(|| f(x, out))
}
/// Minimises the sum of the squares of m functions, from `x0`, by the orthogonally scaled ABS method with damping.  `f(x, out)` writes the
/// m values.  `tol = 0` means 1e-10, `max_iter = 0` means 200.  The point found is usually a local minimum.
pub fn nonlinear_lstsq(
    m: usize, mut f: impl FnMut(&[f64], &mut [f64]), x0: &[f64], tol: f64, max_iter: usize,
) -> Result<Nonlinear> {
    let n = x0.len();
    require(n > 0 && m > 0, "at least one function and one unknown are needed")?;
    let mut r = Residuals { f: &mut f, m, n, guard: Guard::default() };
    let (mut x, mut value, mut it, mut ev) = (vec![0.0; n], 0.0, 0i64, 0i64);
    // SAFETY: the callback receives `r`, which outlives the call; x0 and x have n elements.
    let status = unsafe {
        ffi::absp_dnonlinear_lstsq(
            0,
            m as i64,
            n as i64,
            residuals,
            0,
            &mut r as *mut Residuals<'_> as *mut c_void,
            x0.as_ptr(),
            tol,
            max_iter as i64,
            x.as_mut_ptr(),
            &mut value,
            &mut it,
            &mut ev,
        )
    };
    let error = if status == 0 { None } else { Some(Error::from_status(status)) };
    r.guard.resume();
    match error {
        None => Ok(Nonlinear { x, value, iterations: it as usize, evaluations: ev as usize }),
        Some(e) => Err(e.with_best(x)),
    }
}
