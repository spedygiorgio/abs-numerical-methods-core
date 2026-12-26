// Every function of the crate, checked against the conditions that define its result.
use abspack::*;

// Reproducible numbers in [-1, 1).
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
    fn matrix(&mut self, m: usize, n: usize) -> Matrix<f64> {
        Matrix::from_fn(m, n, |_, _| self.next())
    }
    fn vector(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.next()).collect()
    }
}
fn times(a: &Matrix<f64>, x: &[f64]) -> Vec<f64> {
    (0..a.rows()).map(|i| (0..a.cols()).map(|j| a[(i, j)] * x[j]).sum()).collect()
}
fn transposed(a: &Matrix<f64>) -> Matrix<f64> {
    Matrix::from_fn(a.cols(), a.rows(), |i, j| a[(j, i)])
}
fn distance(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).fold(0.0, |m, (x, y)| if (x - y).abs() <= m { m } else { (x - y).abs() })
}
fn zero(a: &[f64]) -> f64 {
    distance(a, &vec![0.0; a.len()])
}

#[test]
fn linear_systems() {
    let mut r = Rng(1);
    for (m, n) in [(30, 30), (20, 45), (50, 12), (1, 1)] {
        let a = r.matrix(m, n);
        let mut b = times(&a, &r.vector(n));
        b.extend(times(&a, &r.vector(n))); // two right-hand sides
        for s in [solve(&a, &b).unwrap(), min_norm(&a, &b).unwrap()] {
            assert_eq!(s.rank, m.min(n));
            assert!(distance(&times(&a, &s.x[..n]), &b[..m]) < 1e-9 && distance(&times(&a, &s.x[n..]), &b[m..]) < 1e-9);
        }
        let z = null_space(&a).unwrap();
        assert_eq!((z.rows(), z.cols()), (n, n - m.min(n)));
        let x = min_norm(&a, &b[..m]).unwrap().x;
        for j in 0..z.cols() {
            assert!(zero(&times(&a, z.column(j))) < 1e-9);
            assert!(z.column(j).iter().zip(&x).map(|(p, q)| p * q).sum::<f64>().abs() < 1e-9);
        }
        let c = r.vector(m);
        for x in [lstsq(&a, &c).unwrap().x, lstsq_refined(&a, &c).unwrap().x] {
            let residual: Vec<f64> = times(&a, &x).iter().zip(&c).map(|(p, q)| p - q).collect();
            assert!(zero(&times(&transposed(&a), &residual)) < 1e-9);
        }
    }
}

#[test]
fn other_numbers() {
    let i = Complex64::new(0.0, 1.0);
    let one = Complex64::new(1.0, 0.0);
    let s = solve(&Matrix::from_rows(&[[one + i, one], [one, -i]]), &[one * 2.0 + i, one]).unwrap();
    assert!(((one + i) * s.x[0] + s.x[1] - (one * 2.0 + i)).norm() < 1e-14 && (s.x[0] - i * s.x[1] - one).norm() < 1e-14);
    let s = min_norm(&Matrix::from_rows(&[[one, i]]), &[one]).unwrap(); // the conjugate matters: 1 + i^2 = 0
    assert!((s.x[0] - 0.5).norm() + (s.x[1] + i * 0.5).norm() < 1e-15);
    let s = lstsq(&Matrix::from_rows(&[[1.0f32], [1.0]]), &[1.0, 2.0]).unwrap();
    assert!((s.x[0] - 1.5).abs() < 1e-6);
    let a = Matrix::from_rows(&[[Complex32::new(1.0, 1.0), Complex32::new(2.0, 0.0)]]);
    let z = null_space(&a).unwrap();
    assert!((a[(0, 0)] * z[(0, 0)] + a[(0, 1)] * z[(1, 0)]).norm() < 1e-6);
}

#[test]
fn errors() {
    let a = Matrix::from_rows(&[[1.0, 1.0], [2.0, 2.0]]);
    assert_eq!(solve(&a, &[1.0, 3.0]).unwrap_err().kind, ErrorKind::Incompatible);
    assert_eq!(solve(&a, &[1.0, 2.0]).unwrap().rank, 1);
    assert_eq!(solve(&a, &[1.0]).unwrap_err().kind, ErrorKind::InvalidArgument);
    let e = solve(&a, &[1.0, f64::NAN]).unwrap_err();
    assert!(e.kind == ErrorKind::InvalidArgument && e.to_string().contains("NaN"), "{e}");
    let e = lstsq_refined(&a, &[1.0, 2.0]).unwrap_err();
    assert!(e.kind == ErrorKind::NotConverged && distance(&e.best, &[0.5, 0.5]) < 1e-14);
    let tol = Tolerances { residual: Some(1.0), ..Default::default() };
    assert!(solve_with(&a, &[1.0, 3.0], tol).is_ok());
    let empty = Matrix::<f64>::from_columns(0, 3, vec![]);
    assert_eq!(null_space(&empty).unwrap().cols(), 3);
    assert_eq!(solve(&empty, &[]).unwrap().x, [0.0; 3]);
    assert!(version() >= (2, 2, 0) && !blas().is_empty());
}

#[test]
fn optimisation() {
    // min x + 2y, x + y = 1, 0 <= x <= 0.25
    let a = Matrix::from_rows(&[[1.0, 1.0]]);
    match linear_program(&a, &[1.0], &[1.0, 2.0], Some(&[0.25, f64::INFINITY])).unwrap() {
        LinearProgram::Optimal { x, objective, .. } => {
            assert!(distance(&x, &[0.25, 0.75]) < 1e-6 && (objective - 1.75).abs() < 1e-6)
        }
        other => panic!("{other:?}"),
    }
    match linear_program(&a, &[-1.0], &[1.0, 2.0], None).unwrap() {
        LinearProgram::Infeasible { y } => assert!((-y[0] - 1.0).abs() < 1e-6),
        other => panic!("{other:?}"),
    }
    match linear_program(&Matrix::from_rows(&[[1.0, -1.0]]), &[0.0], &[-1.0, 0.0], None).unwrap() {
        LinearProgram::Unbounded { ray } => assert!((ray[0] - 1.0).abs() < 1e-6 && (ray[0] - ray[1]).abs() < 1e-6),
        other => panic!("{other:?}"),
    }
    let eye = Matrix::from_fn(2, 2, |i, j| f64::from(i == j));
    let r = kkt(&eye, &[1.0, 0.0], &a, &[0.0], Tolerances::default()).unwrap();
    assert!(distance(&r.p, &[0.5, -0.5]) < 1e-14 && distance(&r.lambda, &[0.5]) < 1e-14);
    // the point of x + y = 1, x <= 0 nearest to (1, 1)
    let c = Matrix::from_rows(&[[1.0, 0.0]]);
    let s = Constraints { a: &a, b: &[1.0], c: &c, d: &[0.0] };
    let q = quadratic_program(&eye, &[1.0, 1.0], s).unwrap();
    assert!(distance(&q.x, &[0.0, 1.0]) < 1e-12 && q.z[0] > 0.0);
    assert!(matches!(feasible_point(s).unwrap(), Feasibility::Point(x) if (x[0] + x[1] - 1.0).abs() < 1e-9 && x[0] < 1e-9));
    let two = Matrix::from_rows(&[[1.0, 0.0], [-1.0, 0.0]]);
    let none = Constraints { a: &Matrix::from_columns(0, 2, vec![]), b: &[], c: &two, d: &[0.0, -1.0] };
    match feasible_point(none).unwrap() {
        Feasibility::Impossible { z, .. } => assert!((z[0] - z[1]).abs() < 1e-9 && (-z[1] + 1.0).abs() < 1e-9),
        other => panic!("{other:?}"),
    }
    assert_eq!(quadratic_program(&eye, &[1.0, 1.0], none).unwrap_err().kind, ErrorKind::Incompatible);
    // the same programs in sequence, one without solution among them
    let mut q = QpSequence::new(&eye, &a, &two).unwrap();
    for (d, x) in [([0.0, 5.0], [0.0, 1.0]), ([-1.0, 5.0], [-1.0, 2.0]), ([5.0, 5.0], [0.5, 0.5])] {
        assert!(distance(&q.solve(&[1.0, 1.0], &[1.0], &d).unwrap().x, &x) < 1e-12);
        assert_eq!(q.solve(&[1.0, 1.0], &[1.0], &[0.0, -1.0]).unwrap_err().kind, ErrorKind::Incompatible);
    }
    assert!(q.solve(&[1.0], &[1.0], &[0.0, 0.0]).is_err());
    // two measures x = 1 and x = 3 of variance 1 on a prior of variance 1 and mean 0, one at a time
    let one = Matrix::from_rows(&[[1.0, 1.0]]);
    let prior = Matrix::from_rows(&[[1.0, 0.0], [0.0, 1.0]]);
    let l = stochastic(&one, &[1.0], None, Prior::Conditional(&[0.0, 0.0], &prior)).unwrap();
    assert!(distance(&l.mean, &[0.5, 0.5]) < 1e-14 && (l.covariance[(0, 1)] + 0.5).abs() < 1e-14);
    assert!(stochastic(&one, &[1.0], Some(&Matrix::from_rows(&[[2.0]])), Prior::MinVariance).is_ok());
}

#[test]
fn streams() {
    let mut s = Stream::new(StreamKind::Editable, 3).unwrap();
    assert!(s.add(&[1.0, 0.0, 0.0], 1.0).unwrap() && s.add(&[0.0, 1.0, 1.0], 2.0).unwrap());
    assert_eq!(s.add(&[1.0, 1.0, 1.0], 9.0).unwrap_err().kind, ErrorKind::Incompatible);
    assert_eq!(s.null_space().unwrap().cols(), 1);
    assert_eq!(s.rank_one(&[1.0, 0.0], &[1.0, 0.0, 0.0]).unwrap(), None); // the first becomes 2 x = 1
    assert!((s.solution().unwrap().0[0] - 0.5).abs() < 1e-14);
    s.set_rhs(&[4.0, 2.0]).unwrap();
    assert!((s.solution().unwrap().0[0] - 2.0).abs() < 1e-14);
    s.remove(0).unwrap();
    assert_eq!(s.rank().unwrap(), 1);
    assert_eq!(s.remove(5).unwrap_err().kind, ErrorKind::InvalidArgument);
    let s = std::thread::spawn(move || s.rank().unwrap()).join().unwrap(); // a stream can change thread
    assert_eq!(s, 1);
    assert_eq!(Stream::new(StreamKind::Basic, 1).unwrap().remove(0).unwrap_err().kind, ErrorKind::InvalidArgument);
}

// -u'' on n points.
fn laplacian(n: usize) -> Sparse {
    let mut t = Vec::new();
    for i in 0..n {
        t.push((i, i, 2.0));
        if i > 0 {
            t.push((i, i - 1, -1.0));
            t.push((i - 1, i, -1.0));
        }
    }
    Sparse::from_triplets(n, n, &t).unwrap()
}

#[test]
fn sparse_matrices() {
    let n = 60;
    let a = laplacian(n);
    let b = a.times(&vec![1.0; n]);
    assert!(distance(&a.solve(&b, Tolerances::default()).unwrap().x, &vec![1.0; n]) < 1e-10);
    use Krylov::*;
    for method in [Cg, Gmres, Lsqr, Craig, AbsCg, AbsGmres, AbsLsqr, AbsCraig, Fridman, Bicg] {
        let opt = KrylovOptions { tol: 1e-10, max_iter: 2000, restart: 0 };
        let r = a.krylov(method, &b, opt).unwrap();
        assert!(distance(&r.x, &vec![1.0; n]) < 1e-5 && r.iterations > 0, "{method:?}");
        let by_products = krylov(method, n, n, |_, x, y| y.copy_from_slice(&a.times(x)), &b, opt).unwrap(); // A = A'
        assert!(distance(&by_products.x, &vec![1.0; n]) < 1e-5, "{method:?}");
    }
    let e = a.krylov(Cg, &b, KrylovOptions { max_iter: 2, ..Default::default() }).unwrap_err();
    assert!(e.kind == ErrorKind::NotConverged && e.best.len() == n);
    let c = Sparse::from_triplets(1, n, &(0..n).map(|j| (0, j, 1.0)).collect::<Vec<_>>()).unwrap();
    let r = a.kkt(&b, &c, &[0.0], 0.0, 0).unwrap();
    assert!(r.p.iter().sum::<f64>().abs() < 1e-9);
    assert!(a.times(&r.p).iter().zip(&b).all(|(p, q)| (p + r.lambda[0] - q).abs() < 1e-7));
    assert!(Sparse::new(2, vec![0, 1], vec![2], vec![1.0]).is_err());
    assert!(Sparse::from_triplets(1, 1, &[(1, 0, 1.0)]).is_err());
}

#[test]
fn nonlinear_problems() {
    let f = |x: &[f64], out: &mut [f64]| {
        out[0] = x[0] * x[0] + x[1] * x[1] - 4.0;
        out[1] = x[0] * x[1] - 1.0;
    };
    let good = |r: &Nonlinear| {
        let mut v = [0.0; 2];
        f(&r.x, &mut v);
        zero(&v) < 1e-9
    };
    for method in [Method::ImplicitLu, Method::Huang, Method::Newton, Method::QuasiNewton] {
        let opt = NonlinearOptions { method, ..Default::default() };
        assert!(good(&nonlinear(f, &[2.0, 0.0], opt).unwrap()));
        let jac = |x: &[f64], j: &mut [f64]| j.copy_from_slice(&[2.0 * x[0], x[1], 2.0 * x[1], x[0]]);
        assert!(good(&nonlinear_with_jacobian(f, jac, &[2.0, 0.0], opt).unwrap()));
        let one = |i: usize, x: &[f64]| if i == 0 { x[0] * x[0] + x[1] * x[1] - 4.0 } else { x[0] * x[1] - 1.0 };
        assert!(good(&nonlinear_by_equation(one, &[2.0, 0.0], opt).unwrap()));
    }
    let e = nonlinear(|x, f| f[0] = x[0] * x[0] + 1.0, &[1.0], NonlinearOptions::default()).unwrap_err();
    assert!(e.kind == ErrorKind::NotConverged && e.best.len() == 1);
    // y = 2 exp(-t), exact data
    let fit = |x: &[f64], r: &mut [f64]| {
        (0..10).for_each(|i| r[i] = x[0] * (-x[1] * i as f64 / 5.0).exp() - 2.0 * (-(i as f64) / 5.0).exp())
    };
    let r = nonlinear_lstsq(10, fit, &[1.0, 0.0], 0.0, 0).unwrap();
    assert!(distance(&r.x, &[2.0, 1.0]) < 1e-6 && r.value < 1e-12);
}

#[test]
fn a_panic_crosses_the_library() {
    let caught = std::panic::catch_unwind(|| nonlinear(|_, _| panic!("mine"), &[1.0], NonlinearOptions::default()));
    assert_eq!(caught.unwrap_err().downcast_ref::<&str>(), Some(&"mine"));
    let caught =
        std::panic::catch_unwind(|| krylov(Krylov::Cg, 1, 1, |_, _, _| panic!("mine"), &[1.0], KrylovOptions::default()));
    assert!(caught.is_err());
    assert!(solve(&Matrix::from_rows(&[[2.0]]), &[1.0]).is_ok()); // and the library still works
}

#[test]
fn integers() {
    let a = Matrix::from_rows(&[[2i64, 3, 5], [4, 1, 7]]);
    let s = integer_solve(&a, &[10, 12]).unwrap();
    let (x, z) = (s.x.to_i64().unwrap(), s.null.to_i64().unwrap());
    assert_eq!((s.rank, z.cols()), (2, 1));
    for (i, b) in [10, 12].into_iter().enumerate() {
        assert_eq!((0..3).map(|j| a[(i, j)] * x[(j, 0)]).sum::<i64>(), b);
        assert_eq!((0..3).map(|j| a[(i, j)] * z[(j, 0)]).sum::<i64>(), 0);
    }
    assert_eq!(integer_solve(&Matrix::from_rows(&[[2i64, 4]]), &[1]).unwrap_err().kind, ErrorKind::NoIntegerSolution);
    let h = hermite(&a).unwrap();
    assert_eq!((h.l.rows(), h.l.cols(), h.u.cols()), (2, 2, 3));
    assert_eq!(h.pivot_rows, [0, 1]);
    // [p 1; 1 q]: the last entry of L is the determinant p q - 1, beyond 64 bits
    let l = hermite(&Matrix::from_rows(&[[4294967291i64, 1], [1, 4294967279]])).unwrap().l;
    assert!(l.to_i64().is_none());
    assert_eq!(l.digits(0, 0), "1");
    assert_eq!(l.digits(1, 1), (4294967291i128 * 4294967279 - 1).to_string());
}

#[test]
fn minimum_under_constraints() {
    // Rosenbrock's valley with x_0 <= 0.5
    let (none, c) = (Matrix::from_columns(0, 2, vec![]), Matrix::from_rows(&[[1.0, 0.0]]));
    let s = Constraints { a: &none, b: &[], c: &c, d: &[0.5] };
    let f = |x: &[f64]| 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2);
    let r = minimize(f, s, &[-1.2, 1.0], 0.0, 0).unwrap();
    assert!(distance(&r.x, &[0.5, 0.25]) < 1e-5 && (r.value - 0.25).abs() < 1e-9 && (r.z[0] - 1.0).abs() < 1e-3);
    let with_gradient = |x: &[f64], g: &mut [f64]| {
        let t = x[1] - x[0] * x[0];
        g.copy_from_slice(&[-400.0 * t * x[0] - 2.0 * (1.0 - x[0]), 200.0 * t]);
        f(x)
    };
    let exact = minimize_with_gradient(with_gradient, s, &[-1.2, 1.0], 0.0, 0).unwrap();
    assert!(distance(&exact.x, &r.x) < 1e-5 && exact.evaluations < r.evaluations);
    let e = minimize(|x| x[0], s, &[0.0, 0.0], 0.0, 0).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Unbounded);
    assert!(std::panic::catch_unwind(|| minimize(|_| panic!("mine"), s, &[0.0, 0.0], 0.0, 0)).is_err());
}

#[test]
fn impossible_sizes() {
    // A matrix without rows needs no memory, whatever its columns; n * n does not fit in 64 bits.
    let a = Matrix::<f64>::from_columns(0, 1 << 32, vec![]);
    assert_eq!(null_space(&a).unwrap_err().kind, ErrorKind::NoMemory);
    let a = Matrix::<i64>::from_columns(0, 1 << 32, vec![]);
    assert_eq!(hermite(&a).unwrap_err().kind, ErrorKind::NoMemory);
}

#[test]
fn integer_inequalities_and_programs() {
    let a = Matrix::from_rows(&[[6i64, 10, 15], [1, 0, 3]]);
    let s = integer_inequalities(&a, &[7, 4], 100).unwrap();
    let (x, m, z) = (s.points.to_i64().unwrap(), s.steps.to_i64().unwrap(), s.null.to_i64().unwrap());
    let row = |i: usize, v: &Matrix<i64>, k: usize| (0..3).map(|j| a[(i, j)] * v[(j, k)]).sum::<i64>();
    assert!(s.complete && x.cols() > 0 && (m.cols(), z.cols()) == (2, 1));
    for k in 0..x.cols() {
        assert!(row(0, &x, k) <= 7 && row(1, &x, k) <= 4);
    }
    assert!(row(0, &m, 0) > 0 && row(0, &m, 1) == 0 && row(1, &m, 0) == 0 && row(1, &m, 1) > 0);
    assert!(row(0, &z, 0) == 0 && row(1, &z, 0) == 0);

    let IntegerProgram::Optimal { x, value, bound } = integer_program(&[-7, -10, -18], &a, &[7, 4], 0).unwrap() else { panic!() };
    let x = x.to_i64().unwrap();
    assert_eq!((row(0, &x, 0), row(1, &x, 0)), (7, 4));
    assert_eq!((value.digits(0, 0).as_str(), bound.digits(0, 0).as_str()), ("-11", "-11"));
    let IntegerProgram::Unbounded { ray, .. } = integer_program(&[1, 0, 0], &a, &[7, 4], 0).unwrap() else { panic!() };
    assert!(ray.to_i64().unwrap()[(0, 0)] < 0);
    let big = Matrix::from_rows(&[[1000003i64, 1], [0, 999983]]);
    assert!(matches!(integer_program(&[-1000003, -999984], &big, &[7, 4], 1).unwrap(), IntegerProgram::Stopped { .. }));
    let same = Matrix::from_rows(&[[1i64, 2], [2, 4]]);
    assert_eq!(integer_program(&[1, 2], &same, &[1, 1], 0).unwrap_err().kind, ErrorKind::DependentRows);
    assert_eq!(integer_inequalities(&same, &[1, 1], 1).unwrap_err().kind, ErrorKind::DependentRows);
    assert_eq!(integer_program(&[1], &same, &[1, 1], 0).unwrap_err().kind, ErrorKind::InvalidArgument);
}

#[test]
fn band_matrices() {
    // Cyclic: 3 on the diagonal, -1 beside it and in the corners.
    let n = 30;
    let row = |i: usize, a: &mut [f64]| {
        a[i] = 3.0;
        a[(i + 1) % n] = -1.0;
        a[(i + n - 1) % n] = -1.0;
    };
    let x0: Vec<f64> = (0..n).map(|i| (i as f64).sin()).collect();
    let b: Vec<f64> = (0..n).map(|i| 3.0 * x0[i] - x0[(i + 1) % n] - x0[(i + n - 1) % n]).collect();
    let shape = BandShape { rows: n, cols: n, kl: 1, ku: 1, border_rows: 1, border_cols: 1 };
    let r = shape.solve_rows(row, &b, Tolerances::default()).unwrap();
    assert!(r.rank == n && r.x.iter().zip(&x0).all(|(x, y)| (x - y).abs() < 1e-13));
    let (mut band, mut last_cols, mut last_rows) = (vec![0.0; 3 * (n - 1)], vec![0.0; n - 1], vec![0.0; n]);
    for j in 0..n - 1 {
        band[3 * j + 1] = 3.0;
        band[3 * j] = -1.0;
        band[3 * j + 2] = -1.0;
    }
    last_cols[0] = -1.0;
    last_cols[n - 2] = -1.0;
    row(n - 1, &mut last_rows);
    assert_eq!(shape.solve(&band, &last_cols, &last_rows, &b, Tolerances::default()).unwrap().x, r.x);
    assert!(shape.solve(&band, &[], &last_rows, &b, Tolerances::default()).is_err());
    assert!(std::panic::catch_unwind(|| shape.solve_rows(|_, _| panic!("mine"), &b, Tolerances::default())).is_err());
}

#[test]
fn sparse_direct() {
    // x1 + x2 = 2, x2 + x3 = 2: minimum norm (2, 4, 2) / 3.  The transposed, least squares.
    let a = Sparse::from_triplets(2, 3, &[(0, 0, 1.0), (0, 1, 1.0), (1, 1, 1.0), (1, 2, 1.0)]).unwrap();
    let r = a.min_norm(&[2.0, 2.0], Tolerances::default()).unwrap();
    assert!(r.rank == 2 && r.x.iter().zip([2.0, 4.0, 2.0]).all(|(x, y)| (3.0 * x - y).abs() < 1e-14));
    let t = Sparse::from_triplets(3, 2, &[(0, 0, 1.0), (1, 0, 1.0), (1, 1, 1.0), (2, 1, 1.0)]).unwrap();
    let (r, residual) = t.lstsq(&[1.0, 0.0, 1.0], Tolerances::default()).unwrap();
    assert!(r.x.iter().all(|x| (x - 1.0 / 3.0).abs() < 1e-14) && (residual - (4.0f64 / 3.0).sqrt()).abs() < 1e-14);
}

#[test]
fn sparse_quasi_newton() {
    let entries = [(0, 0, 1.0), (0, 1, 0.0), (1, 0, 0.0), (1, 1, 1.0), (1, 2, 2.0), (2, 1, 2.0), (2, 2, 1.0)];
    let b = Sparse::from_triplets(3, 3, &entries).unwrap();
    let (d, y) = ([1.0, 0.0, -2.0], [1.0, 1.0, -1.0]);
    for method in [Secant::Explicit, Secant::LeastChange, Secant::General, Secant::Definite] {
        assert!(distance(&b.secant(method, None, &d, &y).unwrap().times(&d), &y) < 1e-14);
    }
    // the element (1, 0) = (0, 1) must stay zero
    let fixed = [false, true, true, false, false, false, false];
    let c = b.secant(Secant::Explicit, Some(&fixed), &d, &y).unwrap();
    assert!(c.times(&[0.0, 1.0, 0.0])[0] == 0.0 && distance(&c.times(&d), &y) < 1e-14);
    let diagonal = Sparse::from_triplets(2, 2, &[(0, 0, 1.0), (1, 1, 1.0)]).unwrap();
    let kind = |method, d: &[f64], y: &[f64]| diagonal.secant(method, None, d, y).unwrap_err().kind;
    assert_eq!(kind(Secant::General, &[1.0, 0.0], &[1.0, 1.0]), ErrorKind::Incompatible);
    assert_eq!(kind(Secant::Definite, &[1.0, 1.0], &[1.0, -3.0]), ErrorKind::NotPositiveDefinite);
    assert_eq!(kind(Secant::General, &[1.0], &[1.0, 1.0]), ErrorKind::InvalidArgument);

    let f = |x: &[f64], g: &mut [f64]| {
        g.copy_from_slice(&[2.0 * (x[0] - 1.0), 20.0 * (x[1] + 2.0)]);
        (x[0] - 1.0).powi(2) + 10.0 * (x[1] + 2.0).powi(2)
    };
    for hessian in [Hessian::Explicit, Hessian::LeastChange, Hessian::Differences] {
        let r = minimize_sparse(f, &diagonal, &[0.0, 0.0], hessian, 0.0, 0).unwrap();
        assert!(distance(&r.x, &[1.0, -2.0]) < 1e-5 && r.evaluations > 0);
    }
    let caught =
        std::panic::catch_unwind(|| minimize_sparse(|_, _| panic!("mine"), &diagonal, &[0.0; 2], Hessian::Explicit, 0.0, 0));
    assert!(caught.is_err());
}
