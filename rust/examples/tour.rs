//! A short tour: `cargo run --release --example tour`.
use abspack::*;

fn main() -> Result<()> {
    // Three equations, the third is the sum of the others: no error, but the rank says it.
    let a = Matrix::from_rows(&[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [5.0, 7.0, 9.0]]);
    let s = min_norm(&a, &[6.0, 15.0, 21.0])?;
    println!("minimum norm: x = {:.3?}, rank {}", s.x, s.rank);
    println!("least squares: x = {:.3?}", lstsq(&a, &[6.0, 15.0, 20.0])?.x);

    // Constraints without a solution, with the proof.
    let c = Matrix::from_rows(&[[1.0], [-1.0]]);
    let none = Matrix::from_columns(0, 1, vec![]);
    println!("x <= 0 and x >= 1: {:?}", feasible_point(Constraints { a: &none, b: &[], c: &c, d: &[0.0, -1.0] })?);

    // Integer solutions of 6 x + 10 y = 4.
    let s = integer_solve(&Matrix::from_rows(&[[6i64, 10]]), &[4])?;
    println!("6 x + 10 y = 4: {:?} + q {:?}", s.x.to_i64().unwrap().as_slice(), s.null.to_i64().unwrap().as_slice());

    // A large system: time and matrix products.
    let n = 1000;
    let mut state = 1u64;
    let m = Matrix::from_fn(n, n, |_, _| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    });
    let start = std::time::Instant::now();
    solve(&m, m.column(0))?;
    println!("{n} x {n} system: {:.3} s, matrix products {}", start.elapsed().as_secs_f64(), blas());
    Ok(())
}
