# abspack for Rust

The ABS (Abaffy-Broyden-Spedicato) methods from Rust: one family of methods for linear systems of any shape and rank, least
squares, equations that arrive or change one at a time, linear and quadratic programming, sparse, nonlinear and integer problems.
It is a safe interface to the compiled C++ library [ABSPACK](https://github.com/spedygiorgio/abs-numerical-methods-core), like the packages for
[Python](https://github.com/spedygiorgio/abs-numerical-methods-python) and [R](https://github.com/spedygiorgio/abs-numerical-methods-rstat).

```rust
use abspack::{min_norm, Matrix};

let a = Matrix::from_rows(&[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]);
let s = min_norm(&a, &[6.0, 15.0])?;       // the shortest of the infinitely many solutions
println!("{:?}, rank {}", s.x, s.rank);     // [1.0, 1.0, 1.0], rank 2
```

It is not on crates.io yet. From the repository:

```toml
[dependencies]
abspack = { git = "https://github.com/spedygiorgio/abs-numerical-methods-core" }
```

A C++17 compiler is needed: the library is compiled with the program and linked statically. Rust 1.70 or later.

* `cargo doc --open` documents every function; `examples/tour.rs` shows some of them.
* The numbers can be `f32`, `f64`, `Complex32`, `Complex64` in the linear functions, `f64` in the others.
* Matrices are stored by columns (`Matrix::from_rows` accepts rows).
* Errors are values of the type `Error`. An iterative method that did not converge puts there the best point it found. A problem without a solution
  that can be proved is not an error in `linear_program` and `feasible_point`: they return the proof.
* A panic inside a function supplied by the caller crosses the library safely.
* `abspack::ffi` is the C interface as it is.

## BLAS

By default the matrix products are done by the library itself. With the feature `blas` they are done by an external BLAS, 2 to 4 times
faster on large matrices: Accelerate on macOS, elsewhere OpenBLAS, which must be installed. The variables `ABSPACK_BLAS_LIB` (name of the library)
and `ABSPACK_BLAS_DIR` (its folder) choose another one.

```
cargo run --release --features blas --example tour
```

## Publishing

`./package.sh` copies the C++ sources beside `Cargo.toml` and checks that the package compiles alone; `./package.sh publish` sends it
to crates.io. That needs an account, and a version without `-dev`.
