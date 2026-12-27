// Compiles the C++ library and links it statically: a C++17 compiler is needed, CMake is not.
use std::path::{Path, PathBuf};

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=ABSPACK_BLAS_LIB");
    println!("cargo:rerun-if-env-changed=ABSPACK_BLAS_DIR");
    println!("cargo:rerun-if-env-changed=DOCS_RS");
    // docs.rs only reads the Rust sources and links nothing: without the C++ library its build cannot fail or run out of time.
    if std::env::var_os("DOCS_RS").is_some() {
        return;
    }
    // In the repository the sources are in ../cpp, in a published package in cpp.
    let here = PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap());
    let cpp = [here.join("cpp"), here.join("../cpp")]
        .into_iter()
        .find(|p| p.join("include/abspack.h").exists())
        .expect("the C++ sources of ABSPACK are neither in cpp nor in ../cpp");
    let blas = std::env::var_os("CARGO_FEATURE_BLAS").is_some();

    let mut build = cc::Build::new();
    build
        .cpp(true)
        .std("c++17")
        .include(cpp.join("include"))
        .define("ABSP_BUILDING", None)
        .define("ABSP_STATIC", None)
        .warnings(false)
        .opt_level(3); // also when the Rust program is compiled without optimisation: it is the numerical part
    if std::env::var("CARGO_CFG_TARGET_ENV").as_deref() == Ok("msvc") {
        build.flag("/EHsc"); // C++ exceptions, used inside the library
    }
    if blas {
        build.define("ABSPACK_HAVE_BLAS", None).define("ABSLA_LEVEL2_EXTERNAL", None);
    }
    for name in ["abspack.cpp", "abspack_iterative.cpp", "kernels.cpp", "blas.cpp"] {
        build.file(cpp.join("src").join(name));
    }
    build.compile("abspack");
    watch(&cpp.join("src"));
    watch(&cpp.join("include"));

    if blas {
        if let Ok(dir) = std::env::var("ABSPACK_BLAS_DIR") {
            println!("cargo:rustc-link-search=native={dir}");
        }
        match std::env::var("ABSPACK_BLAS_LIB") {
            Ok(name) => println!("cargo:rustc-link-lib={name}"),
            Err(_) if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") => {
                println!("cargo:rustc-link-lib=framework=Accelerate")
            }
            Err(_) => println!("cargo:rustc-link-lib=openblas"),
        }
    }
}

fn watch(dir: &Path) {
    println!("cargo:rerun-if-changed={}", dir.display());
}
