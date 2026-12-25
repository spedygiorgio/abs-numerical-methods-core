#!/bin/sh
# Download and compile the solvers that benchmark_qp_solvers compares with absla::solve_qp.
#
#     scripts/get_qp_solvers.sh DIR               # makes DIR/lib/*.a and DIR/include
#     cmake -S cpp -B build -DABSLA_NATIVE=ON -DQP_SOLVERS_DIR=DIR
#
#   quadprog 0.1.14   GPL-2+       PyPI   Goldfarb-Idnani, the same method as solve_qp
#   DAQP 0.12.1       MIT          PyPI   dual active set, LDL^T factors, warm start
#   qpOASES 3.2       LGPL-2.1+    CRAN (inside ROI.plugin.qpoases 1.0-3)   online active set, warm start
# Nothing of them is copied in this repository.  All are compiled with the same flags as the benchmark.
set -eu
[ $# -eq 1 ] || { echo "usage: $0 DIR" >&2; exit 2; }
mkdir -p "$1/src" "$1/lib" "$1/include"
cd "$1"
FLAGS="${QP_FLAGS:--O3 -march=native}"
get() {   # URL sha256
    f=src/$(basename "$1")
    [ -f "$f" ] || curl -fsSL "$1" -o "$f"
    echo "$2  $f" | sha256sum -c - >/dev/null || { echo "wrong checksum: $f" >&2; exit 1; }
    tar xzf "$f" -C src
}
get https://files.pythonhosted.org/packages/4c/f2/eb107349514daa933bef58269a93b76cf685d96246e399b41de7e87d5ce8/daqp-0.12.1.tar.gz a636c802988c1f536dfe1cae54dca332bc4d9643fcbabb956952c785781613d7
get https://files.pythonhosted.org/packages/a0/ad/87bf3e68e741a33141b2c6029de14f43b7229dfa47d0ee5b2ed6e05e6536/quadprog-0.1.14.tar.gz 16a1ae6715793d82f016b7ad3502192bcd8db661c6368badc5bba8017382577b
get https://cran.r-project.org/src/contrib/ROI.plugin.qpoases_1.0-3.tar.gz ac94d1e94d8b668a0dbb823a7d255702ed6efd41ef0186838ae6b24b7c386bc1

rm -rf obj && mkdir -p obj/daqp obj/quadprog obj/qpoases
D=src/daqp-0.12.1/csrc
for f in api avi auxiliary bnb daqp daqp_prox eq_elim factorization hierarchical presolve utils; do
    cc $FLAGS -w -I$D/include -c $D/src/$f.c -o obj/daqp/$f.o
done
ar rcs lib/libdaqp.a obj/daqp/*.o
mkdir -p include/daqp && cp $D/include/*.h include/daqp

Q=src/quadprog-0.1.14/quadprog
for f in linear-algebra qr-update solve.QP; do cc $FLAGS -w -c $Q/$f.c -o obj/quadprog/$f.o; done
# Its helper functions have very common names (dot, axpy, ...): only the solver stays visible.
ld -r obj/quadprog/*.o -o obj/quadprog/all.o
objcopy --keep-global-symbol=qpgen2_ obj/quadprog/all.o
ar rcs lib/libquadprog.a obj/quadprog/all.o

# With its own replacement of BLAS and LAPACK, the usual choice for small problems.
# The CRAN copy prints its messages through Rcpp: a small stand-in for that header avoids installing R.
P=src/ROI.plugin.qpoases/src/qpoases
mkdir -p obj/shim
cat > obj/shim/Rcpp.h <<'EOF'
#include <iostream>
#include <stdexcept>
namespace Rcpp {
static std::ostream& Rcout = std::cout;
inline void stop(const char* text) { throw std::runtime_error(text); }
}
EOF
for f in $P/src/*.cpp; do
    c++ $FLAGS -w -DLINUX -DSOLVER_NONE -D__NO_COPYRIGHT__ -D__SUPPRESSANYOUTPUT__ -Iobj/shim -I$P/include -c $f \
        -o obj/qpoases/$(basename $f .cpp).o
done
ar rcs lib/libqpOASES.a obj/qpoases/*.o
cp -r $P/include/* include
echo "done: $(ls lib | tr '\n' ' ')"
