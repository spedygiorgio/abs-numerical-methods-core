#!/bin/sh
# Prepares the package for crates.io: copies the C++ sources, the licence and the notice beside Cargo.toml, checks that the package
# compiles alone, and removes the copies.  To publish (account of the maintainer needed):  ./package.sh publish
# Other options go to cargo:  ./package.sh publish --dry-run
set -e
cd "$(dirname "$0")"
trap 'rm -rf cpp LICENSE NOTICE' EXIT
mkdir cpp
cp -R ../cpp/include ../cpp/src cpp/
cp ../LICENSE ../NOTICE .
[ $# -gt 0 ] || set -- package
cargo "$@" --allow-dirty
