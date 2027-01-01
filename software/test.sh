#!/bin/sh
# Build only in a scratch copy. Keep both archived sources unchanged.
set -eu
cd "$(dirname "$0")"/..
mkdir -p build/legacy
tmp=$(mktemp -d build/legacy/tmp.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
cp -R software/fsa-1.05 "$tmp/src"
(
    cd "$tmp/src"
    patch -p1 < ../../../../software/compat.patch
    # Use the configure and Makefile templates provided with the distribution.
    touch aclocal.m4 configure config.h.in Makefile.in src/*/Makefile.in
    sh ./configure --without-mummer --enable-optim=0 CXXFLAGS='-std=c++98 -O0'
    make -j2 SUBDIRS='src/util src/seq src/annealing src/fsa'
)
"$tmp/src/src/fsa/fsa" reproduction/toy.fa > "$tmp/observed.fa"
diff -u reproduction/expected.fa "$tmp/observed.fa"
cp "$tmp/src/src/fsa/fsa" "$tmp/src/src/seq/cmpalign" build/legacy/
echo "FSA 1.05 matched the saved three-sequence alignment."
