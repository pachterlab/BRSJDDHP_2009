#!/bin/sh
set -eu
cd "$(dirname "$0")"/..
mkdir -p build
test ! -e build/fsa-1.05 || { echo 'Move build/fsa-1.05 aside before rebuilding.'; exit 1; }
cp -R software/fsa-1.05 build/
cd build/fsa-1.05
patch -p1 < ../../software/compat.patch
touch aclocal.m4 configure config.h.in Makefile.in src/*/Makefile.in
./configure --without-mummer --enable-optim=0 CXXFLAGS='-std=c++98 -O0'
make -j2 SUBDIRS='src/util src/seq src/annealing src/fsa'
src/fsa/fsa ../../reproduction/toy.fa > ../observed.fa
diff -u ../../reproduction/expected.fa ../observed.fa
