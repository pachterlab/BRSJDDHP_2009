#!/bin/sh
set -eu
cd "$(dirname "$0")"/..
mkdir -p build/manuscript
cp -R manuscript/. build/manuscript/
cd build/manuscript
latexmk -norc -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode manual.tex
