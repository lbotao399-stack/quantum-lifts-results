#!/bin/sh
set -eu
sha256sum -c source.sha256
(cd .. && sha256sum -c source.sha256)
dest=$1
mkdir -p "$dest"
mkdir "$dest/sources"
cp ../*.hpp ../su_driver.cpp "$dest/sources/"
cp algebra.hpp frame.hpp "$dest/sources/"
cd "$dest/sources"
g++ -w -std=c++17 -O3 -march=native -fno-peel-loops -fno-ipa-cp-clone -mprefer-vector-width=512 su_driver.cpp -o ../su_driver
