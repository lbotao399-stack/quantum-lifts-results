#!/bin/sh
set -eu
cd "$(dirname "$0")"
for stem in action paths; do
    c++ -std=c++17 -O3 -march=native -fPIC -shared "$stem.cpp" -o "lib$stem.so"
done
sha256sum *.so *.cpp *.py
