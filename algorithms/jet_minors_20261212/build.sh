#!/bin/sh
set -eu
dest=$1
mkdir -p "$dest"
for name in su_driver sp_driver; do
    g++ -w -std=c++17 -O3 -march=native -fno-peel-loops -fno-ipa-cp-clone "$name.cpp" -o "$dest/$name"
done
