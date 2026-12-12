#!/usr/bin/env bash
set -eu
source ./env
taskset -cp "${CORE:-5}" $$ >/dev/null
mkdir audit
cd audit
mkdir costs
ln -s ../work
ln -s ../data
python -B ../meter.py suffix_script python -B ../suffix.py
python -B ../meter.py suffix_compile g++ -O3 -std=c++17 -march=native -ffp-contract=fast -c suffix.cpp -o suffix.o
python -B ../meter.py suffix_link g++ suffix.o -o suffix
python -B ../meter.py audit_plan python -B ../audit.py
while read -r j o t start count; do
    if test "$start" = -1; then
        python -B ../meter.py audit$j python -B ../audit.py "$j"
    else
        python -B ../meter.py suffix$j-$start ./suffix "work/$o-$t" "$start" "$count"
    fi
done <tasks
