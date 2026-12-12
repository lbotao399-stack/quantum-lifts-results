#!/usr/bin/env bash
set -eu
source ./env
taskset -cp "${CORE:-5}" $$ >/dev/null
if test "$1" = prep; then
    mkdir -p costs work
    source_dir="$PWD/algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    python -B meter.py source_compile g++ -O3 -std=c++17 -fPIC -shared "$source_dir/su_quantum_integer_v1.cpp" -o "$source_dir/su_quantum_integer_v1.dylib"
    python -B meter.py native_generate python -B records.py actions
    python -B meter.py source1 python -B records.py 1
    python -B meter.py source2 python -B records.py 2
    python -B meter.py projections python -B shape.py
    exit
fi
if test "$1" = build; then
    python -B meter.py topo_compile g++ -std=c++17 -march=native -O3 -ffp-contract=fast -c topo.cpp -o topo.o
    python -B meter.py topo_link g++ topo.o -o engine
    python -B meter.py reduce_compile g++ -std=c++17 -march=native -O3 -ffp-contract=fast -c reduce.cpp -o reduce.o
    python -B meter.py reduce_link g++ reduce.o -o engine2
    exit
fi
if test "$1" = finish; then
    python -B meter.py restore python -B restore.py
    python -B meter.py ward python -B ward.py
    python -B meter.py controls python -B controls.py
    python -B meter.py certificate python -B certificate.py
    exit
fi
if test "$1" = stop; then
    bash driver.sh 0 2
    printf 'intentional interruption after 3 verified checkpoints\n' >costs/stop
    exit 75
fi
if test "$1" = restart; then
    test -s costs/stop
    for i in 0 1 2; do
        python -B meter.py restart$i python -B stage.py verify "$i"
        cmp costs/verify$i.log costs/restart$i.log
    done
    exec bash driver.sh 3 49
fi
for B in "$NUMPY_LIBS"/*blas*.so; do test -s "$B";done
export LD_LIBRARY_PATH="$NUMPY_LIBS":${LD_LIBRARY_PATH:-}
for ((i=$1;i<=$2;i++)); do
    python -B meter.py plan$i python -B stage.py info $i
    read order target r < "work/step-$i.args"
    path="work/$order-$target"
    python -B meter.py action$i ./engine "$path" "$r"
    python -B meter.py reduce$i ./engine2 "$B" "$i" "$path" "work/step-$i.plan"
    python -B meter.py verify$i python -B stage.py verify "$i"
done
