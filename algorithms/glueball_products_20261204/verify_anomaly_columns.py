#!/usr/bin/env python3
"""Compare independent compact Jacobian and native action on every variation.

The independent implementation keeps its zero-native-import guarantee.  This
separate comparison harness imports both sides and compares every literal
column before summing, including complementary flavour-component signs.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import time

from construct import traces, Q1d_multi
from independent_anomaly import anomaly_column, decode, clean


def main(source_path, output):
    start = time.monotonic()
    source = json.loads(gzip.decompress(source_path.read_bytes()))
    results = []
    for case in source['cases']:
        n = case['defining_dimension']
        counts = []
        for variation in source['adjoint_variations']:
            flavour = variation['flavour_index']
            psi = 0, 0, tuple(i for i in range(3) if i != flavour)
            count = 0
            for row in variation['terms']:
                tail = decode([row['matrix_word']])[0]
                spectators = decode(row['spectator_traces'])
                independent = dict(anomaly_column(tail, spectators, n))
                orientation, word = traces.so_canon(((psi,) + tail,) + spectators)
                native = Counter()
                for value, coefficient in Q1d_multi(word, n, 'SO_odd').items():
                    sign, canonical = traces.so_canon(value)
                    if sign:
                        native[canonical] += Fraction((-1) ** flavour * orientation * sign, 2) * coefficient
                assert independent == clean(native), (n, source['power'], flavour, count)
                count += 1
            counts.append(count)
        results.append({'defining_dimension': n, 'power': source['power'],
                        'literal_columns_per_flavour': counts,
                        'all_columns_equal_before_summing': True})
        print('termwise_passed', n, source['power'], counts, round(time.monotonic() - start, 3), flush=True)
    output.write_text(json.dumps({'passed': True, 'source_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
                                 'cases': results, 'wall_seconds': round(time.monotonic() - start, 3)},
                                separators=(',', ':'), sort_keys=True) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    assert __debug__
    main(args.source, args.out)
