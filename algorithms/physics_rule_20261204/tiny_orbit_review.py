#!/usr/bin/env python3
"""Independent literal orbit-set check of the integer orbit counter.

For each low-charge control, enumerate every ordered exponent assignment
to N eigenvalues, sort its N triples, and retain the resulting set.  This
uses neither the production unbounded-knapsack recurrence nor permutation
characters/Jacobi--Trudi.  The full held-out calculation is the separately
recorded C++ orbit reconstruction; these checks audit its counting direction,
zero padding, trace removal and flavour highest-weight extraction.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def ordered_compositions(total, slots):
    if total < 0:
        return ()
    if slots == 1:
        return ((total,),)
    return tuple((first,) + tail for first in range(total + 1)
                 for tail in ordered_compositions(total - first, slots - 1))


@lru_cache(None)
def literal_orbits(colours, a, b, c):
    if min(a, b, c) < 0:
        return 0
    assignments = product(ordered_compositions(a, colours),
                          ordered_compositions(b, colours),
                          ordered_compositions(c, colours))
    return len({tuple(sorted(zip(*assignment))) for assignment in assignments})


def verify(binary):
    records = []
    all_terms = 0
    for colours in (4, 5, 6):
        output = subprocess.check_output([str(binary), str(colours), '1', '2'], text=True)
        result = json.loads(output)
        assert result['colours'] == colours
        for sector in result['sectors']:
            multiplicity = 0
            for term in sector['weyl_terms']:
                a, b, c = term['weight']
                expected = [literal_orbits(colours, a - (mask & 1), b - ((mask >> 1) & 1), c - ((mask >> 2) & 1))
                            for mask in range(8)]
                assert expected == term['trace_removal_terms']
                traceless = sum((-1) ** mask.bit_count() * value for mask, value in enumerate(expected))
                assert traceless == term['traceless_weight_multiplicity']
                multiplicity += term['sign'] * traceless
                all_terms += 8
            assert multiplicity == sector['complete_classical_multiplicity']
            records.append(dict(colours=colours, m=sector['m'], native_theta=[sector['m']] * 3,
                                Y=sector['Y'], j=sector['j'], complete_classical_multiplicity=multiplicity,
                                independently_checked_orbit_terms=48))
    return dict(records=records, orbit_terms=all_terms,
                unique_literal_orbit_counts=literal_orbits.cache_info().currsize)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path)
    parser.add_argument('--output', type=Path, default=HERE / 'tiny-orbit-review.json')
    args = parser.parse_args()
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix='scalar-orbit-review-') as directory:
        binary = args.binary
        if binary is None:
            binary = Path(directory) / 'orbit-verifier'
            subprocess.run(['c++', '-O2', '-std=c++17', str(HERE / 'orbit_verifier.cpp'), '-o', str(binary)], check=True)
        result = verify(binary)
    result.update(status='passed', implementation='literal ordered exponent assignments and complete permutation-orbit sets',
                  independent_from=['production knapsack recurrence', 'Jacobi--Trudi/cycle-character rule'],
                  shared_mathematical_inputs=['trace/traceless representation splitting', 'flavour Weyl highest-weight formula'],
                  verifier_source_sha256=hashlib.sha256((HERE / 'orbit_verifier.cpp').read_bytes()).hexdigest(),
                  review_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  seconds=time.monotonic() - start)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    main()
