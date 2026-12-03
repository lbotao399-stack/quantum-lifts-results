#!/usr/bin/env python3
"""Rebuild a genuine degree14 SO13 Pfaffian and compare Dot's full tail moments."""
from fractions import Fraction
import argparse
from pathlib import Path
import gzip
import json
import sys
import time

HERE = Path(__file__).resolve().parent


def dot_key_and_sign(word):
    traces = [''.join(letter * count for letter, count in zip('ABCDE', weight)) for weight in word]
    odd = [trace for trace, weight in zip(traces, word) if (weight[0] + weight[1]) % 2]
    assert len(set(odd)) == len(odd)
    sign = (-1) ** sum(a > b for i, a in enumerate(odd) for b in odd[i + 1:])
    return '.'.join(sorted(traces)), sign


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, required=True)
    parser.add_argument('--dot-tail', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    SOURCE = args.source_dir.resolve()
    sys.path.insert(0, str(SOURCE))
    from orthogonal_glueball_second_sources import Relation
    from terminal_commutators import words
    start = time.monotonic()
    case = json.loads(gzip.decompress((SOURCE / 'orthogonal_glueballs/so11_j36/second.json.gz').read_bytes()))['cases']['13']
    assert len(case['rows']) == 1
    expected = case['rows'][0]
    relation = Relation(7, expected['spec'])
    assert relation.pf_degree == 14 > 13
    dotpath = args.dot_tail
    dot = {key: Fraction(value) for key, value in json.loads(dotpath.read_text())['gamma']}
    coordinates = []
    native = {}
    for word in words((5, 5, 2, 2, 2)):
        coefficient = relation.commuting_coefficient(word)
        key, sign = dot_key_and_sign(word)
        # Dot's Gamma includes two per trace. The total length16 gives
        # the common colour-plane rotation sign(-1)^8=+1.
        value = coefficient * sign * 2 ** len(word)
        assert key not in native
        native[key] = value
        coordinates.append([key, str(value), str(dot.get(key, 0))])
    assert len(native) == 257
    assert not (set(dot) - set(native))
    ratios = {dot.get(key, 0) / value for key, value in native.items() if value}
    assert len(ratios) == 1, sorted(ratios)
    multiplier = next(iter(ratios))
    assert multiplier
    assert all(dot.get(key, 0) == multiplier * value for key, value in native.items())
    # Independently rebuild the entire separate distinct-plane coordinate row.
    rebuilt_cartan = [str(relation.cartan(word)) for word in words((5, 5, 2, 2, 2))]
    assert rebuilt_cartan == expected['cartan']
    relation.clear()
    result = {
        'passed': True,
        'group': 'SO(13)',
        'target_power': 7,
        'pfaffian_degree': 14,
        'defining_colours': 13,
        'source_specification': expected['spec'],
        'full_commuting_coordinates': len(native),
        'dot_nonzero_coordinates': len(dot),
        'pfaffian_nonzero_coordinates': sum(bool(x) for x in native.values()),
        'dot_tail_over_pfaffian': str(multiplier),
        'distinct_plane_coordinates_rebuilt': len(rebuilt_cartan),
        'coordinates': coordinates,
        'seconds': time.monotonic() - start,
        'scope': 'Full Cartan restriction membership in a genuine finite-colour relation; this is not an equality of unprojected ordered-trace representatives',
    }
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key != 'coordinates'}, indent=2))


if __name__ == '__main__':
    main()
