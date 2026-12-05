#!/usr/bin/env python3
"""Check all shared rows of the retained four-point and extended trials.

This is a consistency check between production outputs. It does not replace
the separate reconstruction of complete native polynomials and Cartan values.
"""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(recipe):
    letters = recipe['letters']
    assert len(letters) == 12 and all(type(x) is int and 0 <= x < 7 for x in letters)
    assert recipe['pattern'] in (0, 1, 2)
    return tuple(letters), recipe['pattern']


def main(source, output):
    prior_path = HERE / 'augmented-rank.json'
    prior = json.loads(prior_path.read_text())
    current = json.loads(source.read_text())
    frozen = json.loads((HERE / 'FOUR_POINT_ATTEMPT.json').read_text())
    assert sha(prior_path) == frozen['checkpoint_sha256']
    assert prior['prime'] == current['prime'] == 1000003
    assert tuple(prior['weight']) == tuple(current['weight']) == (0, 0, 8, 3, 3)
    assert prior['length'] == current['length'] == 12
    assert prior['cartan_assignments'] == current['cartan_assignments'][:4]
    rows = {}
    for recipe, row in zip(prior['selected_recipes'], prior['rows']):
        assert len(row) == 388 and key(recipe) not in rows
        rows[key(recipe)] = row
    checked = []
    for index, (recipe, row) in enumerate(zip(current['selected_recipes'], current['rows'])):
        identity = key(recipe)
        if identity in rows:
            assert row[:388] == rows[identity], index
            checked.append(index)
    if current['complete_goal']:
        assert len(checked) >= 184
    result = {'schema': 'sp4-extended-Cartan-prefix-comparison-v1', 'passed': True,
              'four_point_sha256': sha(prior_path), 'extended_source_sha256': sha(source),
              'verifier_sha256': sha(Path(__file__)), 'matching_rows': len(checked),
              'checked_coordinates': 388 * len(checked), 'extended_row_indices': checked,
              'complete_extended_construction': current['complete_goal'],
              'scope': 'Every shared full-image feature and every original Cartan value agree; this is not an independent native-polynomial reconstruction.'}
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['passed', 'matching_rows', 'checked_coordinates']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=HERE / 'extended-rank.json')
    parser.add_argument('--out', type=Path, default=HERE / 'prefix-agreement.json')
    args = parser.parse_args()
    main(args.source, args.out)
