#!/usr/bin/env python3
"""Independent integer replay of every saved Pfaffian highest-row combination.

This verifier does not import the constructor or its linear-combination,
normalization, differential, or highest-weight routines.  The starting rows
carry universal Pfaffian/graded-commutator recipes.  Their finite-identity
theorem is separate from this exact verification of all subsequent linear
combinations, including each otherwise easy-to-miss gcd normalization.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import time

import ijson


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def decode(entries, intern):
    row = {}
    for coefficient, encoded in entries:
        word = tuple(tuple((int(a), int(b), tuple(map(int, theta)))
                           for a, b, theta in trace) for trace in encoded)
        word = intern.setdefault(word, word)
        assert word not in row
        value = int(coefficient)
        assert value
        row[word] = value
    return row


def normalized_integer_combination(rows, coefficients):
    assert len(rows) == len(coefficients)
    answer = {}
    for row, coefficient in zip(rows, coefficients):
        coefficient = int(coefficient)
        if coefficient:
            for word, value in row.items():
                answer[word] = answer.get(word, 0) + coefficient * value
    answer = {word: value for word, value in answer.items() if value}
    divisor = math.gcd(*answer.values()) if answer else 1
    assert divisor > 0
    return {word: value // divisor for word, value in answer.items()}, divisor


def main(source, highest, destination):
    started = time.monotonic()
    intern, rows = {}, []
    with gzip.open(source, 'rb') as stream:
        for entry in ijson.items(stream, 'rows.item'):
            rows.append(decode(entry, intern))
    with gzip.open(source, 'rb') as stream:
        recipe_count = sum(1 for _ in ijson.items(stream, 'recipes.item'))
    assert recipe_count == len(rows)
    with gzip.open(highest, 'rt') as stream:
        target = json.load(stream)
    input_rows = len(rows)
    print(json.dumps({'stage': 'independent_provenance_start',
                      'source_rows': input_rows, 'source_recipes': recipe_count,
                      'unique_words': len(intern)}), flush=True)
    stages = []
    for number, stage in enumerate(target['sequential_recipes']):
        assert len(rows) == stage['input_rows']
        new_rows, divisors = [], []
        for recipe in stage['recipes']:
            row, divisor = normalized_integer_combination(rows, recipe)
            assert row
            new_rows.append(row)
            divisors.append(str(divisor))
        assert len(new_rows) == stage['nonzero_output_rows']
        rows = new_rows
        record = {'operation': stage['operation'],
                  'input_rows': stage['input_rows'], 'output_rows': len(rows),
                  'normalization_divisors': divisors}
        stages.append(record)
        print(json.dumps({'stage': 'independent_integer_combinations',
                          'number': number, 'operation': stage['operation'],
                          'output_rows': len(rows),
                          'seconds': round(time.monotonic() - started, 3)}),
              flush=True)
    expected = [decode(entry, intern) for entry in target['rows']]
    assert len(rows) == len(expected)
    assert all(actual == saved for actual, saved in zip(rows, expected))
    result = {
        'passed': True, 'kind': target['kind'], 'source_rows': input_rows,
        'source_pfaffian_commutator_recipes_retained': recipe_count,
        'stages': stages, 'complete_final_rows_reconstructed': len(rows),
        'complete_final_polynomials_match': True,
        'constructor_linear_algebra_imported': False,
        'finite_identity_theorem': 'Every starting row is a rank-eight fundamental-index Pfaffian identity with one fresh homogeneous adjoint input replaced by a graded Lie commutator.',
        'scope': 'Exact linear-combination provenance, including every gcd normalization. Q images and highest equations have a separate independent replay. This receipt does not independently regenerate the initial Pfaffian contraction polynomials.',
        'source_sha256': digest(source), 'highest_sha256': digest(highest),
        'code_sha256': digest(Path(__file__)),
        'seconds': round(time.monotonic() - started, 3),
    }
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({key: result[key] for key in
                      ('passed', 'complete_final_rows_reconstructed', 'seconds')}),
          flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--highest', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    options = parser.parse_args()
    assert __debug__
    main(options.source, options.highest, options.out)
