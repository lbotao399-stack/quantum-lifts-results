#!/usr/bin/env python3
"""Independently rebuild every selected full Q0 image in native coordinates.

This checker imports no packed arithmetic. It uses original native Taylor
tuples, original flavour word actions and the upstream native differential,
then reconstructs the specified integer functionals. The literal Pfaffian
contraction inventory is a disclosed shared input, justified by the exact
rank identity. All rational projector divisors are inverted at the good
prime; modular zeros are not promoted to rational polynomial identities.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import relations as native_input
sys.path.insert(0, str(ROOT / 'algorithms/primitive_search_continuation_20261204'))
from project_parent_highest_weight import apply as flavour

P = 1000003
SUBSETS = tuple(sorted(s for size in range(1, 4) for s in combinations(range(3), size)))
LETTER_CODES = {(0, 0, s): i for i, s in enumerate(SUBSETS)}
DOMAIN = b'sp4-incoming-packed-full-image-v1\0'


def reduce(row):
    return {word: coefficient % P for word, coefficient in row.items() if coefficient % P}


def project(row):
    for first, second, shift in ((1, 2, 2), (0, 2, 3), (0, 1, 2)):
        accumulator = Counter(row)
        numerator, denominator = 1, 1
        raised = row
        for order in range(1, 15):
            raised = reduce(flavour(raised, first, second))
            if not raised:
                break
            numerator = -numerator
            denominator *= order * (native_input.WEIGHT[first + 2] - native_input.WEIGHT[second + 2] + shift + order - 1)
            lowered = raised
            for _ in range(order):
                lowered = reduce(flavour(lowered, second, first))
            coefficient = numerator * pow(denominator, -1, P) % P
            for word, value in lowered.items():
                accumulator[word] += coefficient * value
        else:
            raise AssertionError('Raising failed to terminate at the exact total-degree bound')
        row = reduce(accumulator)
    assert not reduce(flavour(row, 0, 1))
    assert not reduce(flavour(row, 1, 2))
    return row


@lru_cache(maxsize=120000)
def functional(word):
    payload = bytearray([len(word)])
    for trace in word:
        payload.append(len(trace))
        payload.extend(LETTER_CODES[letter] for letter in trace)
    digest = hashlib.sha256(DOMAIN + bytes(payload)).digest()
    return int.from_bytes(digest[:8], 'big') % 384, 1 if digest[8] & 1 else -1


def determinant(matrix):
    # Separate standard-library modular Gaussian elimination, no FLINT rank.
    rows = [list(row) for row in matrix]
    value = 1
    for j in range(len(rows)):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j] % P)
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            value = -value
        entry = rows[j][j] % P
        value = value * entry % P
        inverse = pow(entry, -1, P)
        for i in range(j + 1, len(rows)):
            multiplier = rows[i][j] * inverse % P
            if multiplier:
                rows[i] = [(a - multiplier * b) % P for a, b in zip(rows[i], rows[j])]
    return value % P


def run(source, destination, soft_cpu):
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    data = json.loads(source.read_text())
    assert data['prime'] == P
    assert data['complete_goal'] == (len(data['rows']) == data['goal'])
    assert data['original_source_pins'] == native_input.pins()
    assert data['feature_domain_hex'] == DOMAIN.hex() and data['buckets'] == 384
    assert tuple(data['weight']) == native_input.WEIGHT
    assert data['length'] in (11, 12)
    assert data['goal'] in (116, 195, 196)
    assert len(data['rows']) == len(data['selected_recipes'])
    columns = data['minor']['columns']
    assert len(columns) == len(set(columns)) == len(data['rows']) == data['minor']['order']
    assert all(isinstance(j, int) and 0 <= j < 384 for j in columns)
    assert all(len(row) == 384 for row in data['rows'])
    source_sha = native_input.sha(source)
    script_sha = native_input.sha(__file__)
    native_definitions = native_input.native.source_inputs()
    if destination.exists():
        result = json.loads(destination.read_text())
        assert result['source_sha256'] == source_sha and result['verifier_sha256'] == script_sha
        assert result['original_source_pins'] == native_input.pins()
        assert result['native_definition_inputs'] == native_definitions
    else:
        result = {'schema': 'independent-full-native-identity-image-replay-v1',
                  'source_sha256': source_sha, 'verifier_sha256': script_sha,
                  'original_source_pins': native_input.pins(), 'length': data['length'],
                  'native_definition_inputs': native_definitions,
                  'input_search_goal': data['goal'],
                  'input_search_goal_achieved': data['complete_goal'],
                  'certified_rank_lower_bound': len(data['rows']),
                  'rows': [], 'runs': [], 'passed': False}
    for i in range(len(result['rows']), len(data['rows'])):
        if time.process_time_ns() - cpu >= soft_cpu * 10**9:
            break
        recipe = data['selected_recipes'][i]
        letters = tuple((0, 0, SUBSETS[code]) for code in recipe['letters'])
        assert len(letters) == data['length']
        assert tuple(sum(i in theta for _, _, theta in letters) for i in range(3)) == (8, 3, 3)
        relation = native_input.relation(letters, 4, recipe['pattern'], native_input.canonical_literal)
        projected = project(reduce(relation))
        image = reduce(native_input.native.q(projected))
        values = [0] * 384
        for word, coefficient in image.items():
            position, sign = functional(word)
            values[position] += coefficient * sign
        values = [v % P for v in values]
        assert values == data['rows'][i], (data['length'], i)
        assert len(projected) == recipe['source_terms_mod_prime']
        assert len(image) == recipe['image_terms_mod_prime']
        result['rows'].append({'index': i, 'source_terms': len(projected), 'image_terms': len(image),
                               'all_functionals_identical': True})
        native_input.write_json(destination, result)
        if (i + 1) % 10 == 0 or i + 1 == len(data['rows']):
            print(json.dumps({'stage': 'independent_complete_row', 'length': data['length'],
                              'done': i + 1, 'total': len(data['rows']),
                              'cpu_seconds': (time.process_time_ns() - cpu) / 10**9,
                              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
    result['passed'] = len(result['rows']) == len(data['rows'])
    if result['passed']:
        columns = data['minor']['columns']
        actual = determinant([[r[j] for j in columns] for r in data['rows']])
        assert actual == data['minor']['determinant'] and actual
        result['minor'] = {'prime': P, 'order': len(columns), 'determinant': actual,
                           'method': 'independent stdlib modular Gaussian elimination'}
        result['full_image_coordinates'] = sum(r['image_terms'] for r in result['rows'])
        result['functional_entries'] = len(data['rows']) * 384
    result['runs'].append({'cpu_ns': time.process_time_ns() - cpu,
                          'wall_ns': time.monotonic_ns() - wall,
                          'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          'rows_at_end': len(result['rows'])})
    native_input.write_json(destination, result)
    print(json.dumps({'length': data['length'], 'passed': result['passed'], 'rows': len(result['rows'])}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--soft-cpu', type=int, default=525)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    run(args.source, args.out, args.soft_cpu)
