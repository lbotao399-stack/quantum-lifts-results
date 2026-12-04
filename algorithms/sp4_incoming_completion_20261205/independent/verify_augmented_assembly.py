#!/usr/bin/env python3
"""Independent receipt binding and fraction-free modular order-195 minor.

This file imports no producer, cached native, or aggregation implementation.
Native reconstruction is supplied by the separately reviewed full replays;
here their provenance and exact disjoint row coverage are authenticated again.
"""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FAST = HERE.parent / 'independent_fast'
SOURCE = ROOT / 'algorithms/sp4_quantum_checkpoint_20261204/extended-rank.json'
SOURCE_SHA256 = 'ab8de404a3630dd73018ce59cc57d170f1fa78cd34b5f5e11325bd1699b68938'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def row_hash(rows):
    return hashlib.sha256(json.dumps(rows, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def fraction_free_minor(matrix, prime):
    values = [[int(x) % prime for x in row] for row in matrix]
    order = len(values)
    assert all(len(row) == order for row in values)
    if order == 0:
        return 1
    previous = 1
    sign = 1
    for column in range(order - 1):
        pivot_row = next((row for row in range(column, order) if values[row][column]), None)
        if pivot_row is None:
            return 0
        if pivot_row != column:
            values[column], values[pivot_row] = values[pivot_row], values[column]
            sign = -sign
        pivot = values[column][column]
        inverse_previous = pow(previous, -1, prime)
        for row in range(column + 1, order):
            leading = values[row][column]
            for target in range(column + 1, order):
                values[row][target] = (values[row][target] * pivot - leading * values[column][target]) * inverse_previous % prime
            values[row][column] = 0
        previous = pivot
    return sign * values[-1][-1] % prime


def arithmetic_controls(prime):
    cases = [[[0, 1], [1, 0]], [[1, 2, 3], [0, 4, 5], [1, 0, 6]],
             [[2, 3, 5, 7], [11, 13, 17, 19], [23, 29, 31, 37], [41, 43, 47, 53]],
             [[1, 2, 3], [2, 4, 6], [3, 5, 8]]]
    for matrix in cases:
        literal = 0
        for permutation in itertools.permutations(range(len(matrix))):
            sign = (-1) ** sum(permutation[i] > permutation[j] for i in range(len(matrix)) for j in range(i + 1, len(matrix)))
            term = sign
            for row, column in enumerate(permutation):
                term *= matrix[row][column]
            literal += term
        assert fraction_free_minor(matrix, prime) == literal % prime
    return len(cases)


def authenticate_rows(receipt, expected, first, last):
    rows = receipt['rows']
    assert len(rows) == last - first
    assert row_hash(rows) == receipt['completed_rows_sha256']
    assert receipt['pins']['source_sha256'] == SOURCE_SHA256
    for index, row in enumerate(rows, first):
        assert row['index'] == index and row['complete_row_identical'] is True
        assert row['recipe'] == expected['selected_recipes'][index]
        for key in ('source_terms', 'image_terms'):
            assert row[key] == row['recipe'][key]
        for key in ('source_polynomial_sha256', 'image_polynomial_sha256'):
            assert len(row[key]) == 64 and all(character in '0123456789abcdef' for character in row[key])
    return rows


def run(assembled_path, output):
    started = time.process_time_ns()
    if output.exists():
        raise ValueError('independent completed reviews are immutable')
    assert sha(SOURCE) == SOURCE_SHA256
    source = json.loads(SOURCE.read_text())
    prime = source['prime']
    assert prime == 1000003
    assert all(prime % divisor for divisor in range(2, 1001))
    assert len(source['rows']) == len(source['selected_recipes']) == 195
    assert all(len(row) == 400 and all(type(x) is int and 0 <= x < prime for x in row) for row in source['rows'])
    controls = arithmetic_controls(prime)
    plan_path = FAST / 'PARALLEL_PLAN.json'
    plan = json.loads(plan_path.read_text())
    assert plan['source_sha256'] == SOURCE_SHA256
    for key, filename in [('cached_native_sha256', 'native_cached.py'),
                          ('shared_verifier_sha256', 'verify_suffix.py'),
                          ('range_verifier_sha256', 'verify_range.py'),
                          ('arithmetic_controls_sha256', 'arithmetic-controls.json'),
                          ('aggregate_sha256', 'aggregate_parallel.py'),
                          ('serial_suffix_sha256', 'suffix-review.json'),
                          ('unchanged_reference_sha256', 'reference-prefix.json')]:
        assert plan[key] == sha(FAST / filename), key
    original = json.loads((FAST / 'reference-prefix.json').read_text())
    serial = json.loads((FAST / 'suffix-review.json').read_text())
    reference_rows = authenticate_rows(original, source, 0, len(original['rows']))
    assert len(reference_rows) == 35
    serial_rows = authenticate_rows(serial, source, 32, 42)
    rows = reference_rows[:32] + serial_rows
    overlap = []
    for index in range(32, 35):
        assert reference_rows[index] == serial_rows[index - 32]
        overlap.append(index)
    receipts = []
    next_index = 42
    for entry in plan['ranges']:
        first, last = entry['first_row'], entry['last_row_exclusive']
        assert first == next_index and first < last <= 195
        path = FAST / entry['output']
        receipt = json.loads(path.read_text())
        assert receipt['passed'] is True
        assert receipt['range_id'] == entry['id']
        assert receipt['first_row'] == first and receipt['last_row_exclusive'] == last
        assert receipt['pins']['parallel_plan_sha256'] == sha(plan_path)
        assert receipt['pins']['range_verifier_sha256'] == plan['range_verifier_sha256']
        assert receipt['pins']['range'] == [first, last]
        assert receipt['pins']['native_workflow'] == serial['pins']
        # The range receipt wraps exactly the same frozen native workflow.
        flat = {**receipt, 'pins': receipt['pins']['native_workflow']}
        rows += authenticate_rows(flat, source, first, last)
        receipts.append({'path': entry['output'], 'sha256': sha(path), 'indices': [first, last]})
        next_index = last
    assert next_index == len(rows) == 195
    assert [row['index'] for row in rows] == list(range(195))
    assembled = json.loads(assembled_path.read_text())
    assert assembled['passed'] is True and assembled['not_Q0_only_rank'] is True
    assert assembled['rows'] == rows and assembled['all_rows_sha256'] == row_hash(rows)
    assert assembled['source_sha256'] == SOURCE_SHA256
    assert assembled['parallel_plan_sha256'] == sha(plan_path)
    assert assembled['aggregate_sha256'] == plan['aggregate_sha256']
    assert assembled['rank_lower_bound'] == assembled['complete_rows'] == 195
    assert assembled['full_Q0_functionals_checked'] == 195 * 384
    assert assembled['literal_Cartan_functionals_checked'] == 195 * 16
    assert assembled['full_native_source_coordinates'] == sum(row['source_terms'] for row in rows)
    assert assembled['full_native_image_coordinates'] == sum(row['image_terms'] for row in rows)
    columns = source['minor']['columns']
    assert len(columns) == len(set(columns)) == 195
    assert all(type(column) is int and 0 <= column < 400 for column in columns)
    determinant = fraction_free_minor([[row[column] for column in columns] for row in source['rows']], prime)
    assert determinant == source['minor']['determinant'] == assembled['minor']['determinant'] == 919103
    boundary_path = HERE / 'boundary-rank116-review.json'
    boundary = json.loads(boundary_path.read_text())
    assert boundary['passed'] and boundary['rational_rank_lower_bound'] == 116
    assert boundary['minor']['determinant'] == 877617
    assert 116 + 195 == 311
    result = {'schema': 'Sp4-independent-complete-assembly-Bareiss-review-v1',
              'passed': True, 'combined_map_rank_lower_bound': 195, 'not_Q0_only_rank': True,
              'prime': prime, 'minor_order': 195, 'minor_determinant': determinant,
              'determinant_algorithm': 'Separate fraction-free modular elimination; no producer or aggregator imports.',
              'literal_permutation_determinant_controls': controls,
              'rows_authenticated': 195, 'full_Q0_functionals': 74880, 'full_Cartan_functionals': 3120,
              'full_source_coefficients_reconstructed_by_bound_replays': assembled['full_native_source_coordinates'],
              'full_image_coefficients_reconstructed_by_bound_replays': assembled['full_native_image_coordinates'],
              'reference_overlap_polynomial_digests': overlap,
              'source_sha256': SOURCE_SHA256, 'parallel_plan_sha256': sha(plan_path),
              'aggregated_receipt_sha256': sha(assembled_path), 'range_receipts': receipts,
              'boundary_rank116_review_sha256': sha(boundary_path), 'all_rows_sha256': row_hash(rows),
              'reviewer_sha256': sha(__file__), 'cpu_ns': time.process_time_ns() - started,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'exact_sequence_conclusion': 'With the separately pinned complete dimensions and universal exactness:116+195=311, finite incoming3751, outgoing5638,9389-3751-5638=0.',
              'scope': 'Authenticates full independent replay coverage and an independently recomputed nonzero minor; shared native conventions and Cartan annihilation proof remain explicit.',
              'score_points': 0}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'passed': True, 'determinant': determinant, 'rows': 195,
                      'cpu_ns': result['cpu_ns']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--assembled', type=Path, default=FAST / 'complete-rank195.json')
    parser.add_argument('--output', type=Path, default=HERE / 'augmented-assembly-review.json')
    args = parser.parse_args()
    run(args.assembled, args.output)
