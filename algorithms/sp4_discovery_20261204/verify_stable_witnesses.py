#!/usr/bin/env python3
"""Independent literal replay of the two published stable witness polynomials.

The constructors are not imported.  This checks their exact first-jet
closure, all nine highest equations, and their two stable separators.
Finite Pfaffian-identity and full descendant-span proofs remain separate.
"""
from fractions import Fraction
import argparse
import gzip
import json
from pathlib import Path
import random
import resource
import time

import numpy as np

import casimir_omega as independent
from stream_packet import WordInterner, read_rows

native = independent.native
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def load(path):
    path = Path(path)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == '.gz' else data)


def literal_cartan_coefficient(row, rank, seed):
    """Exact full defining matrices with one exterior generator in each term."""
    rng = random.Random(seed)
    letters = sorted({letter for word in row for trace in word for letter in trace})
    matrices = {}
    size = 2 * rank
    form = np.zeros((size, size), dtype=object)
    form[:rank, rank:] = np.eye(rank, dtype=object)
    form[rank:, :rank] = -np.eye(rank, dtype=object)
    for letter in letters:
        diagonal = [rng.randrange(-3, 4) for _ in range(rank)]
        matrix = np.diag(np.asarray(diagonal + [-value for value in diagonal], dtype=object))
        assert not np.any(matrix.T @ form + form @ matrix)
        matrices[letter] = matrix
    total = Fraction(0)
    for word, coefficient in row.items():
        assert sum(independent.odd(letter) for trace in word for letter in trace) == 1
        value = coefficient
        for trace in word:
            matrix = np.eye(size, dtype=object)
            for letter in trace:
                matrix = matrix @ matrices[letter]
            value *= sum(matrix[i, i] for i in range(size))
        total += value
    return total


def verify(directory_a, directory_b, output):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    results = {}
    inputs = {}
    for label, directory, weight, expected_terms in [
        ('a', Path(directory_a), [1, 0, 7, 2, 2], 1414),
        ('b', Path(directory_b), [1, 1, 6, 2, 2], 7974),
    ]:
        path = directory / 'polynomial.json.gz'
        receipt_path = directory / 'receipt.json'
        inputs[str(path.resolve())] = native.sha256(path)
        inputs[str(receipt_path.resolve())] = native.sha256(receipt_path)
        receipt = load(receipt_path)
        row = WordInterner().row(load(path)['polynomial'])
        assert len(row) == expected_terms == receipt['polynomial_terms']
        letter_count = 0
        for word, coefficient in row.items():
            assert coefficient
            assert independent.canonical_literal(word) == (1, word)
            assert sum(map(len, word)) == 12
            found = [0] * 5
            for trace in word:
                for a, b, theta in trace:
                    assert a + b + len(theta) == 1
                    found[0] += a; found[1] += b
                    for flavour in theta:
                        found[2 + flavour] += 1
                    letter_count += 1
            assert found == weight
        assert not independent.q_literal(row)
        operators = [(2, 3), (3, 4), (0, 1)] + [(i, j) for i in (2, 3, 4) for j in (0, 1)]
        for i, j in operators:
            assert not independent.unit(row, i, j), (label, i, j)
        record = {'native_weight': weight, 'native_trace_terms': len(row),
                  'all_literal_canonical_and_weight_checks_passed': True,
                  'first_jet_letter_occurrences_checked': letter_count,
                  'exact_literal_Q0_residual_terms': 0,
                  'all_nine_independent_highest_operators': operators,
                  'all_nine_exact_residual_terms': 0}
        if label == 'a':
            value = literal_cartan_coefficient(row, rank=6, seed=12461)
            assert value == -4339200
            record['stable_separator'] = {
                'type': 'full exact defining Sp(6) Cartan matrix contraction with one exterior generator',
                'rank': 6, 'seed': 12461, 'exact_coefficient': str(value),
                'every_matrix_symplectic_condition_checked': True}
        else:
            word = native.decoded(receipt['detector_word'])
            assert len(word) == 6 and all(len(trace) == 2 for trace in word)
            assert row[word] == -6
            record['stable_separator'] = {
                'type': 'six-trace coefficient', 'native_word': native.encoded(word),
                'exact_coefficient': str(row[word]),
                'boundary_annihilation': 'The literal Q0 splits letters within existing traces and preserves trace count. A nonzero canonical length-eleven source has at most five traces because every one-letter defining Sp trace vanishes. Therefore every boundary has zero coefficient on this six-trace word.'}
        results[label] = record
    assert all(native.sha256(Path(path)) == digest for path, digest in inputs.items())
    dependencies = [Path(__file__).resolve(), HERE / 'casimir_omega.py', HERE / 'stream_packet.py',
                    ROOT / 'algorithms/native_solver_20261204/sp3_verify.py',
                    ROOT / 'algorithms/native_solver_20261204/sp3_native.py']
    result = {'passed': True, 'scope': 'Independent complete literal polynomial checks and stable separators only.',
        'constructor_functions_imported': False,
        'operator_implementation': 'Independent casimir_omega.unit letter formulas, distinct from descendant_relations.apply used by the witness constructors.',
        'witnesses': results, 'input_sha256': inputs,
        'source_pins': {str(path.relative_to(ROOT)): native.sha256(path) for path in dependencies},
        'finite_Pfaffian_identity_and_complete_descendant_span_proofs_checked_here': False,
        'resources': {'wall_ns': time.monotonic_ns() - start_wall,
                      'self_cpu_ns': time.process_time_ns() - start_cpu,
                      'ru_maxrss_kib_not_aggregate': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}}
    native.save_json(output, result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--a', type=Path, required=True)
    parser.add_argument('--b', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    verify(args.a, args.b, args.out)
