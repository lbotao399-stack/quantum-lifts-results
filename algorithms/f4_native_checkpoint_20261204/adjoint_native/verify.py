#!/usr/bin/env python3
"""Independent integer reconstruction of the complete adjoint input."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
NATIVE = HERE / '../../f4_resume_20261204/native26.json.gz'
NATIVE_SHA = '49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0'


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def product(left, right):
    size = len(left)
    out = [[0] * size for _ in range(size)]
    for i in range(size):
        for k, value in enumerate(left[i]):
            if value:
                for j, factor in enumerate(right[k]):
                    out[i][j] += value * factor
    return out


def determinant(matrix):
    rows = [[Fraction(x) for x in row] for row in matrix]
    result = Fraction(1)
    for column in range(len(rows)):
        chosen = next(i for i in range(column, len(rows)) if rows[i][column])
        if chosen != column:
            rows[column], rows[chosen] = rows[chosen], rows[column]
            result = -result
        value = rows[column][column]
        result *= value
        for i in range(column + 1, len(rows)):
            factor = rows[i][column] / value
            if factor:
                for j in range(column + 1, len(rows)):
                    rows[i][j] -= factor * rows[column][j]
                rows[i][column] = 0
    return [result.numerator, result.denominator]


def main(path, out):
    resource.setrlimit(resource.RLIMIT_AS, (512 * 1024**2, 512 * 1024**2))
    resource.setrlimit(resource.RLIMIT_CPU, (90, 95))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    plan = json.loads((HERE / 'plan.json').read_text())
    for filename, expected in plan['source_sha256'].items():
        assert hashlib.sha256((HERE / filename).read_bytes()).hexdigest() == expected, filename
    assert hashlib.sha256(NATIVE.read_bytes()).hexdigest() == NATIVE_SHA
    result = json.loads(gzip.decompress(path.read_bytes()))
    value = result['scientific']
    assert result['plan_sha256'] == hashlib.sha256((HERE / 'plan.json').read_bytes()).hexdigest()
    assert result['scientific_sha256'] == digest(value)
    assert result['producer_sha256'] == hashlib.sha256((HERE / 'build.py').read_bytes()).hexdigest()
    assert value['native26_sha256'] == NATIVE_SHA
    assert value['basis_count'] == value['representation_dimension'] == 52
    assert value['basis_changed'] is False and value['normalization_changed'] is False
    source = json.loads(gzip.decompress(NATIVE.read_bytes()))
    native = []
    for entries in source['matrices']:
        matrix = [[0] * 26 for _ in range(26)]
        for i, j, entry in entries:
            exact = Fraction(entry)
            assert exact.denominator == 1
            matrix[i][j] = exact.numerator
        native.append(matrix)
    assert len(native) == 52
    denominator = value['common_coefficient_denominator']
    assert type(denominator) is int and denominator > 0
    adjoint = []
    for entries in value['matrices']:
        matrix = [[0] * 52 for _ in range(52)]
        seen = set()
        for i, j, numerator, divisor in entries:
            assert 0 <= i < 52 and 0 <= j < 52 and (i, j) not in seen
            assert type(numerator) is int and type(divisor) is int and divisor > 0
            assert denominator % divisor == 0
            assert fraction_pair(numerator, divisor) == [numerator, divisor]
            matrix[i][j] = numerator * (denominator // divisor)
            seen.add((i, j))
        adjoint.append(matrix)
    assert len(adjoint) == 52
    positions = value['native_coordinate_positions']
    assert len(positions) == len(set(positions)) == 52
    assert all(type(i) is int and 0 <= i < 676 for i in positions)
    selected = [[matrix[position // 26][position % 26] for position in positions] for matrix in native]
    assert determinant(selected) == value['native_basis_minor_determinant']
    assert value['native_basis_minor_determinant'][0] != 0
    gram = [[sum(native[a][i][j] * native[b][j][i] for i in range(26) for j in range(26))
             for b in range(52)] for a in range(52)]
    assert gram == value['invariant_form']
    assert determinant(gram) == value['invariant_form_determinant']
    assert value['invariant_form_determinant'][0] != 0
    for a in range(52):
        assert sum(adjoint[a][i][i] for i in range(52)) == 0
        invariant = product(gram, adjoint[a])
        assert all(invariant[i][j] + invariant[j][i] == 0 for i in range(52) for j in range(52))
        for b in range(52):
            left, right = product(native[a], native[b]), product(native[b], native[a])
            support = [(c, adjoint[a][c][b]) for c in range(52) if adjoint[a][c][b]]
            for i in range(26):
                for j in range(26):
                    rebuilt = sum(coefficient * native[c][i][j] for c, coefficient in support)
                    assert rebuilt == denominator * (left[i][j] - right[i][j]), (a, b, i, j)
            left, right = product(adjoint[a], adjoint[b]), product(adjoint[b], adjoint[a])
            for i in range(52):
                for j in range(52):
                    rebuilt = sum(coefficient * adjoint[c][i][j] for c, coefficient in support)
                    assert rebuilt == left[i][j] - right[i][j], (a, b, i, j, 'adjoint identity')
    assert value['ordered_commutators_reconstructed'] == 2704
    assert value['full_native26_entries_reconstructed'] == 1827904
    assert value['nonzero_adjoint_entries'] == sum(len(entries) for entries in value['matrices'])
    report = {'schema': 'independent-full-native-adjoint-check-v1', 'passed': True,
              'input_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
              'scientific_sha256': result['scientific_sha256'],
              'native26_sha256': NATIVE_SHA,
              'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'native_basis_rank': 52, 'native26_commutator_entries_checked': 1827904,
              'adjoint_commutator_entries_checked': 7311616,
              'trace_form_entries_checked': 2704,
              'invariant_form_identity_entries_checked': 140608,
              'traceless_adjoint_matrices_checked': 52,
              'common_coefficient_denominator': denominator,
              'points_claimed': 0, 'complete_invariant_basis_claimed': False,
              'resources': {'CPU_ns': time.process_time_ns() - cpu,
                            'wall_ns': time.monotonic_ns() - wall,
                            'peak_RSS_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}}
    out.write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
    print(json.dumps(report), flush=True)


def fraction_pair(numerator, denominator):
    exact = Fraction(numerator, denominator)
    return [exact.numerator, exact.denominator]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, nargs='?', default=HERE / 'adjoint52.json.gz')
    parser.add_argument('--out', type=Path, default=HERE / 'verification.json')
    args = parser.parse_args()
    main(args.input, args.out)
