#!/usr/bin/env python3
"""Check the original full cubic and metric directly, without constructing colour maps."""
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
from itertools import permutations
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
NATIVE = HERE / '../../f4_resume_20261204/native26.json.gz'
NATIVE_SHA = '49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0'
CUBIC_SHA = '03ad3705cc69c129c53b4c6b2e43891e910b2c619a7f6a9bf24070b821937221'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    resource.setrlimit(resource.RLIMIT_AS, (256 * 1024**2, 256 * 1024**2))
    resource.setrlimit(resource.RLIMIT_CPU, (30, 35))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    assert sha(NATIVE) == NATIVE_SHA and sha(HERE / 'cubic.json') == CUBIC_SHA
    native = json.loads(gzip.decompress(NATIVE.read_bytes()))
    raw = json.loads((HERE / 'cubic.json').read_text())
    assert raw['k'] == '28/3'
    cubic = {(i, j, k): Fraction(value) for i, j, k, value in raw['cubic']}
    assert len(cubic) == len(raw['cubic'])
    assert all(value.denominator == 1 and value for value in cubic.values())
    assert all(0 <= i < 26 and 0 <= j < 26 and 0 <= k < 26 for i, j, k in cubic)
    for indices, value in cubic.items():
        assert all(cubic.get(order) == value for order in permutations(indices))
    metric = [[Fraction(0) for _ in range(26)] for _ in range(26)]
    for i, j, value in native['form']:
        metric[i][j] = Fraction(value)
    assert all(metric[i][j] == metric[j][i] for i in range(26) for j in range(26))
    rows = [row[:] + [Fraction(i == j) for j in range(26)] for i, row in enumerate(metric)]
    determinant = Fraction(1)
    for column in range(26):
        chosen = next(i for i in range(column, 26) if rows[i][column])
        if chosen != column:
            rows[column], rows[chosen] = rows[chosen], rows[column]
            determinant = -determinant
        value = rows[column][column]
        determinant *= value
        rows[column] = [x / value for x in rows[column]]
        for i in range(26):
            if i != column and rows[i][column]:
                factor = rows[i][column]
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[column])]
    inverse = [row[26:] for row in rows]
    assert all(sum(metric[i][k] * inverse[k][j] for k in range(26)) == (i == j)
               for i in range(26) for j in range(26))
    assert len(native['matrices']) == 52
    for a, entries in enumerate(native['matrices']):
        source_rows = {}
        matrix = [[Fraction(0) for _ in range(26)] for _ in range(26)]
        for i, j, value in entries:
            value = Fraction(value)
            source_rows.setdefault(i, []).append((j, value))
            matrix[i][j] = value
        assert all(sum(matrix[k][i] * metric[k][j] + metric[i][k] * matrix[k][j]
                       for k in range(26)) == 0 for i in range(26) for j in range(26)), a
        residual = Counter()
        for indices, coefficient in cubic.items():
            for slot in range(3):
                for target, value in source_rows.get(indices[slot], ()):
                    new_indices = indices[:slot] + (target,) + indices[slot + 1:]
                    residual[new_indices] += coefficient * value
        assert not {indices: value for indices, value in residual.items() if value}, a
    result = {'schema': 'f4-full-cubic-and-metric-direct-input-check-v1',
              'passed': True, 'native26_sha256': NATIVE_SHA, 'cubic_sha256': CUBIC_SHA,
              'verifier_sha256': sha(Path(__file__)), 'native_generator_count': 52,
              'cubic_nonzero_entries': len(cubic), 'cubic_symmetric': True,
              'cubic_invariance_full_coordinate_count': 52 * 26**3,
              'metric_invariance_full_coordinate_count': 52 * 26**2,
              'metric_inverse_entries_checked': 26**2,
              'metric_determinant': [determinant.numerator, determinant.denominator],
              'inverse_metric': [[i, j, value.numerator, value.denominator]
                                 for i, row in enumerate(inverse) for j, value in enumerate(row) if value],
              'normalization_changed': False, 'cubic_scalar_k_used_as_divisor': False,
              'colour_projection_constructed': False, 'network_candidates_evaluated': 0,
              'resources': {'CPU_ns': time.process_time_ns() - cpu,
                            'wall_ns': time.monotonic_ns() - wall,
                            'peak_RSS_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}}
    (HERE / 'input-verification.json').write_text(json.dumps(result, sort_keys=True, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'inverse_metric'}), flush=True)


if __name__ == '__main__':
    main()
