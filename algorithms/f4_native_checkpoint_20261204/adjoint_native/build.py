#!/usr/bin/env python3
"""Derive the full adjoint representation in the unchanged native basis over Q."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from math import lcm
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
NATIVE = HERE / '../../f4_resume_20261204/native26.json.gz'
NATIVE_SHA = '49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0'


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def fraction_json(value):
    value = Fraction(value)
    return [value.numerator, value.denominator]


def inverse(matrix):
    size = len(matrix)
    rows = [[Fraction(x) for x in row] + [Fraction(i == j) for j in range(size)]
            for i, row in enumerate(matrix)]
    determinant = Fraction(1)
    for column in range(size):
        chosen = next(i for i in range(column, size) if rows[i][column])
        if chosen != column:
            rows[column], rows[chosen] = rows[chosen], rows[column]
            determinant = -determinant
        divisor = rows[column][column]
        determinant *= divisor
        rows[column] = [x / divisor for x in rows[column]]
        for i in range(size):
            if i != column and rows[i][column]:
                factor = rows[i][column]
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[column])]
    return [row[size:] for row in rows], determinant


def selected_positions(generators):
    basis = {}
    for source in generators:
        row = {26 * i + j: Fraction(value) for (i, j), value in source.items()}
        for pivot, old in basis.items():
            factor = row.get(pivot, 0)
            if factor:
                for position, value in old.items():
                    row[position] = row.get(position, 0) - factor * value
                    if not row[position]:
                        del row[position]
        assert row, 'The original native basis is linearly dependent'
        pivot = min(row)
        divisor = row[pivot]
        basis[pivot] = {position: value / divisor for position, value in row.items()}
    return list(basis)


def multiply(left, right):
    indexed = {}
    for (i, j), value in right.items():
        indexed.setdefault(i, []).append((j, value))
    out = {}
    for (i, k), value in left.items():
        for j, factor in indexed.get(k, ()):
            out[i, j] = out.get((i, j), 0) + value * factor
    return {key: value for key, value in out.items() if value}


def commutator(left, right):
    out = multiply(left, right)
    for key, value in multiply(right, left).items():
        out[key] = out.get(key, 0) - value
        if not out[key]:
            del out[key]
    return out


def main(out):
    resource.setrlimit(resource.RLIMIT_AS, (512 * 1024**2, 512 * 1024**2))
    resource.setrlimit(resource.RLIMIT_CPU, (60, 65))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    plan = json.loads((HERE / 'plan.json').read_text())
    for filename, expected in plan['source_sha256'].items():
        assert hashlib.sha256((HERE / filename).read_bytes()).hexdigest() == expected, filename
    assert hashlib.sha256(NATIVE.read_bytes()).hexdigest() == NATIVE_SHA
    source = json.loads(gzip.decompress(NATIVE.read_bytes()))
    assert len(source['matrices']) == 52
    generators = []
    for entries in source['matrices']:
        matrix = {(i, j): Fraction(value) for i, j, value in entries}
        assert len(matrix) == len(entries) and all(value.denominator == 1 for value in matrix.values())
        assert all(0 <= i < 26 and 0 <= j < 26 for i, j in matrix)
        generators.append({key: int(value) for key, value in matrix.items()})
    positions = selected_positions(generators)
    assert len(positions) == 52
    selected = [[source.get(divmod(position, 26), 0) for position in positions]
                for source in generators]
    inv, determinant = inverse(selected)
    inverse_columns = [[(j, inv[j][a]) for j in range(52) if inv[j][a]] for a in range(52)]
    adjoint = [dict() for _ in range(52)]
    all_denominators = []
    for a in range(52):
        for b in range(52):
            bracket = commutator(generators[a], generators[b])
            observed = [bracket.get(divmod(position, 26), 0) for position in positions]
            coordinates = [sum((observed[j] * value for j, value in column), Fraction(0))
                           for column in inverse_columns]
            rebuilt = {}
            for c, value in enumerate(coordinates):
                if value:
                    adjoint[a][c, b] = value
                    all_denominators.append(value.denominator)
                    for key, factor in generators[c].items():
                        rebuilt[key] = rebuilt.get(key, 0) + value * factor
            rebuilt = {key: value for key, value in rebuilt.items() if value}
            assert rebuilt == bracket, (a, b, 'Full native commutator reconstruction failed')
    gram = [[sum(value * generators[b].get((j, i), 0)
                 for (i, j), value in generators[a].items()) for b in range(52)] for a in range(52)]
    _, gram_determinant = inverse(gram)
    matrices = [[[i, j, value.numerator, value.denominator]
                 for (i, j), value in sorted(matrix.items())] for matrix in adjoint]
    scientific = {
        'schema': 'f4-full-adjoint-in-original-native-basis-v1',
        'native26_sha256': NATIVE_SHA,
        'basis_count': 52, 'representation_dimension': 52,
        'matrix_convention': 'matrices[a][c,b] is the coefficient of original T_c in T_a T_b - T_b T_a; each stored entry is [c,b,numerator,denominator].',
        'basis_changed': False, 'normalization_changed': False,
        'native_coordinate_positions': positions,
        'native_basis_minor_determinant': fraction_json(determinant),
        'matrices': matrices,
        'common_coefficient_denominator': lcm(*all_denominators),
        'invariant_form': gram,
        'invariant_form_convention': 'The unchanged trace form Tr_26(T_a T_b); no rescaling.',
        'invariant_form_determinant': fraction_json(gram_determinant),
        'ordered_commutators_reconstructed': 2704,
        'full_native26_entries_reconstructed': 2704 * 676,
        'nonzero_adjoint_entries': sum(map(len, matrices)),
        'scope': 'The full 52-dimensional adjoint representation only; no invariant-basis completeness or score claim.'}
    result = {'scientific': scientific, 'scientific_sha256': digest(scientific),
              'plan_sha256': hashlib.sha256((HERE / 'plan.json').read_bytes()).hexdigest(),
              'producer_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'resources': {'CPU_ns': time.process_time_ns() - cpu,
                            'wall_ns': time.monotonic_ns() - wall,
                            'peak_RSS_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}}
    out.parent.mkdir(parents=True, exist_ok=True)
    temporary = out.with_name(out.name + '.tmp')
    temporary.write_bytes(gzip.compress((json.dumps(result, sort_keys=True, separators=(',', ':')) + '\n').encode(), mtime=0))
    temporary.replace(out)
    print(json.dumps({'output': str(out), 'scientific_sha256': result['scientific_sha256'],
                      'common_denominator': scientific['common_coefficient_denominator'],
                      'nonzero_adjoint_entries': scientific['nonzero_adjoint_entries'],
                      'resources': result['resources']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE / 'adjoint52.json.gz')
    main(parser.parse_args().out)
