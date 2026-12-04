#!/usr/bin/env python3
"""Exact finite-identity transport for the Sp4 descendant audit.

This is a construction tool, not a positive primitivity claim.  Every input
identity must have its complete native bounded-CRT certificate.  Linear
substitution in its adjoint letters preserves the finite trace ideal.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
import sp3_native as native
from sp3_verify import canonical_literal
from flint import fmpz_mat, nmod_mat
import super_transport as transport


def read(path):
    path = Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_text())


def decode(entries):
    return {native.decoded(word): Fraction(value) for value, word in entries}


def encode(row):
    return [[str(value), native.encoded(word)] for word, value in sorted(row.items()) if value]


def integral(row):
    den = math.lcm(*(value.denominator if isinstance(value, Fraction) else 1 for value in row.values()))
    ans = {word: int(value * den) for word, value in row.items() if value}
    g = math.gcd(*ans.values()) if ans else 1
    return {word: value // g for word, value in ans.items()}


def combine(rows, coefficients):
    result = Counter()
    for row, coefficient in zip(rows, coefficients):
        if coefficient:
            for word, value in row.items():
                result[word] += coefficient * value
    return {word: value for word, value in result.items() if value}


def letter_operation(letter, operation):
    a, b, theta = letter
    tag, i, j = operation
    if tag in ('A', 'B'):
        return transport.letter_action(letter, i, j, reverse=(tag == 'B'))
    if tag == 'multiply_z':
        return (a + (i == 0), b + (i == 1), theta), (a, b)[i] + 1
    if tag == 'multiply_theta':
        if i in theta:
            return None
        return (a, b, tuple(sorted(theta + (i,)))), (-1) ** (len(theta) + sum(k < i for k in theta))
    if tag == 'contract_z':
        if not (a, b)[i]:
            return None
        new = (a - (i == 0), b - (i == 1), theta)
        return (new, 1) if sum(new[:2]) + len(new[2]) else None
    if tag == 'contract_theta':
        if i not in theta:
            return None
        new = (a, b, tuple(k for k in theta if k != i))
        # Conjugated by the same suspension diagonal as the registered A.
        factor = (-1) ** (len(theta) - 1 + theta.index(i))
        return (new, factor) if sum(new[:2]) + len(new[2]) else None
    if tag == 'Etheta':
        if i == j:
            return (letter, 1) if i in theta else None
        if j not in theta or i in theta:
            return None
        remaining = tuple(k for k in theta if k != j)
        factor = (-1) ** (theta.index(j) + sum(k < i for k in remaining))
        return (a, b, tuple(sorted(remaining + (i,)))), factor
    if tag == 'Ez':
        if i == j:
            factor = (a, b)[i]
            return (letter, factor) if factor else None
        if not (a, b)[j]:
            return None
        new = (a + (i == 0) - (j == 0), b + (i == 1) - (j == 1), theta)
        return new, (a, b)[i] + 1
    raise ValueError(operation)


@lru_cache(maxsize=100000)
def word_operation(word, operation):
    odd = operation[0] in ('A', 'B', 'contract_theta', 'multiply_theta')
    result, preceding = Counter(), 0
    for trace_index, trace in enumerate(word):
        for position, letter in enumerate(trace):
            term = letter_operation(letter, operation)
            if term is not None:
                new, factor = term
                changed = word[:trace_index] + (trace[:position] + (new,) + trace[position + 1:],) + word[trace_index + 1:]
                sign, canonical = canonical_literal(changed)
                if sign:
                    result[canonical] += factor * sign * (-1) ** (preceding if odd else 0)
            preceding += transport.parity(letter)
    return tuple((word, value) for word, value in result.items() if value)


def apply(row, operation):
    result = Counter()
    for word, coefficient in row.items():
        for changed, value in word_operation(word, operation):
            result[changed] += coefficient * value
    return {word: value for word, value in result.items() if value}


def transport_row(row, kind):
    if kind == 'a':
        row = apply(row, ('contract_z', 0, 0))
    elif kind == 'b':
        row = apply(row, ('contract_theta', 0, 0))
    else:
        raise ValueError(kind)
    for i, direction in ((1, 0), (1, 1), (2, 0), (2, 1)):
        row = apply(row, ('A', i, direction))
    if kind == 'a':
        row = apply(row, ('Ez', 0, 1))
    return integral(row)


def weight(word):
    result = [0] * 5
    for trace in word:
        for a, b, theta in trace:
            result[0] += a
            result[1] += b
            for i in theta:
                result[2 + i] += 1
    return tuple(result)


def independent_equations(columns, prime=1000003, with_keys=False):
    """Select independent rows of a rational linear map using modular pivots.

    The exact nullspace is reconstructed from the selected original integer
    rows, and then checked against the complete original map below.  Modular
    rank never substitutes for an exact zero proof.
    """
    equations = defaultdict(dict)
    for index, column in enumerate(columns):
        for key, value in column.items():
            if value:
                equations[key][index] = int(value)
    echelon, selected, selected_keys = {}, [], []
    for key, equation in equations.items():
        row = {i: value % prime for i, value in equation.items() if value % prime}
        while row:
            pivot = min(row)
            if pivot not in echelon:
                inverse = pow(row[pivot], -1, prime)
                echelon[pivot] = {i: value * inverse % prime for i, value in row.items()}
                selected.append([equation.get(i, 0) for i in range(len(columns))])
                selected_keys.append(key)
                break
            factor = row[pivot]
            for i, value in echelon[pivot].items():
                changed = (row.get(i, 0) - factor * value) % prime
                if changed:
                    row[i] = changed
                else:
                    row.pop(i, None)
        if len(selected) == len(columns):
            break
    return (selected, selected_keys) if with_keys else selected


def highest_combinations(rows):
    operators = [('Etheta', 0, 1), ('Etheta', 1, 2), ('Ez', 0, 1)]
    operators += [('A', i, direction) for i, direction in product(range(3), range(2))]
    columns = []
    for row in rows:
        column = {}
        for index, operation in enumerate(operators):
            for word, value in apply(row, operation).items():
                column[index, word] = value
        columns.append(column)
    selected = independent_equations(columns)
    matrix = fmpz_mat(selected) if selected else fmpz_mat(0, len(rows))
    kernel, count = matrix.nullspace()
    result, recipes = [], []
    for column in range(count):
        recipe = [int(kernel[i, column]) for i in range(len(rows))]
        divisor = math.gcd(*recipe)
        recipe = [value // divisor for value in recipe]
        assert not combine(columns, recipe), 'An untested map row invalidates the modular selection.'
        value = integral(combine(rows, recipe))
        if value:
            result.append(value)
            recipes.append(recipe)
    return result, recipes, {'input_rows': len(rows), 'selected_equation_rank': len(selected),
                            'coefficient_kernel_dimension': count, 'nonzero_highest_rows': len(result),
                            'all_nine_raising_operators_checked_exactly': True}


def highest_combinations_sequential(rows):
    """Intersect the same nine exact kernels one at a time to bound memory."""
    operators = [('Etheta', 0, 1), ('Etheta', 1, 2), ('Ez', 0, 1)]
    operators += [('A', i, direction) for i, direction in product(range(3), range(2))]
    input_count, stages, started = len(rows), [], time.monotonic()
    for operation in operators:
        word_operation.cache_clear()
        columns = [apply(row, operation) for row in rows]
        selected = independent_equations(columns)
        matrix = fmpz_mat(selected) if selected else fmpz_mat(0, len(rows))
        kernel, count = matrix.nullspace()
        new_rows, recipes = [], []
        for column in range(count):
            recipe = [int(kernel[i, column]) for i in range(len(rows))]
            divisor = math.gcd(*recipe)
            recipe = [value // divisor for value in recipe]
            assert not combine(columns, recipe), 'Incomplete exact kernel.'
            value = integral(combine(rows, recipe))
            if value:
                new_rows.append(value)
                recipes.append(recipe)
        stage = {'operation': operation, 'input_rows': len(rows),
                 'selected_equation_rank': len(selected), 'kernel_dimension': count,
                 'nonzero_output_rows': len(new_rows), 'recipes': recipes}
        stages.append(stage)
        rows = new_rows
        print(json.dumps({'stage': 'sequential_highest', **{key: value for key, value in stage.items()
                          if key != 'recipes'}, 'seconds': time.monotonic() - started}), flush=True)
    for row in rows:
        for operation in operators:
            assert not apply(row, operation), 'A previous exact kernel was lost.'
    return rows, stages, {'input_rows': input_count, 'nonzero_highest_rows': len(rows),
                         'all_nine_raising_operators_checked_exactly': True,
                         'method': 'sequential exact intersections, complete residual recheck'}


def solve(inputs, kind, output):
    started = time.monotonic()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    rows, provenance = [], []
    for path in inputs:
        record = read(path)
        assert record['proof']['passed']
        assert record['proof']['crt_modulus'] > 2 * record['proof']['integer_absolute_bound']
        for index, value in enumerate(record['polynomials']):
            row = transport_row(decode(value), kind)
            if row:
                rows.append(row)
                provenance.append({'input': str(path), 'input_sha256': native.sha256(path), 'row': index})
        print(json.dumps({'stage': 'finite_identity_transport', 'kind': kind,
                          'input': str(path), 'rows': len(rows),
                          'terms': sum(map(len, rows)), 'seconds': time.monotonic() - started}), flush=True)
    wanted = (1, 0, 7, 2, 2) if kind == 'a' else (1, 1, 6, 2, 2)
    assert all(weight(word) == wanted for row in rows for word in row)
    native.save_json(output / 'transported.json.gz', {'kind': kind, 'weight': wanted,
                     'rows': [encode(row) for row in rows], 'provenance': provenance})
    highest, recipes, control = highest_combinations(rows)
    images = [native.q(row) for row in highest]
    selected, selected_words = independent_equations(images, with_keys=True)
    rank = len(selected)
    if rank:
        source_columns = native.pivots(nmod_mat(selected, 1000003))
        square = [[row[index] % 1000003 for index in source_columns] for row in selected]
        determinant = int(nmod_mat(square, 1000003).det())
        assert len(source_columns) == rank and determinant
    else:
        source_columns, determinant = [], 1
    rank_certificate = {'prime': 1000003, 'rank': rank, 'source_columns': source_columns,
                        'coordinate_words': [native.encoded(word) for word in selected_words],
                        'determinant': determinant}
    native.save_json(output / 'highest.json.gz', {'kind': kind, 'weight': wanted,
                     'rows': [encode(row) for row in highest], 'recipes': recipes,
                     'images': [encode(row) for row in images], 'highest_control': control,
                     'rank_certificate': rank_certificate})
    receipt = {'passed_transport_and_highest_checks': True, 'kind': kind, 'weight': wanted,
               'highest_control': control, 'Q_image_rank_lower_bound': rank,
               'terminal_relation_multiplicity': 9 if kind == 'a' else 13,
               'source_relation_multiplicity': 17 if kind == 'a' else 12,
               'claim': 'Finite identities and exact highest vectors only; no complete descendant exclusion inferred.',
               'seconds': time.monotonic() - started,
               'source_sha256': native.sha256(__file__)}
    native.save_json(output / 'receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--identities', type=Path, nargs='+', required=True)
    parser.add_argument('--kind', choices=('a', 'b'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    solve(args.identities, args.kind, args.output)
