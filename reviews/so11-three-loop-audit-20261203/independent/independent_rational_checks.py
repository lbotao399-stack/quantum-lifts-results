#!/usr/bin/env python3
"""Independent exact arithmetic on the authenticated SO(11) certificate.

This imports no upstream code. It checks the stored rational matrix identities;
fresh Pfaffian and Q-action reconstruction is recorded separately.
"""
from fractions import Fraction
from pathlib import Path
import gzip
import hashlib
import json

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'sources/algorithms/dual_singlets_20261118/orthogonal_glueballs/so11_j36'


def read(name):
    return json.loads(gzip.decompress((SOURCE / (name + '.json.gz')).read_bytes()))


def rank(rows):
    pivots = {}
    for raw in rows:
        row = list(map(Fraction, raw))
        for column, pivot in sorted(pivots.items()):
            value = row[column]
            if value:
                row = [x - value * y for x, y in zip(row, pivot)]
        column = next((i for i, x in enumerate(row) if x), None)
        if column is not None:
            pivots[column] = [x / row[column] for x in row]
    return len(pivots)


def determinant(rows):
    matrix = [list(map(Fraction, row)) for row in rows]
    answer = Fraction(1)
    for i in range(len(matrix)):
        j = next((j for j in range(i, len(matrix)) if matrix[j][i]), None)
        if j is None:
            return Fraction()
        if i != j:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            answer = -answer
        pivot = matrix[i][i]
        answer *= pivot
        for j in range(i + 1, len(matrix)):
            coefficient = matrix[j][i] / pivot
            if coefficient:
                for k in range(i, len(matrix)):
                    matrix[j][k] -= coefficient * matrix[i][k]
    return answer


def main():
    case = read('second')['cases']['11']
    forward, relations = read('forward'), read('relations11')
    rows = case['rows']
    source = [[Fraction(x) for x in row['cartan']] for row in rows]
    scores = [Fraction(row['second_score']) for row in rows]
    fit = [Fraction(-1, 32), Fraction(-3, 16), Fraction(-1, 4)]
    assert all(sum(x * y for x, y in zip(row[:3], fit)) == score
               for row, score in zip(source, scores))
    selected = [1, 9, 18]
    weights = [135, -90, -90]
    rebuilt = [sum(weights[i] * source[index][j] for i, index in enumerate(selected))
               for j in range(257)]
    assert rebuilt == list(map(Fraction, forward['first_Cartan']))
    minor3 = determinant([source[i][:3] for i in selected])
    assert minor3 == -2717908992
    correction = sum(a * scores[i] for a, i in zip(weights, selected))
    assert correction == 25920
    assert Fraction(forward['third_before_finite_correction']) == -17280
    assert -17280 + correction == 8640
    assert rank(source) == 3
    assert rank([row + [score] for row, score in zip(source, scores)]) == 3
    assert rank([row + [score] for row, score in zip(source, scores)]
                + [rebuilt + [Fraction(17280)]]) == 4
    matrix29 = [[row['probe_values'][column] for column in relations['minor_columns']]
                for row in relations['independent']]
    minor29 = determinant(matrix29)
    assert len(matrix29) == 29
    assert minor29 == Fraction(relations['minor_determinant']) != 0
    assert all(Fraction(row['residual']) == 0 for row in relations['independent'])
    result = {
        'passed': True,
        'scope': 'Independent Python Fraction arithmetic; fresh source regeneration is separate.',
        'source_rows': len(source),
        'first_residue_coordinates': len(rebuilt),
        'first_residue_residual_nonzero': 0,
        'correction_weights': weights,
        'correction_selected_rows_zero_based': selected,
        'rank_cartan': 3,
        'rank_cartan_and_second_pairing': 3,
        'rank_with_third_obstruction': 4,
        'minor3': str(minor3),
        'relation_minor29': str(minor29),
        'complete_finite_relation_rows': 29,
        'finite_dual_fit': list(map(str, fit)),
        'finite_correction': str(correction),
        'uncorrected_third': '-17280',
        'third_differential_coefficient': '8640',
        'inputs': {name: hashlib.sha256((SOURCE / (name + '.json.gz')).read_bytes()).hexdigest()
                   for name in ('second', 'forward', 'relations11')},
    }
    output = HERE / 'independent_rational_checks.json'
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
