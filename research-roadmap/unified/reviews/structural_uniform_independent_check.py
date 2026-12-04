#!/usr/bin/env python3
"""Independent Fraction-polynomial audit of the uniform exact certificate.

This does not import the uniform implementation, its FLINT polynomials,
its interpolation, or its adjugate.  Explicit elimination in the stated
three-coordinate minor checks every full row over Q[p].
"""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import hashlib
import json

ROOT = Path(__file__).resolve().parents[3]
HERE = ROOT / 'algorithms/structural_uniform_20261204'
FROZEN = ROOT / 'algorithms/structural_reduction_20261204'
COUNT = 0


def check(value, label):
    global COUNT
    assert value, label
    COUNT += 1


def poly(values):
    values = list(map(F, values))
    while values and not values[-1]:
        values.pop()
    return tuple(values)


def add(*values):
    answer = [F(0)] * max((len(value) for value in values), default=0)
    for value in values:
        for i, x in enumerate(value):
            answer[i] += x
    return poly(answer)


def scale(value, number):
    return poly([number * x for x in value])


def multiply(left, right):
    if not left or not right:
        return ()
    answer = [F(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            answer[i + j] += x * y
    return poly(answer)


def evaluate(value, number):
    result = F(0)
    for x in reversed(value):
        result = result * number + x
    return result


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def core(word):
    return tuple(tuple(trace) for trace in word if tuple(trace) != (1, 1, 0, 0, 0))


def main():
    symbolic = read(HERE / 'symbolic-relations.json')
    uniform = read(HERE / 'uniform-certificate.json')
    check(symbolic['status'] == uniform['status'] == 'passed', 'both complete certificates passed')
    rows = [[poly(value) for value in row] for row in symbolic['all_56_ordered_rows']]
    scores = list(map(poly, symbolic['all_56_second_scores']))
    first = list(map(poly, uniform['complete_ordered_first_image_polynomials']))
    check(len(rows) == 56 and all(len(row) == 257 for row in rows), 'complete finite relation matrix')
    check(len(first) == 257 and len(scores) == 56, 'complete first image and score vectors')
    check(max(len(value) - 1 for row in rows for value in row) <= 3, 'ordered row degree bound')
    check(max(len(value) - 1 for value in scores) <= 4, 'second score degree bound')
    check(max(len(value) - 1 for value in first) <= 5, 'first image degree bound')
    expected = [[(-3,), (4,), (-4, 6)], [(-3,), (4,), (1, 5)], [(), (-1,), (-1,)]]
    chosen = [1, 9, 18]
    check([[rows[i][j] for j in range(3)] for i in chosen]
          == [[poly(x) for x in row] for row in expected], 'stated exact three-coordinate minor')
    divisor = poly([-15, 3])
    functional = [poly([1152, -1488, 240]), poly([816, -144]), poly([-768, 144])]
    for i, row in enumerate(rows):
        # Solve the first two equations explicitly, then the third; these
        # are 3(p-5) times the three row-combination coefficients.
        weights = [
            add(scale(row[2], 3), scale(row[1], -3), multiply(poly([-3, 5]), row[0])),
            add(multiply(poly([8, -6]), row[0]), scale(row[1], 3), scale(row[2], -3)),
            scale(multiply(poly([-5, 1]), add(scale(row[0], 4), scale(row[1], 3))), -1),
        ]
        for j in range(257):
            check(multiply(divisor, row[j])
                  == add(*(multiply(weights[k], rows[index][j]) for k, index in enumerate(chosen))),
                  ('full row-span identity', i, j))
        check(multiply(divisor, scores[i])
              == add(*(multiply(weights[k], scores[index]) for k, index in enumerate(chosen))),
              ('entire presentation-kernel score identity', i))
        check(scores[i] == add(*(multiply(row[j], functional[j]) for j in range(3))),
              ('complete polynomial dual identity', i))
    cleared_weights = [poly([0, F(-45, 2), F(15, 2)]), poly([0, -15]), poly([0, 75, -15])]
    for j in range(257):
        check(multiply(poly([-5, 1]), first[j])
              == add(*(multiply(weight, rows[index][j])
                       for index, weight in zip(chosen, cleared_weights))),
              ('complete first continuation', j))
    raw = scale(multiply(poly([-2, 1]), poly([-18, -1, 1])), -360)
    finite = scale(multiply(poly([0, -2, 1]), poly([-5, 1])), 1080)
    total = scale(multiply(poly([-2, 1]), poly([9, -7, 1])), 720)
    check(raw == poly(uniform['normalized_raw_third_polynomial']), 'raw third exact polynomial')
    check(finite == poly(uniform['normalized_finite_correction_polynomial']), 'finite correction exact polynomial')
    check(add(raw, finite) == total == poly(uniform['normalized_third_polynomial']), 'full third exact polynomial')
    check(multiply(poly([-5, 1]), finite)
          == add(*(multiply(weight, scores[index])
                   for index, weight in zip(chosen, cleared_weights))), 'finite correction divided exactly')

    basis = list(map(core, symbolic['complete_ordered_basis_at_p6']))
    source_manifest = read(FROZEN / 'IMPLEMENTATION.json')['source_sha256']
    records = []
    for power in range(6, 14):
        suffix = 'final' if power in (6, 9, 10) else 'uniform'
        work = FROZEN / 'work' / f'p{power}-{suffix}-20261204'
        certificate = read(work / 'certificate.json')
        execution = read(work / 'execution.json')
        relations = read(work / 'relations.json')
        check(execution['source_sha256'] == source_manifest, ('unchanged construction implementation', power))
        check(execution['certificate_sha256'] == digest(work / 'certificate.json'), ('exact execution certificate hash', power))
        check(certificate['relations_sha256'] == digest(work / 'relations.json'), ('exact relations hash', power))
        check(certificate['source_sha256'] == digest(work / 'source.json'), ('exact source hash', power))
        positions = {core(word): i for i, word in enumerate(relations['complete_stable_quotient_basis'])}
        check(set(positions) == set(basis) and len(positions) == 257, ('complete stabilized core set', power))
        factor = F(factorial(power - 6), 2**(power - 6))
        for j, word in enumerate(basis):
            check(evaluate(first[j], power) == factor * F(certificate['source_action']['complete_first_trace'][positions[word]]),
                  ('independent exact first-coordinate evaluation', power, j))
        check(evaluate(raw, power) == F(factorial(power - 6), (-2)**(power - 6))
              * F(certificate['canonical_raw_third_pairing']), ('independent raw-third evaluation', power))
        check(evaluate(total, power) == factor * F(certificate['third_differential_in_original_S_convention']),
              ('independent original-normalization third evaluation', power))
        if power in (6, 9, 10):
            check(execution['status'] == 'passed' and execution['independent_verification'] is True,
                  ('complete required panel/harder task', power))
            check(execution['targeted_corruptions_rejected'] == 7, ('all targeted corruptions rejected', power))
        records.append({'power': power, 'rank_parameter': power + 5,
                        'execution_status': execution['status'],
                        'original_third': certificate['third_differential_in_original_S_convention'],
                        'execution_sha256': digest(work / 'execution.json')})
    # The endpoint identities used by the degree proof, without extending
    # factorials to negative integers or deleting p=6 from the domain.
    for degree in range(1, 8):
        falling = poly([1])
        for k in range(degree):
            falling = multiply(falling, poly([-6-k, 1]))
        for power in range(6, 6 + degree):
            check(evaluate(falling, power) == 0, ('exact lower-endpoint absence', degree, power))
    check(poly([9, -7, 1]) == add(multiply(poly([-6, 1]), poly([-1, 1])), poly([3])),
          'all-p positivity identity')
    result = {'passed': True, 'checks': COUNT,
              'arithmetic': 'Python Fraction polynomials; explicit row elimination; no imported uniform solver or interpolation',
              'whole_row_coordinate_identities': 56 * 257,
              'whole_score_span_and_dual_identities': 112,
              'whole_first_continuation_identities': 257,
              'grid_records': records,
              'required_panel_and_two_harder_tasks_passed': True,
              'all_21_targeted_corruptions_rejected': True,
              'formula': '2^(p-6)/(p-6)! * 720*(p-2)*(p*p-7*p+9)',
              'source_sha256': {name: digest(HERE / name) for name in
                                ['symbolic-relations.json', 'uniform-certificate.json',
                                 'normalized_coefficients.py', 'build_relations.py',
                                 'check_uniform.py', 'UNIFORM_PROOF.md', 'DUAL_PROOF.md']}}
    Path(__file__).with_name('2026-12-04-structural-uniform-check.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key not in ('source_sha256', 'grid_records')}, indent=2))


if __name__ == '__main__':
    main()
