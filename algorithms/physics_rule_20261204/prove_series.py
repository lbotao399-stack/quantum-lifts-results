#!/usr/bin/env python3
"""Derive and certify the registered scalar multiplicity generating series.

This checks an exact finite polynomial identity after a proved uniform
denominator bound. It is not the independent native target verifier.
"""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import rule

HERE = Path(__file__).resolve().parent


def multiply(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i + j] += a * b
    return result


def denominator(weights):
    result = [1]
    for weight in weights:
        factor = [0] * (weight + 1)
        factor[0], factor[-1] = 1, -1
        result = multiply(result, factor)
    return result


def quotient_series(numerator, weights, last):
    result = [0] * (last + 1)
    for degree, coefficient in numerator.items():
        if degree <= last:
            result[degree] = coefficient
    for weight in weights:
        for degree in range(weight, last + 1):
            result[degree] += result[degree - weight]
    return result


def main():
    # Domain and prediction implementation were published before native checks.
    registered = json.loads((HERE / 'registration.json').read_text())
    assert sha256((HERE / 'rule.py').read_bytes()).hexdigest() == \
        registered['prediction_only_code_sha256']
    through = 421
    actual = {n: [rule.cycle_index_prediction(n, m)
                  for m in range(through + 1)] for n in (4, 5, 6)}
    weights = {4: (2,), 5: (2, 4, 6, 10),
               6: (2, 4, 4, 6, 6, 6, 10)}
    numerators = {4: {0: 1}, 5: {0: 1, 8: 1, 13: 1, 15: 1}}
    den6 = denominator(weights[6])
    # Construct the numerator directly, then prove equality through the
    # complete coefficient range allowed by the denominator theorem.
    convolution = [sum(c * actual[6][m - i]
                       for i, c in enumerate(den6) if i <= m)
                   for m in range(through + 1)]
    numerators[6] = {m: c for m, c in enumerate(convolution) if c}
    assert max(numerators[6]) == 29
    assert all(c > 0 for c in numerators[6].values())
    for n in (4, 5, 6):
        rebuilt = quotient_series(numerators[n], weights[n], through)
        assert rebuilt == actual[n]
    assert numerators[6][7] == 3
    assert all(actual[6][m] == 0 for m in (1, 3, 5))
    assert actual[5][13] == 1
    assert all(actual[5][m] == 0 for m in range(1, 13, 2))
    # All candidate denominators divide (1-t^60)^7, and their numerators
    # have degree strictly less than their denominators. The exact
    # quasipolynomial theorem bounds the true common numerator by degree421.
    # 422 equal coefficients therefore prove equality for every m, not a fit.
    for n in (4, 5, 6):
        assert all(60 % w == 0 for w in weights[n])
        assert len(weights[n]) <= 7
        assert max(numerators[n]) < sum(weights[n])
    from math import comb
    recurrence_checks = []
    for n in (4, 5, 6):
        values = actual[n] + [rule.cycle_index_prediction(n, m)
                              for m in range(422, 482)]
        for m in range(2, 62):
            assert sum((-1) ** k * comb(7, k) * values[m + 60 * k]
                       for k in range(8)) == 0
        recurrence_checks.append({'group': f'SU({n})',
                                  'starts': [2, 61], 'step': 60,
                                  'order': 7, 'checks': 60})
    report = {
        'status': 'passed exact generating-series identity',
        'scope': 'Registered full scalar flavour-singlet multiplicities, m>=1',
        'method': 'Proved common denominator plus exact coefficient identity; not independent native target verification',
        'common_denominator': '(1-t^60)^7',
        'true_common_numerator_degree_bound': 421,
        'exact_initial_coefficients_compared': 422,
        'formulas': [
            {'group': f'SU({n})',
             'denominator_weights': list(weights[n]),
             'numerator': [[m, c] for m, c in sorted(numerators[n].items())],
             'coefficient_sequence_m0_through_421': actual[n]}
            for n in (4, 5, 6)
        ],
        'uniform_recurrence_controls': recurrence_checks,
        'first_odd_nonzero': [
            {'group': 'SU(4)', 'result': 'none at every odd m'},
            {'group': 'SU(5)', 'm': 13, 'j': 78, 'multiplicity': 1},
            {'group': 'SU(6)', 'm': 7, 'j': 42, 'multiplicity': 3}
        ],
        'SU6_leading_quasipolynomial_coefficient': str(Fraction(1, 103680)),
        'code_sha256': {name: sha256((HERE / name).read_bytes()).hexdigest()
                        for name in ('rule.py', 'prove_series.py')},
        'registration_sha256': sha256((HERE / 'registration.json').read_bytes()).hexdigest(),
        'scientific_limit': 'The native quotient identification and all-order claim are proved separately; this arithmetic certificate alone is not a cohomology proof.'
    }
    (HERE / 'series_certificate.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'status': report['status'],
                      'coefficients': 422 * 3,
                      'first_odd_nonzero': report['first_odd_nonzero']}, indent=2))


if __name__ == '__main__':
    main()
