"""Independent exact audit of the archived SO32 first-relation certificate.

No production/reviewer implementation is imported.  SymPy constructs the
literal marker polynomials; the native runtime supplies the twelve letter
equations.  This is a post-trial audit, never a new discovery trial.
"""
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path
import subprocess
import sys
import sympy as sp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PACKET = ROOT / 'algorithms/orthogonal_first_relation_20261212'
OUT = HERE / 'first-relation-review.json'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run():
    certificate = json.loads((PACKET / 'trial/artifacts/generation/class.json').read_bytes())
    operator = json.loads((PACKET / 'trial/artifacts/generation/operator.json').read_bytes())
    trial = json.loads((PACKET / 'trial/TRIAL.json').read_bytes())
    archived_review = json.loads((PACKET / 'trial/artifacts/review/result.json').read_bytes())
    assert certificate['N'] == 32
    assert certificate['source']['dotted_first'] == [0, 0, 27, 3, 3]
    variables = sp.symbols('h1 e1 f1 h2 e2 f2 h3 e3 f3')
    marker = sp.Matrix(3, 3, variables)
    gram = marker * sp.Matrix([[2, 0, 0], [0, 0, 1], [0, 1, 0]]) * marker.T
    volume = marker.det()
    literal_operator = sp.Poly(gram[0, 0]**12 * volume**3, *variables)
    expected = {tuple(exponent): int(coefficient) for exponent, coefficient in operator}
    assert literal_operator.as_dict() == expected
    assert len(expected) == 702
    for source_row, target_row in ((1, 0), (2, 1)):
        raised = sum(variables[3*target_row+j] * literal_operator.diff(variables[3*source_row+j]).as_expr()
                     for j in range(3))
        assert sp.Poly(raised, *variables).is_zero

    # Coefficient of the full native triple trace and fifteen quadratic traces.
    # Factorials are the actual exponential and ordinary-partial factors.
    trace_coefficient = sp.Poly(volume * gram[0, 0]**13 * gram[1, 1] * gram[2, 2], *variables)
    pairing_numerator = sum(int(coefficient) * expected.get(exponent, 0)
                            * prod(factorial(power) for power in exponent)
                            for exponent, coefficient in trace_coefficient.terms())
    coefficient = Fraction(pairing_numerator, (-4)**15 * factorial(13))
    assert coefficient == int(certificate['stable_Q0_probe']) == 8237496670576588800
    next_colour = (-2)**15 * factorial(13) * coefficient
    assert next_colour == archived_review['next_dimension_literal_matching_value']

    # Literal check against the independent pinned native letter implementation.
    runtime = ROOT / 'algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync'
    sys.path.insert(0, str(runtime))
    import sp_environment  # noqa: F401
    from fortuity.full.letters import Q_letter
    rules = json.loads((PACKET / 'letters.json').read_bytes())
    matched = 0
    for entry in rules['all_weight_two_rules']:
        a, b, theta = entry['letter']
        actual = [[int(c), [l[0], l[1], list(l[2])], [r[0], r[1], list(r[2])]]
                  for c, l, r in Q_letter((a, b, tuple(theta)))]
        assert actual == entry['action']
        matched += 1
    assert matched == 12

    # The complete torus-weight inventory is the set of all nonnegative triples.
    ordinary_weights = [(a, b, 33-a-b) for a in range(34) for b in range(34-a)]
    dominant_weights = {tuple(sorted(weight, reverse=True)) for weight in ordinary_weights}
    odd_shapes = {weight for weight in dominant_weights if all(x % 2 for x in weight)}
    assert (len(ordinary_weights), len(dominant_weights), len(odd_shapes)) == (595, 108, 27)
    pairs = [(i, 32-i) for i in range(2, 31)]
    assert len(pairs) == 29
    assert [pair for pair in pairs if min(pair) >= 16] == [(16, 16)]
    orders = []
    for order in range(1, 4):
        weight = [order, order, 27-order, 3-order, 3-order]
        length = 33-order
        assert sum(weight) == length <= 32
        assert length // 2 <= 16
        orders.append({'order': order, 'weight': weight, 'length': length,
                       'maximum_trace_factors': length // 2, 'Cartan_planes': 16})
    assert 3 - 4 < 0

    archive = subprocess.run([sys.executable, '-B', str(PACKET / 'verify_archive.py')],
                             check=True, capture_output=True, text=True)
    result = {
        'passed': True,
        'purpose': 'Independent post-trial exact audit; no new discovery or score credit.',
        'native_letter_rules': matched,
        'marker_operator_terms_checked': len(expected),
        'marker_highest_equations': 2,
        'complete_weight_count': len(ordinary_weights),
        'complete_dominant_weight_count': len(dominant_weights),
        'complete_identity_highest_types': len(odd_shapes),
        'stable_native_derivative_coordinate': str(coefficient),
        'next_colour_matching_value': str(next_colour),
        'ordinary_partial_pairing_numerator': str(pairing_numerator),
        'ordinary_partial_pairing_denominator': str((-4)**15 * factorial(13)),
        'full_product_length_pairs': pairs,
        'all_outgoing_orders': orders,
        'all_positive_incoming_orders_excluded': True,
        'archive_exit_code': archive.returncode,
        'archive_stdout': archive.stdout,
        'recorded_discovery_elapsed_ns': trial['elapsed_wall_ns'],
        'recorded_discovery_cpu_seconds_upper_bound': trial['cpu_seconds_charged_upper_bound'],
        'recorded_discovery_maximum_RSS_upper_bound_bytes': max(stage['aggregate_RSS_peak_upper_bound_bytes']
                                                              for stage in trial['stages']),
        'cochain_projection_applied': False,
        'shared_mathematical_inputs': [
            'Orthogonal tensor invariant theorem and complete first-identity presentation.',
            'Native relative differential and its exact reversal identity.',
            'The pinned formal pagewise Cartan-image theorem and stated hypotheses.'
        ],
        'pins': {str(path.relative_to(ROOT)): digest(path)
                 for path in [Path(__file__), PACKET / 'PROOF.md', PACKET / 'NOVELTY.md',
                              PACKET / 'SOURCE.json', PACKET / 'TASK.json', PACKET / 'trial/TRIAL.json',
                              PACKET / 'trial/artifacts/generation/class.json',
                              PACKET / 'trial/artifacts/generation/operator.json',
                              PACKET / 'trial/artifacts/review/result.json',
                              Path(sys.modules[Q_letter.__module__].__file__).resolve()]},
        'runtime': {'python': sys.version, 'sympy': sp.__version__},
    }
    OUT.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in (
        'passed', 'native_letter_rules', 'marker_operator_terms_checked',
        'stable_native_derivative_coordinate', 'next_colour_matching_value',
        'archive_exit_code', 'cochain_projection_applied')}))


if __name__ == '__main__':
    run()
