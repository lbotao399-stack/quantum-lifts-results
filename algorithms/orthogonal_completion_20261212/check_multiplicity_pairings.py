"""Check archived detector coefficients and full-weight source pairings exactly.

This script applies no spectral, harmonic, flavour or cochain projector.
It evaluates the already specified polynomials by the finite Rodrigues
coefficient formula and verifies the literal source combinations.
"""
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PACKET = ROOT / 'algorithms/orthogonal_multiplicity_20261212'


def legendre_coefficients(degree):
    result = [Fraction()] * (degree + 1)
    for k in range(degree // 2 + 1):
        result[degree - 2*k] = Fraction((-1)**k * factorial(2*degree-2*k),
            2**degree * factorial(k) * factorial(degree-k) * factorial(degree-2*k))
    return result


def determinant(matrix):
    matrix = [list(row) for row in matrix]
    answer = Fraction(1)
    for index in range(len(matrix)):
        pivot = next(row for row in range(index, len(matrix)) if matrix[row][index])
        if pivot != index:
            answer = -answer
            matrix[index], matrix[pivot] = matrix[pivot], matrix[index]
        diagonal = matrix[index][index]
        answer *= diagonal
        for row in range(index + 1, len(matrix)):
            multiplier = matrix[row][index] / diagonal
            for column in range(index + 1, len(matrix)):
                matrix[row][column] -= multiplier * matrix[index][column]
            matrix[row][index] = 0
    return answer


def run():
    data = json.loads((PACKET / 'members.json').read_bytes())
    coefficients = list(map(Fraction, data['even_Legendre_coefficients']))
    polynomials = [legendre_coefficients(2*index) for index in range(11)]
    # Direct coefficient identity for the fixed fifth quartic power.
    # No decomposition algorithm is invoked; both sides are fully summed.
    fifth_power = [Fraction()] * 21
    for fourth_terms in range(6):
        for quadratic_terms in range(6-fourth_terms):
            constants = 5 - fourth_terms - quadratic_terms
            exponent = 4*fourth_terms + 2*quadratic_terms
            fifth_power[exponent] += (Fraction(factorial(5), factorial(fourth_terms)
                * factorial(quadratic_terms) * factorial(constants))
                * Fraction(-6, 7)**quadratic_terms * Fraction(3, 35)**constants)
    reconstructed = [sum(coefficient * (polynomial[power] if power < len(polynomial) else 0)
                         for coefficient, polynomial in zip(coefficients, polynomials))
                     for power in range(21)]
    assert reconstructed == fifth_power
    axes = [[Fraction(value) for value in row] for row in data['axes']]
    assert all(x*x-y*y-z*z == 1 for x, y, z in axes)
    assert len({x*x for x, _, _ in axes}) == 11
    matrix = [[2*coefficient * sum(value*x**power for power, value in enumerate(polynomial))
               for x, _, _ in axes]
              for coefficient, polynomial in zip(coefficients, polynomials)]
    assert matrix == [list(map(Fraction, row)) for row in data['evaluation']]
    det = determinant(matrix)
    assert det and det == Fraction(data['determinant'])
    checks = 0
    for member in data['members']:
        source = list(map(Fraction, member['source_coefficients']))
        observed = [sum(value*coefficient for value, coefficient in zip(row, source))
                    for row in matrix]
        assert observed == member['pairing']
        assert observed[0] == 0
        assert sum(bool(value) for value in observed) == 1
        assert observed[member['channel']//2] == 1
        N = member['SO_dimension']
        assert N in (150, 152, 154)
        assert member['flavour_first'] == [N-71, 41, 41, 0, 0]
        assert member['Y'] == N+10
        assert member['number_linear_paths'] + member['number_cubic_paths'] == N+1
        assert member['number_linear_paths'] + 3*member['number_cubic_paths'] == N+11
        assert member['lift'] == 'unknown'
        checks += len(observed)
    assert len(data['members']) == 30
    same_family = same_rank_distinct = other_rank_distinct = 0
    for i, member in enumerate(data['members']):
        for other in data['members'][i+1:]:
            if member['channel'] == other['channel']:
                same_family += 1
            elif member['SO_dimension'] == other['SO_dimension']:
                same_rank_distinct += 1
            else:
                other_rank_distinct += 1
    assert (same_family, same_rank_distinct, other_rank_distinct) == (30, 135, 270)
    result = {
        'passed': True,
        'purpose': 'Independent archived-polynomial and raw-source audit; no new family credit.',
        'rodrigues_polynomials_checked': 11,
        'quartic_power_coefficients_checked': len(fifth_power),
        'complete_detector_matrix_entries_checked': 121,
        'all_thirty_raw_source_pairing_entries_checked': checks,
        'exact_matrix_determinant': str(det),
        'same_family_pairs': same_family,
        'distinct_family_pairs_at_same_rank': same_rank_distinct,
        'distinct_family_pairs_at_different_ranks': other_rank_distinct,
        'representative': 'Apply native h directly to the complete finite sum of source_coefficients[i] R_i; no intervening flavour operation.',
        'projection_applied': False,
        'all_higher_lifts_remain_unknown': True,
        'shared_mathematical_inputs': [
            'Complete symmetric determinantal syzygy theorem and the descended path functional.',
            'Inherited explicit detector polynomial identities from CONGRUENCE.md and README.md.',
            'Full product, descendant and old-family exclusions in EXCLUSIONS.md.'
        ],
        'pins': {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                 for path in [Path(__file__), PACKET/'members.json', PACKET/'CONGRUENCE.md',
                              PACKET/'SYZYGIES.md', PACKET/'EXCLUSIONS.md', PACKET/'README.md']},
    }
    (HERE/'multiplicity-pairing-review.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: result[key] for key in ('passed', 'complete_detector_matrix_entries_checked',
        'all_thirty_raw_source_pairing_entries_checked', 'projection_applied', 'all_higher_lifts_remain_unknown')}))


if __name__ == '__main__':
    run()
