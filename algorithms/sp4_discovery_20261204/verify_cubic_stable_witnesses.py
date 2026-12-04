#!/usr/bin/env python3
"""Exact independent replay of the two decisive cubic Pfaffian witnesses.

The cubic constructor is not imported.  Universal Pfaffian relations are
shared definitions; cubic substitution, full recipe accumulation, integer
normalization, literal highest/Q checks and matrix evaluations are replayed
here.  Actual matrices use exact Python integers and exterior coefficients.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import argparse
import gzip
import json
import math
from pathlib import Path
import random
import resource
import time

import numpy as np

import casimir_omega as independent
import minimal_relation_witness as universal_pfaffian
from stream_packet import WordInterner, read_rows

native = independent.native
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def load(path):
    path = Path(path)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == '.gz' else data)


def exterior_product(left, right):
    if left & right:
        return None
    exponent = sum((left >> (bit + 1)).bit_count() for bit in range(2) if right & (1 << bit))
    return left | right, (-1) ** exponent


class LiteralMatrices:
    def __init__(self, letters, rank, seed, cartan):
        self.rank, self.seed, self.cartan = rank, seed, cartan
        self.size = 2 * rank
        self.form = np.zeros((self.size, self.size), dtype=object)
        self.form[:rank, rank:] = np.eye(rank, dtype=object)
        self.form[rank:, :rank] = -np.eye(rank, dtype=object)
        rng = random.Random(seed)
        letters = sorted(letters)
        odd_letters = [letter for letter in letters if independent.odd(letter)]
        assert len(odd_letters) == 2
        self.masks = {letter: (1 << odd_letters.index(letter)) if letter in odd_letters else 0
                      for letter in letters}
        self.matrices = {}
        for letter in letters:
            if cartan:
                diagonal = [rng.randrange(-3, 4) for _ in range(rank)]
                matrix = np.diag(np.asarray(diagonal + [-x for x in diagonal], dtype=object))
            else:
                symmetric = np.zeros((self.size, self.size), dtype=object)
                for i in range(self.size):
                    for j in range(i, self.size):
                        symmetric[i, j] = symmetric[j, i] = rng.randrange(-2, 3)
                matrix = -self.form @ symmetric
            assert not np.any(matrix.T @ self.form + self.form @ matrix)
            self.matrices[letter] = matrix
        if cartan:
            for left in letters:
                for right in letters:
                    first = exterior_product(self.masks[left], self.masks[right])
                    second = exterior_product(self.masks[right], self.masks[left])
                    if first is None:
                        assert second is None
                        continue
                    sign = (-1) ** (independent.odd(left) * independent.odd(right))
                    difference = first[1] * self.matrices[left] @ self.matrices[right]
                    difference -= sign * second[1] * self.matrices[right] @ self.matrices[left]
                    assert not np.any(difference)

    @lru_cache(None)
    def trace(self, word):
        mask, sign = 0, 1
        matrix = np.eye(self.size, dtype=object)
        for letter in word:
            product = exterior_product(mask, self.masks[letter])
            if product is None:
                return 0, 0
            mask, factor = product; sign *= factor
            matrix = matrix @ self.matrices[letter]
        return mask, sign * int(sum(matrix[i, i] for i in range(self.size)))

    def word(self, word):
        mask, value = 0, 1
        for trace in word:
            other_mask, trace_value = self.trace(trace)
            if not trace_value:
                return 0
            product = exterior_product(mask, other_mask)
            if product is None:
                return 0
            mask, sign = product
            value *= sign * trace_value
        assert mask == 3
        return value

    def row(self, row):
        return sum(Fraction(coefficient) * self.word(word) for word, coefficient in row.items())


def expand_decorated_identity(entry):
    pairs = native.decoded(entry['four_pairs'])
    single = tuple(entry['single'][:2]) + (tuple(entry['single'][2]),)
    triple = tuple(tuple(letter[:2]) + (tuple(letter[2]),) for letter in entry['triple'])
    parity = sum(independent.odd(letter) for letter in triple) % 2
    # A different ordered placeholder from the constructor checks that its
    # intermediate trace canonicalization order does not affect substitution.
    placeholder = (0, 101, () if parity else (0,))
    relation = universal_pfaffian.pfaffian_relation(pairs + ((single, placeholder),))
    cubic = []
    for order in permutations(range(3)):
        exponent = sum(independent.odd(triple[order[i]]) * independent.odd(triple[order[j]])
                       for i in range(3) for j in range(i + 1, 3) if order[i] > order[j])
        cubic.append((tuple(triple[i] for i in order), (-1) ** exponent))
    answer = Counter()
    for word, coefficient in relation:
        locations = [(i, j) for i, trace in enumerate(word) for j, letter in enumerate(trace)
                     if letter == placeholder]
        assert len(locations) == 1
        i, j = locations[0]
        for ordered, sign in cubic:
            changed = word[i][:j] + ordered + word[i][j + 1:]
            raw = word[:i] + (changed,) + word[i + 1:]
            native_sign, canonical = independent.canonical_literal(raw)
            if native_sign:
                answer[canonical] += coefficient * sign * native_sign
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def verify(directory, stable_b, prior_stable_check, output):
    directory, stable_b = Path(directory), Path(stable_b)
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    inputs = [directory / 'polynomials.json.gz', directory / 'receipt.json',
              stable_b / 'polynomial.json.gz', stable_b / 'receipt.json', Path(prior_stable_check)]
    input_pins = {str(path.resolve()): native.sha256(path) for path in inputs}
    prior = load(prior_stable_check)
    assert prior['passed']
    assert input_pins[str((stable_b / 'polynomial.json.gz').resolve())] in prior['input_sha256'].values()
    saved = load(directory / 'polynomials.json.gz')
    recipe = [saved['recipes'][i] for i in (1, 2)]
    rows = read_rows(directory / 'polynomials.json.gz', 'rows.item', selected=[1, 2], interner=WordInterner())
    assert [len(row) for row in rows] == [20054, 20008]
    operators = [(2, 3), (3, 4), (0, 1)] + [(i, j) for i in (2, 3, 4) for j in (0, 1)]
    for row in rows:
        for word, coefficient in row.items():
            assert coefficient and independent.canonical_literal(word) == (1, word)
            assert sum(map(len, word)) == 12 and len(word) <= 5
            weight = [0] * 5
            for trace in word:
                for a, b, theta in trace:
                    assert a + b + len(theta) == 1
                    weight[0] += a; weight[1] += b
                    for flavour in theta:
                        weight[2 + flavour] += 1
            assert weight == [1, 1, 6, 2, 2]
        assert not independent.q_literal(row)
        for i, j in operators:
            assert not independent.unit(row, i, j)
    print(json.dumps({'stage': 'all_two_cubic_polynomials_literal_Q0_and_nine_highest_passed',
                      'terms': [len(row) for row in rows]}, sort_keys=True), flush=True)
    old_data = load(stable_b / 'polynomial.json.gz')
    old = WordInterner().row(old_data['polynomial'])
    old_receipt = load(stable_b / 'receipt.json')
    detector_word = native.decoded(old_receipt['detector_word'])
    assert old[detector_word] == -6 and all(row.get(detector_word, 0) == 0 for row in rows)
    all_rows = [old] + rows
    letters = {letter for row in all_rows for word in row for trace in word for letter in trace}
    values = []
    for seed in (56311, 56321):
        evaluator = LiteralMatrices(letters, rank=6, seed=seed, cartan=True)
        values.append([evaluator.row(row) for row in all_rows])
        evaluator.trace.cache_clear()
    assert [values[0][1], values[1][1]] == [-3593045760, -41001984]
    assert [values[0][2], values[1][2]] == [-2500599168, -38403072]
    determinant_two = values[0][1] * values[1][2] - values[1][1] * values[0][2]
    assert determinant_two
    matrix = [[Fraction(-6), values[0][0], values[1][0]],
              [Fraction(0), values[0][1], values[1][1]],
              [Fraction(0), values[0][2], values[1][2]]]
    determinant_three = -6 * determinant_two
    print(json.dumps({'stage': 'three_exact_stable_separators',
                      'two_by_two_determinant': str(determinant_two),
                      'three_by_three_determinant': str(determinant_three)}, sort_keys=True), flush=True)
    evaluator = LiteralMatrices(letters, rank=4, seed=2026120463, cartan=False)
    finite_values = [evaluator.row(row) for row in rows]
    assert finite_values == [0, 0]
    control_word = next(word for word in sorted(rows[0]) if evaluator.word(word))
    negative = evaluator.word(control_word)
    assert negative != 0
    evaluator.trace.cache_clear()
    print(json.dumps({'stage': 'literal_nonabelian_Sp4_two_odd_controls_passed',
                      'finite_values': [str(v) for v in finite_values],
                      'single_monomial_corruption_detected': str(negative)}, sort_keys=True), flush=True)
    accumulated = [Counter(), Counter()]
    active = [i for i in range(len(saved['domain'])) if recipe[0][i] or recipe[1][i]]
    for count, index in enumerate(active, 1):
        polynomial = expand_decorated_identity(saved['domain'][index])
        for j in range(2):
            if recipe[j][index]:
                for word, coefficient in polynomial.items():
                    accumulated[j][word] += recipe[j][index] * coefficient
        if count % 25 == 0 or count == len(active):
            print(json.dumps({'stage': 'independent_Pfaffian_cubic_recipe_expansion',
                              'completed_decorated_inputs': count, 'total_decorated_inputs': len(active)}, sort_keys=True), flush=True)
    normalization = []
    for replayed, expected in zip(accumulated, rows):
        replayed = {word: coefficient for word, coefficient in replayed.items() if coefficient}
        divisor = math.gcd(*(abs(value) for value in replayed.values()))
        assert divisor > 0
        normalized = {word: Fraction(value, divisor) for word, value in replayed.items()}
        assert normalized == expected
        normalization.append(divisor)
    assert all(native.sha256(Path(path)) == digest for path, digest in input_pins.items())
    code_paths = [Path(__file__).resolve(), HERE / 'casimir_omega.py', HERE / 'minimal_relation_witness.py',
                  HERE / 'descendant_relations.py', HERE / 'super_transport.py', HERE / 'stream_packet.py',
                  ROOT / 'algorithms/native_solver_20261204/sp3_verify.py',
                  ROOT / 'algorithms/native_solver_20261204/sp3_native.py']
    result = {'passed': True, 'selected_exported_cubic_rows': [1, 2],
        'native_trace_terms': [len(row) for row in rows], 'native_weight': [1, 1, 6, 2, 2],
        'every_word_first_jet_canonical_and_weight_checked': True,
        'all_nine_independent_highest_operators': operators, 'all_exact_highest_and_Q0_residuals_zero': True,
        'full_recipe_to_exported_polynomial_replay': {
            'complete_domain_size': len(saved['domain']), 'joint_nonzero_recipe_inputs': len(active),
            'all_six_position_permutations_retained_in_each_cubic': True,
            'different_ordered_formal_placeholder_used': True,
            'positive_integer_coefficient_gcd_divisors': normalization,
            'both_complete_exported_polynomials_equal_replayed_rows': True,
            'uniform_finite_zero_argument': 'The universal rank-eight Pfaffian is zero for every ten-index contraction of symplectic adjoints. The full graded-symmetric cubic has symplectic transpose equal to its negative, because reversal has the Koszul sign and three adjoint minus signs. It is therefore a valid adjoint substitution. Each exported row has been recomputed as its complete registered recipe of these identities.'},
        'stable_separation': {'Cartan_rank': 6, 'Cartan_seeds': [56311, 56321],
            'literal_defining_matrix_dimension': 12,
            'every_symplectic_condition_and_supercommutator_checked': True,
            'full_two_odd_exterior_signs_used': True,
            'detector_matrix_rows_old_six_trace_then_cubic_1_2': [[str(v) for v in row] for row in matrix],
            'two_by_two_determinant': str(determinant_two),
            'three_by_three_determinant': str(determinant_three),
            'complete_stable_independent_directions_certified': 3,
            'boundary_annihilation': 'Cartan first jets supercommute, so all terminal Q0 boundary evaluations vanish. Q0 preserves trace count, while length-eleven sources have at most five nonzero traces, so the six-trace coefficient also vanishes on every boundary.'},
        'nonabelian_native_control': {'rank': 4, 'seed': 2026120463,
            'full_integer_defining_matrix_dimension': 8, 'complete_two_odd_coefficients': ['0', '0'],
            'corruption_control_word': native.encoded(control_word),
            'adding_that_word_to_first_polynomial_gives_nonzero_coefficient': str(negative)},
        'cubic_constructor_imported': False,
        'shared_definition_scope': 'The previously checked universal Pfaffian relation generator and native canonicalization are shared definitions. Cubic substitution, complete recipe accumulation, gcd normalization, independent GL units/literal Q0 and full integer matrix evaluations are replayed here.',
        'input_sha256': input_pins,
        'source_pins': {str(path.relative_to(ROOT)): native.sha256(path) for path in code_paths},
        'resources': {'wall_ns': time.monotonic_ns() - start_wall,
                      'self_cpu_ns': time.process_time_ns() - start_cpu,
                      'ru_maxrss_kib_not_aggregate': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}}
    native.save_json(output, result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cubic', type=Path, required=True)
    parser.add_argument('--stable-b', type=Path, required=True)
    parser.add_argument('--prior-stable-check', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    verify(args.cubic, args.stable_b, args.prior_stable_check, args.out)
