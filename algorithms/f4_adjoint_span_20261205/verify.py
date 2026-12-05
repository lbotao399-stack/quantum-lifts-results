#!/usr/bin/env python3
"""Exact native trace generators and ordered/graded adjoint trace controls."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import permutations, product
import json
from math import factorial
from pathlib import Path
import random
import resource
import time

HERE = Path(__file__).resolve().parent


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def exponents(total, count=4):
    if count == 1:
        yield (total,)
        return
    for value in range(total + 1):
        for tail in exponents(total - value, count - 1):
            yield (value,) + tail


def trace_polynomial(weights, degree):
    out = {}
    for powers in exponents(degree):
        coefficient = factorial(degree)
        for power in powers:
            coefficient //= factorial(power)
        coefficient *= sum(prod(w ** e for w, e in zip(weight, powers)) for weight in weights)
        if coefficient:
            out[powers] = coefficient
    return out


def prod(values):
    result = 1
    for value in values:
        result *= value
    return result


def multiply(left, right):
    out = Counter()
    for a, c in left.items():
        for b, d in right.items():
            out[tuple(x + y for x, y in zip(a, b))] += c * d
    return {key: value for key, value in out.items() if value}


def determinant(matrix):
    rows = [[Fraction(value) for value in row] for row in matrix]
    result = Fraction(1)
    for column in range(len(rows)):
        pivot = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            rows[pivot], rows[column] = rows[column], rows[pivot]
            result = -result
        scale = rows[column][column]
        result *= scale
        rows[column] = [value / scale for value in rows[column]]
        for i in range(column + 1, len(rows)):
            scale = rows[i][column]
            rows[i] = [a - scale * b for a, b in zip(rows[i], rows[column])]
    return result


def solve_polynomials(candidates, target):
    """Solve over Q and compare every coefficient, including absent ones."""
    keys = sorted(set(target).union(*(set(row) for row in candidates)))
    pivots = {}
    for key in keys:
        row = [Fraction(poly.get(key, 0)) for poly in candidates] + [Fraction(target.get(key, 0))]
        for pivot in sorted(pivots):
            coefficient = row[pivot]
            if coefficient:
                row = [x - coefficient * y for x, y in zip(row, pivots[pivot])]
        pivot = next((i for i, value in enumerate(row[:-1]) if value), None)
        if pivot is None:
            assert not row[-1], ('inconsistent', key)
            continue
        coefficient = row[pivot]
        pivots[pivot] = [value / coefficient for value in row]
    assert len(pivots) == len(candidates), 'Invariant monomials must be independent'
    answer = [Fraction(0)] * len(candidates)
    for pivot in sorted(pivots, reverse=True):
        answer[pivot] = pivots[pivot][-1] - sum(pivots[pivot][j] * answer[j] for j in range(pivot + 1, len(answer)))
    assert all(sum(value * poly.get(key, 0) for value, poly in zip(answer, candidates)) == target.get(key, 0) for key in keys)
    return answer, len(keys)


def fraction(value):
    value = Fraction(value)
    return [value.numerator, value.denominator]


def matrix_array(entries, dimension, rational=False):
    import numpy as np
    matrix = np.zeros((dimension, dimension), dtype=object)
    for item in entries:
        i, j = item[:2]
        value = Fraction(item[2], item[3]) if rational else Fraction(item[2])
        assert value.denominator == 1
        matrix[i, j] = value.numerator
    return matrix


def trace_word(matrices):
    if not matrices:
        return 0
    value = matrices[0]
    for matrix in matrices[1:]:
        value = value @ matrix
    return sum(value[i, i] for i in range(len(value)))


def native_word_checks(native, adjoint, plan, quadratic, quartic):
    """Use arbitrary precision object arrays; no finite-field fit or tolerance."""
    import numpy as np
    generators = [matrix_array(row, 26) for row in native]
    adj_generators = [matrix_array(row, 52, True) for row in adjoint]
    rng = random.Random(plan['noncommuting_seed'])
    results = []
    wrong_ratio = None
    wrong_graded = None
    for index, length in enumerate(plan['noncommuting_word_lengths']):
        coefficients = [[rng.randrange(-1, 2) for _ in range(52)] for _ in range(length)]
        def construct(bank, dimension):
            return [sum((int(c) * matrix for c, matrix in zip(row, bank)), np.zeros((dimension, dimension), dtype=object)) for row in coefficients]
        matrices = construct(generators, 26)
        adj_matrices = construct(adj_generators, 52)
        assert any((matrices[0] @ matrices[1] - matrices[1] @ matrices[0]).flat), 'Noncommuting control required'
        atoms = dict(enumerate(matrices))
        for a in range(length):
            for b in range(a + 1, length):
                atoms[length + a * length + b] = matrices[a] @ matrices[b] - matrices[b] @ matrices[a]

        @lru_cache(None)
        def ordered_four(keys):
            a, b, c, d = (atoms[key] for key in keys)
            pairs = (trace_word([a, b]) * trace_word([c, d]) + trace_word([a, c]) * trace_word([b, d]) + trace_word([a, d]) * trace_word([b, c]))
            return quadratic * trace_word([a, b, c, d]) + quartic * pairs / 3

        direct = trace_word(adj_matrices)
        if length == 4:
            rebuilt = ordered_four(tuple(range(length)))
            graded = []
            pair_orders = ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2))
            pair_values = [trace_word([matrices[a], matrices[b]]) * trace_word([matrices[c], matrices[d]]) for a, b, c, d in pair_orders]
            for mask in plan['graded_four_slot_parity_masks']:
                parities = [(mask >> i) & 1 for i in range(4)]
                def sign(order):
                    return (-1) ** sum(parities[order[i]] * parities[order[j]] for i in range(4) for j in range(i + 1, 4) if order[i] > order[j])
                coefficients_in_original_order = [sign(order) * value for order, value in zip(pair_orders, pair_values)]
                corrected = quadratic * trace_word(matrices) + quartic * sum(sign(order) * value for order, value in zip(pair_orders, coefficients_in_original_order)) / 3
                assert corrected == direct, (index, mask, 'graded')
                naive = quadratic * trace_word(matrices) + quartic * sum(coefficients_in_original_order) / 3
                if naive != direct and wrong_graded is None:
                    wrong_graded = dict(word_index=index, parity_mask=mask, direct=fraction(direct), missing_Koszul_signs=fraction(naive))
                graded.append(dict(parity_mask=mask, matched=True))
            if direct != quadratic * trace_word(matrices) and wrong_ratio is None:
                wrong_ratio = dict(word_index=index, direct=fraction(direct), trace_index_only=fraction(quadratic * trace_word(matrices)))
            results.append(dict(word_index=index, length=length, native_coefficients=coefficients, direct=fraction(direct), rebuilt=fraction(rebuilt), graded_checks=graded))
        else:
            # Symmetric degree-five adjoint invariant is identically zero.
            # Bubble each permutation from the original order. Each swap
            # contributes a four-factor trace with the literal Lie bracket.
            total = Fraction(0)
            swaps = 0
            for permutation in permutations(range(length)):
                current = list(range(length))
                for destination, desired in enumerate(permutation):
                    position = current.index(desired)
                    while position > destination:
                        a, b = current[position - 1:position + 1]
                        sign = 1 if a < b else -1
                        lo, hi = sorted((a, b))
                        bracket = length + lo * length + hi
                        shorter = current[:position - 1] + [bracket] + current[position + 1:]
                        total += sign * ordered_four(tuple(shorter))
                        current[position - 1], current[position] = b, a
                        position -= 1
                        swaps += 1
            rebuilt = total / factorial(length)
            results.append(dict(word_index=index, length=length, native_coefficients=coefficients, direct=fraction(direct), rebuilt=fraction(rebuilt), permutation_count=factorial(length), adjacent_swaps=swaps, distinct_short_words=ordered_four.cache_info().currsize))
        assert rebuilt == direct, (index, length, 'ordered identity')
    assert wrong_ratio is not None and wrong_graded is not None
    return dict(words=results, trace_index_shortcut_rejected=wrong_ratio, missing_odd_signs_rejected=wrong_graded)


def main():
    plan_path = HERE / 'PLAN.json'
    plan = json.loads(plan_path.read_text())
    registration = json.loads((HERE / 'REGISTRATION.json').read_text())
    for filename, expected in registration['source_sha256'].items():
        assert hashlib.sha256((HERE / filename).read_bytes()).hexdigest() == expected, filename
    resource.setrlimit(resource.RLIMIT_CPU, (120, 120))
    resource.setrlimit(resource.RLIMIT_AS, (plan['bounds']['address_space_bytes'], plan['bounds']['address_space_bytes']))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    for filename, expected in plan['inputs'].items():
        assert hashlib.sha256((HERE / filename).read_bytes()).hexdigest() == expected, filename
    native = json.loads(gzip.decompress((HERE / '../f4_resume_20261204/native26.json.gz').read_bytes()))['matrices']
    adjoint = json.loads(gzip.decompress((HERE / '../f4_native_checkpoint_20261204/adjoint_native/adjoint52.json.gz').read_bytes()))['scientific']['matrices']
    spec = plan['prospective_tests']
    def weights(bank, dimension, rational):
        diagonal = []
        for k in spec['cartan_indices']:
            row = bank[k]
            assert all(item[0] == item[1] for item in row)
            values = {item[0]: Fraction(item[2], item[3]) if rational else Fraction(item[2]) for item in row}
            assert all(value.denominator == 1 for value in values.values())
            diagonal.append([int(values.get(i, 0)) for i in range(dimension)])
        return list(map(tuple, zip(*diagonal)))
    native_weights = weights(native, 26, False)
    adjoint_weights = weights(adjoint, 52, True)
    degrees = spec['generator_degrees']
    point = spec['jacobian_point']
    jacobian = [[sum(degree * weight[j] * sum(a * b for a, b in zip(weight, point)) ** (degree - 1) for weight in native_weights) for j in range(4)] for degree in degrees]
    jacobian_determinant = determinant(jacobian)
    assert jacobian_determinant
    generators = {degree: trace_polynomial(native_weights, degree) for degree in degrees}
    identities = []
    total_coefficient_checks = 0
    for degree in spec['adjoint_power_degrees']:
        monomials = [powers for powers in product(*(range(degree // d + 1) for d in degrees)) if sum(p * d for p, d in zip(powers, degrees)) == degree]
        candidates = []
        for powers in monomials:
            candidate = {(0, 0, 0, 0): 1}
            for d, p in zip(degrees, powers):
                for _ in range(p):
                    candidate = multiply(candidate, generators[d])
            candidates.append(candidate)
        target = trace_polynomial(adjoint_weights, degree)
        coefficients, count = solve_polynomials(candidates, target)
        total_coefficient_checks += count
        identities.append(dict(degree=degree, monomials=[dict(exponents=list(powers), coefficient=fraction(value)) for powers, value in zip(monomials, coefficients) if value], coefficient_count_checked=count, target_polynomial_sha256=digest([[list(key), value] for key, value in sorted(target.items())])))
    # Native fourth power is also needed to derive an ordered degree-four
    # identity. It is not identified with an adjoint trace by a ratio.
    native_fourth, count = solve_polynomials([multiply(generators[2], generators[2])], trace_polynomial(native_weights, 4))
    quadratic = Fraction(*identities[0]['monomials'][0]['coefficient'])
    adjoint_fourth = Fraction(*identities[1]['monomials'][0]['coefficient'])
    quartic = adjoint_fourth - quadratic * native_fourth[0]
    assert not trace_polynomial(adjoint_weights, 5)
    words = native_word_checks(native, adjoint, spec, quadratic, quartic)
    scientific = dict(schema='f4-native-trace-span-certificate-v1', native26_weights=native_weights, adjoint52_weights=adjoint_weights, original_Cartan_indices=spec['cartan_indices'], original_Cartan_point=point, generator_degrees=degrees, exact_Jacobian=jacobian, exact_Jacobian_determinant=fraction(jacobian_determinant), adjoint_power_identities=identities, all_polynomial_coefficients_checked=total_coefficient_checks, native_fourth_power_coefficient=fraction(native_fourth[0]), ordered_fourth_identity=dict(native_trace_coefficient=fraction(quadratic), sum_of_three_pair_traces_coefficient=fraction(quartic / 3)), native_noncommuting_checks=words, scope='The theorem proves complete ordered adjoint traces lie in the full26 multitrace span. It does not prove a sampled full26 bank spans all native invariants, and adds no score.')
    result = dict(passed=True, plan_sha256=hashlib.sha256(plan_path.read_bytes()).hexdigest(), registration_sha256=hashlib.sha256((HERE / 'REGISTRATION.json').read_bytes()).hexdigest(), scientific=scientific, scientific_sha256=digest(scientific), resources=dict(CPU_ns=time.process_time_ns()-cpu, wall_ns=time.monotonic_ns()-wall, peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024))
    (HERE / 'RESULT.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(passed=True, determinant=fraction(jacobian_determinant), polynomial_coefficients=total_coefficient_checks, noncommuting_words=len(words['words']), scientific_sha256=result['scientific_sha256'], resources=result['resources'])), flush=True)


if __name__ == '__main__':
    main()
