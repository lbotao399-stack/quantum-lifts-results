#!/usr/bin/env python3
"""Independent exact review of the three registered native complexes.

Imports neither engine.py nor the vendored trace implementation.  Exterior
coefficients are computed by permutations of odd slots and ordinary integer
matrix traces.  Character dimensions use weight-space symmetric/exterior
power dynamic programming, not the construction's Adams-operation formula.
The mathematical inputs shared with the construction are the stated native
letter differential, the gauge realization and the adjoint root systems.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import argparse
import copy
import hashlib
import json
import math
import random
import time

HERE = Path(__file__).resolve().parent


def odd(letter):
    return 3 <= letter <= 5


def parity(items):
    return sum(odd(x) for x in items) % 2


def inversion_sign(items):
    return (-1) ** sum(a > b for i, a in enumerate(items) for b in items[i + 1:])


def necklace(trace):
    if len(trace) < 2:
        return 0, ()
    choices = {}
    for k in range(len(trace)):
        rotated = trace[k:] + trace[:k]
        sign = (-1) ** (sum(map(odd, trace[:k])) * sum(map(odd, trace[k:])))
        if rotated in choices and choices[rotated] != sign:
            return 0, ()
        choices[rotated] = sign
    word = min(choices)
    return choices[word], word


def canonical(traces):
    coefficient = 1
    normalized = []
    for trace in traces:
        sign, word = necklace(tuple(trace))
        if not sign:
            return 0, ()
        coefficient *= sign
        normalized.append(word)
    fermions = [word for word in normalized if parity(word)]
    if len(fermions) != len(set(fermions)):
        return 0, ()
    coefficient *= inversion_sign(fermions)
    return coefficient, tuple(sorted(normalized))


def expr(raw):
    return {tuple(tuple(trace) for trace in word): Fraction(n, d) for word, n, d in raw}


def clean(row):
    return {key: value for key, value in row.items() if value}


def combine(expressions, coefficients):
    result = defaultdict(Fraction)
    for row, coefficient in zip(expressions, coefficients):
        for word, value in row.items():
            result[word] += coefficient * value
    return clean(result)


def classical(row):
    # Q psi_1=[phi_2,phi_3], cyclically; Q f=sum_i[phi_i,psi_i].
    result = defaultdict(Fraction)
    for word, coefficient in row.items():
        before = 0
        for t, trace in enumerate(word):
            for j, letter in enumerate(trace):
                replacements = []
                if odd(letter):
                    i = letter - 3
                    a, b = (i + 1) % 3, (i + 2) % 3
                    replacements = [(1, (a, b)), (-1, (b, a))]
                elif letter == 6:
                    replacements = [(s, pair) for i in range(3)
                                    for s, pair in ((1, (i, i + 3)), (-1, (i + 3, i)))]
                for value, replacement in replacements:
                    sign, changed = canonical(word[:t] + (trace[:j] + replacement + trace[j + 1:],) + word[t + 1:])
                    if sign:
                        result[changed] += coefficient * (-1) ** before * value * sign
                before += odd(letter)
    return clean(result)


def raise_flavour(row, root):
    result = defaultdict(Fraction)
    for word, coefficient in row.items():
        for t, trace in enumerate(word):
            for j, letter in enumerate(trace):
                if letter == root + 1:
                    value, replacement = 1, root
                elif letter == root + 3:
                    value, replacement = -1, root + 4
                else:
                    continue
                sign, changed = canonical(word[:t] + (trace[:j] + (replacement,) + trace[j + 1:],) + word[t + 1:])
                if sign:
                    result[changed] += coefficient * value * sign
    return clean(result)


def read_matrix(raw, width=None):
    matrix = [[Fraction(n, d) for n, d in row] for row in raw]
    if width is not None:
        assert all(len(row) == width for row in matrix)
    return matrix


def rank(rows, width=None):
    if not rows:
        return 0
    width = len(rows[0]) if width is None else width
    pivots = {}
    for original in rows:
        row = [Fraction(value) for value in original]
        assert len(row) == width
        for j in range(width):
            if not row[j]:
                continue
            if j not in pivots:
                value = row[j]
                pivots[j] = [x / value for x in row]
                break
            value = row[j]
            row = [x - value * y for x, y in zip(row, pivots[j])]
    return len(pivots)


def determinant(rows):
    matrix = [[Fraction(value) for value in row] for row in rows]
    size = len(matrix)
    assert all(len(row) == size for row in matrix)
    result = Fraction(1)
    for j in range(size):
        pivot = next((i for i in range(j, size) if matrix[i][j]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            result = -result
        value = matrix[j][j]
        result *= value
        for i in range(j + 1, size):
            scale = matrix[i][j] / value
            for k in range(j + 1, size):
                matrix[i][k] -= scale * matrix[j][k]
    return result


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), Fraction(0))


def linear_combination_rows(coefficients, rows, width):
    return [sum((c * rows[i][j] for i, c in enumerate(coefficients)), Fraction(0)) for j in range(width)]


@lru_cache(None)
def contents(theta, spin):
    answer = []
    for nf in range(1 + min(theta)):
        npsi = spin - 2 * nf
        if npsi < 0:
            continue
        for a in range(npsi + 1):
            for b in range(npsi - a + 1):
                fermions = (a, b, npsi - a - b)
                scalars = tuple(theta[i] - npsi + fermions[i] - nf for i in range(3))
                if min(scalars) >= 0:
                    answer.append(scalars + fermions + (nf,))
    return tuple(answer)


def lengths(total, minimum=2):
    if total == 0:
        yield ()
    for value in range(minimum, total + 1):
        for tail in lengths(total - value, value):
            yield (value,) + tail


@lru_cache(None)
def all_words(theta, spin):
    answer = defaultdict(set)
    for content in contents(theta, spin):
        letters = tuple(letter for letter, count in enumerate(content) for _ in range(count))
        degree = sum(content[3:6])
        for permutation in set(permutations(letters)):
            for partition in lengths(len(letters)):
                traces = []
                offset = 0
                for value in partition:
                    traces.append(permutation[offset:offset + value])
                    offset += value
                sign, word = canonical(tuple(traces))
                if sign:
                    answer[degree].add(word)
    return {degree: tuple(sorted(words)) for degree, words in answer.items()}


def char_multiply(left, right):
    result = Counter()
    for a, coefficient in left.items():
        for b, value in right.items():
            result[tuple(x + y for x, y in zip(a, b))] += coefficient * value
    return clean(result)


class IndependentCharacter:
    def __init__(self, data):
        self.zero = (0,) * data['rank']
        self.weights = [tuple(root) for root in data['adjoint_roots']] + [self.zero] * data['rank']
        positive = [weight for weight in self.weights if any(weight) and next(x for x in weight if x) > 0]
        self.denominator = {self.zero: 1}
        for root in positive:
            self.denominator = char_multiply(self.denominator, {self.zero: 1, tuple(-x for x in root): -1})

    @lru_cache(None)
    def power(self, degree, exterior):
        values = [{self.zero: 1}] + [{} for _ in range(degree)]
        for weight in self.weights:
            following = [Counter() for _ in range(degree + 1)]
            for old_degree, character in enumerate(values):
                limit = min(1, degree - old_degree) if exterior else degree - old_degree
                for copies in range(limit + 1):
                    for old_weight, coefficient in character.items():
                        following[old_degree + copies][tuple(a + copies * b for a, b in zip(old_weight, weight))] += coefficient
            values = [dict(row) for row in following]
        return values[degree]

    @lru_cache(None)
    def invariant_content(self, content):
        result = {self.zero: 1}
        for letter, degree in enumerate(content):
            result = char_multiply(result, self.power(degree, odd(letter)))
        multiplicity = sum(coefficient * result.get(tuple(-x for x in weight), 0)
                           for weight, coefficient in self.denominator.items())
        assert multiplicity >= 0
        return multiplicity

    def highest(self, theta, spin):
        dimensions = Counter()
        rho = (2, 1, 0)
        for permutation in permutations(range(3)):
            shifted = tuple(theta[i] + rho[i] - rho[permutation[i]] for i in range(3))
            if min(shifted) < 0:
                continue
            for content in contents(shifted, spin):
                dimensions[sum(content[3:6])] += inversion_sign(permutation) * self.invariant_content(content)
        assert all(value >= 0 for value in dimensions.values())
        return dict(dimensions)


def ordinary_product(left, right):
    return [[sum(a * b for a, b in zip(row, column)) for column in zip(*right)] for row in left]


class PermutationEvaluation:
    def __init__(self, data, degree, seed):
        self.degree = degree
        self.size = data['matrix_size']
        self.fields = {}
        rng = random.Random(seed)
        for letter in range(7):
            matrices = []
            for _ in range(degree if odd(letter) else 1):
                coefficients = [rng.randrange(-2, 3) for _ in data['matrix_basis']]
                matrices.append([[sum(c * basis[i][j] for c, basis in zip(coefficients, data['matrix_basis']))
                                  for j in range(self.size)] for i in range(self.size)])
            self.fields[letter] = matrices

    @lru_cache(None)
    def word(self, word):
        assert sum(odd(letter) for trace in word for letter in trace) == self.degree
        result = 0
        for assignment in permutations(range(self.degree)):
            position = 0
            value = inversion_sign(assignment)
            for trace in word:
                matrix = [[int(i == j) for j in range(self.size)] for i in range(self.size)]
                for letter in trace:
                    index = assignment[position] if odd(letter) else 0
                    position += odd(letter)
                    matrix = ordinary_product(matrix, self.fields[letter][index])
                value *= sum(matrix[i][i] for i in range(self.size))
            result += value
        return result

    def expression(self, expression):
        return sum((coefficient * self.word(word) for word, coefficient in expression.items()), Fraction(0))


def verify_realization(group, data):
    size = data['matrix_size']
    basis = data['matrix_basis']
    assert len(basis) == len(data['adjoint_roots']) + data['rank']
    assert rank([[value for row in matrix for value in row] for matrix in basis]) == len(basis)
    assert all(sum(matrix[i][i] for i in range(size)) == 0 for matrix in basis)
    if group == 'SU3':
        assert size == 3 and len(basis) == 8 and data['rank'] == 2
        return dict(traceless_matrix_space_dimension=8)
    assert size == 7 and all(matrix[i][j] == -matrix[j][i] for matrix in basis for i in range(size) for j in range(size))
    if group == 'SO7':
        assert len(basis) == 21 and data['rank'] == 3
        return dict(skew_matrix_space_dimension=21)
    assert group == 'G2' and len(basis) == 14 and data['rank'] == 2
    phi = {}
    for triple, value in (((0, 1, 2), 1), ((0, 3, 4), 1), ((0, 5, 6), 1),
                          ((1, 3, 5), 1), ((1, 4, 6), -1), ((2, 3, 6), -1), ((2, 4, 5), -1)):
        for permutation in permutations(range(3)):
            phi[tuple(triple[i] for i in permutation)] = value * inversion_sign(permutation)
    def variation(matrix, i, j, k):
        return sum(matrix[t][i] * phi.get((t, j, k), 0) + matrix[t][j] * phi.get((i, t, k), 0)
                   + matrix[t][k] * phi.get((i, j, t), 0) for t in range(7))
    assert all(variation(matrix, i, j, k) == 0 for matrix in basis for i, j, k in product(range(7), repeat=3))
    skew_basis = []
    for i, j in combinations(range(7), 2):
        matrix = [[0] * 7 for _ in range(7)]
        matrix[i][j], matrix[j][i] = 1, -1
        skew_basis.append(matrix)
    equations = [[variation(matrix, i, j, k) for matrix in skew_basis] for i, j, k in combinations(range(7), 3)]
    assert rank(equations) == 7
    return dict(full_stabilizer_dimension=21 - 7, three_form_component_checks=14 * 7 ** 3)


def verify_group(group, override=None):
    path = HERE / (group + '-complex.json')
    payload = json.loads(path.read_text()) if override is None else override
    data = payload['gauge_data']
    assert data == json.loads((HERE / 'gauge-data.json').read_text())[group]
    assert payload['group'] == data['group'] == group
    assert payload['schema'] == 'common-native-complex-v1'
    assert payload['coefficient_field'] == 'Q'
    assert payload['theta'] == [2, 2, 2] and payload['dotted_degrees'] == [0, 0] and payload['level'] == 12
    assert [row['spin'] for row in payload['records']] == list(range(7))
    realization = verify_realization(group, data)
    character = IndependentCharacter(data)
    native = {}
    details = []
    counts = Counter()
    for record in payload['records']:
        spin = record['spin']
        assert record['length'] == 6 - spin
        expected = character.highest((2, 2, 2), spin)
        formal = all_words((2, 2, 2), spin)
        assert {block['fermion_degree'] for block in record['graded_blocks']} == set(formal) | {d for d, n in expected.items() if n}
        full_basis = []
        graded = []
        for block in record['graded_blocks']:
            degree = block['fermion_degree']
            stable = list(map(expr, block['stable_basis']))
            words = formal.get(degree, ())
            ids = {word: i for i, word in enumerate(words)}
            assert all(set(row) <= set(ids) for row in stable)
            basis_rows = [[row.get(word, 0) for word in words] for row in stable]
            assert rank(basis_rows, len(words)) == len(stable)
            images = [{(root, word): value for root in (0, 1)
                       for word, value in raise_flavour({source: Fraction(1)}, root).items()}
                      for source in words]
            keys = sorted({key for image in images for key in image})
            constraints = [[image.get(key, 0) for key in keys] for image in images]
            assert len(stable) == len(words) - rank(constraints, len(keys))
            assert block['formal']['oriented_words'] == len(words)
            assert block['formal']['highest_words'] == len(stable)
            assert all(not raise_flavour(row, root) for row in stable for root in (0, 1))
            assert all(not classical(classical(row)) for row in stable)
            dimension = expected.get(degree, 0)
            assert block['dimension'] == dimension
            chosen = block['native_basis_indices']
            assert len(chosen) == len(set(chosen)) == dimension
            assert all(0 <= i < len(stable) for i in chosen)
            native_basis = [stable[i] for i in chosen]
            frames = [PermutationEvaluation(data, degree, seed) for seed in block['evaluation_seeds']]
            assert len(frames) == dimension
            values = [[frame.expression(row) for frame in frames] for row in stable]
            minor = [values[i] for i in chosen]
            assert minor == read_matrix(block['evaluation_minor'], dimension)
            assert determinant(minor)
            coordinates = read_matrix(block['complete_finite_coordinates'], dimension)
            assert len(coordinates) == len(stable)
            assert all(linear_combination_rows(row, minor, dimension) == value for row, value in zip(coordinates, values))
            relations = [[Fraction(0)] * len(stable) for _ in block['complete_relation_basis']]
            for row, entries in zip(relations, block['complete_relation_basis']):
                for i, n, d in entries:
                    row[i] += Fraction(n, d)
                assert not any(linear_combination_rows(row, values, dimension))
            assert rank(relations, len(stable)) == len(stable) - dimension
            offset = len(full_basis)
            full_basis.extend(native_basis)
            graded.append(dict(degree=degree, dimension=dimension, frames=frames, basis=native_basis, offset=offset))
            counts['character_multiplicities'] += 1
            counts['independently_evaluated_frame_entries'] += len(stable) * dimension
            counts['complete_relation_vectors'] += len(relations)
            counts['stable_nilpotence_checks'] += len(stable)
        assert len(full_basis) == record['dimension']
        native[spin] = dict(basis=full_basis, graded=graded, record=record)
        details.append(dict(spin=spin, dimension=record['dimension'], character_by_fermion_degree=expected))
    for spin in range(7):
        current = native[spin]
        record = current['record']
        outgoing = read_matrix(record['map'], native[spin - 1]['record']['dimension'] if spin else 0)
        assert len(outgoing) == record['dimension']
        if spin:
            target = native[spin - 1]
            for source, coefficients in zip(current['basis'], outgoing):
                image = classical(source)
                reconstructed = combine(target['basis'], coefficients)
                residual = combine([image, reconstructed], [1, -1])
                assert all(not raise_flavour(image, root) for root in (0, 1))
                for block in target['graded']:
                    component = {word: coefficient for word, coefficient in residual.items()
                                 if sum(odd(letter) for trace in word for letter in trace) == block['degree']}
                    assert all(frame.expression(component) == 0 for frame in block['frames'])
                    counts['independently_verified_map_coordinates'] += block['dimension']
            later = read_matrix(target['record']['map'])
            width = native[spin - 2]['record']['dimension'] if spin >= 2 else 0
            assert all(not any(linear_combination_rows(row, later, width)) for row in outgoing)
        else:
            assert all(not classical(row) for row in current['basis'])
        incoming = read_matrix(native[spin + 1]['record']['map'], record['dimension']) if spin < 6 else []
        r_out, r_in = rank(outgoing), rank(incoming)
        assert r_out == record['outgoing_rank'] and r_in == record['incoming_rank']
        cycles = read_matrix(record['cycles'], record['dimension'])
        assert rank(cycles, record['dimension']) == len(cycles) == record['dimension'] - r_out
        out_width = native[spin - 1]['record']['dimension'] if spin else 0
        assert all(not any(linear_combination_rows(row, outgoing, out_width)) for row in cycles)
        representatives = [cycles[i] for i in record['cohomology_representative_rows']]
        duals = read_matrix(record['full_cohomology_duals'], record['dimension'])
        dimension = record['dimension'] - r_out - r_in
        assert dimension == record['cohomology_dimension'] == len(representatives) == len(duals)
        assert all(dot(row, dual) == 0 for row in incoming for dual in duals)
        assert [[dot(row, dual) for dual in duals] for row in representatives] == [[Fraction(i == j) for j in range(dimension)] for i in range(dimension)]
        assert rank(incoming + representatives, record['dimension']) == r_in + dimension
        details[spin].update(outgoing_rank=r_out, incoming_rank=r_in, cohomology_dimension=dimension)
    return dict(group=group, status='passed', input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                realization=realization, counts=dict(counts), records=details)


def corruption_controls():
    original = json.loads((HERE / 'SU3-complex.json').read_text())
    controls = []
    changes = [
        ('incompatible_field', lambda item: item.update(coefficient_field='F_1000003')),
        ('wrong_native_charges', lambda item: item.update(theta=[2, 2, 3])),
        ('incomplete_native_length_coverage', lambda item: item['records'].pop()),
        ('wrong_coordinate_frame', lambda item: item['records'][0]['graded_blocks'][0]['evaluation_minor'][0][0].__setitem__(0,
            item['records'][0]['graded_blocks'][0]['evaluation_minor'][0][0][0] + 1)),
        ('wrong_native_map', lambda item: item['records'][1]['map'][0][0].__setitem__(0,
            item['records'][1]['map'][0][0][0] + 1)),
    ]
    for name, change in changes:
        broken = copy.deepcopy(original)
        change(broken)
        try:
            verify_group('SU3', broken)
        except (AssertionError, ValueError, KeyError, IndexError):
            controls.append(dict(name=name, rejected=True))
        else:
            raise AssertionError('Corrupted certificate accepted: ' + name)
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE / 'independent-review.json')
    args = parser.parse_args()
    start = time.monotonic()
    results = []
    for group in ('SU3', 'SO7', 'G2'):
        result = verify_group(group)
        results.append(result)
        print(json.dumps(result), flush=True)
    receipt = dict(status='passed', groups=results, negative_controls=corruption_controls(), complete_registered_scope=True,
                   independent_implementations=['graded cyclic and multitrace enumeration', 'flavour raising and classical differential',
                   'weight-space symmetric/exterior-power character dimensions', 'full odd-slot-permutation integer trace evaluation',
                   'Fraction Gaussian elimination and cohomology dual checks'],
                   shared_mathematical_inputs=['native letter differential in the existing normalization', 'gauge matrix realizations', 'adjoint root systems'],
                   physical_scope='Classical native holomorphic cohomology only; no new quantum or physical-recombination claim.',
                   script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), seconds=time.monotonic() - start)
    args.output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(status=receipt['status'], seconds=receipt['seconds'], output=str(args.output))), flush=True)


if __name__ == '__main__':
    main()
