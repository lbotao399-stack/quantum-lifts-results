#!/usr/bin/env python3
"""Independent signed symplectic Pfaffian/projector and character verifier."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
import hashlib
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import random
import resource
import time

from characters import dimension, low_degree_controls


def parity(letter):
    return int(len(letter[2]) % 2 == 0)


def inversion_sign(values):
    return (-1) ** sum(a > b for i, a in enumerate(values) for b in values[i + 1:])


@cache
def canonical_trace(word):
    odd_count = sum(map(parity, word))
    options = defaultdict(set)
    for sequence, orientation in ((word, 1), (word[::-1], (-1) ** (
            len(word) + odd_count * (odd_count - 1) // 2))):
        for cut in range(len(word)):
            moved = sum(map(parity, sequence[:cut]))
            options[sequence[cut:] + sequence[:cut]].add(
                orientation * (-1) ** (moved * (odd_count - moved)))
    least = min(options)
    return (next(iter(options[least])), least) if len(options[least]) == 1 else (0, least)


@cache
def canonical_product(traces):
    coefficient, words = 1, []
    for trace in traces:
        sign, value = canonical_trace(trace)
        if not sign:
            return 0, ()
        coefficient *= sign
        words.append(value)
    odd_words = [word for word in words if sum(map(parity, word)) % 2]
    if len(set(odd_words)) != len(odd_words):
        return 0, ()
    coefficient *= inversion_sign(odd_words)
    return coefficient, tuple(sorted(words))


def matchings(points):
    if not points:
        yield ()
        return
    first = points[0]
    for second in points[1:]:
        remainder = tuple(point for point in points if point not in (first, second))
        for rest in matchings(remainder):
            yield ((first, second),) + rest


@cache
def contractions(rank, length, pattern):
    marked = 2 * rank + 2
    excess = length - marked
    assert excess in (0, 1, 2)
    fixed = [(4 * index + 1, 4 * index + 3) for index in range(rank + 1)]
    if excess == 1:
        assert pattern == 0
        fixed = [(1, 2 * marked), (2 * marked + 1, 3)] + fixed[1:]
    elif excess == 2:
        if pattern == 0:
            fixed = [(1, 2 * marked), (2 * marked + 1, 2 * marked + 2),
                     (2 * marked + 3, 3)] + fixed[1:]
        elif pattern == 1:
            fixed = [(1, 2 * marked), (2 * marked + 1, 3),
                     (5, 2 * marked + 2), (2 * marked + 3, 7)] + fixed[2:]
        else:
            assert pattern == 2
            fixed += [(2 * marked + 1, 2 * marked + 2),
                      (2 * marked + 3, 2 * marked)]
    else:
        assert pattern == 0
    fixed = [tuple(sorted(edge)) for edge in fixed]
    answer = []
    for pairs in matchings(tuple(range(marked))):
        # Pfaffian sign is the parity of intersecting chords.
        crossings = sum(a < c < b < d or c < a < d < b
                        for (a, b), (c, d) in combinations(pairs, 2))
        coefficient = (-1) ** crossings
        edges = fixed + [(2 * a, 2 * b) for a, b in pairs]
        adjacent = {}
        for a, b in edges:
            assert a < b and a not in adjacent and b not in adjacent
            adjacent[a], adjacent[b] = b, a
        assert len(adjacent) == 2 * length
        unused, cycles = set(range(length)), []
        while unused:
            first = 2 * min(unused)
            halfedge, cycle = first, []
            while True:
                vertex = halfedge // 2
                assert vertex in unused
                unused.remove(vertex)
                cycle.append(vertex)
                outgoing = halfedge ^ 1
                halfedge = adjacent[outgoing]
                coefficient *= 1 if outgoing < halfedge else -1
                if halfedge == first:
                    break
            cycles.append(tuple(cycle))
        answer.append((coefficient, tuple(cycles)))
    return tuple(answer)


def reconstruct(letters, rank, pattern):
    answer = Counter()
    for coefficient, cycles in contractions(rank, len(letters), pattern):
        ordered_odd = [index for cycle in cycles for index in cycle if parity(letters[index])]
        coefficient *= inversion_sign(ordered_odd)
        sign, word = canonical_product(tuple(tuple(letters[index] for index in cycle) for cycle in cycles))
        if sign:
            answer[word] += coefficient * sign
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def act(row, raising):
    answer = Counter()
    for words, coefficient in row.items():
        for trace_index, trace in enumerate(words):
            for index, (plus, minus, theta) in enumerate(trace):
                if raising and minus:
                    factor, value = plus + 1, (plus + 1, minus - 1, theta)
                elif not raising and plus:
                    factor, value = minus + 1, (plus - 1, minus + 1, theta)
                else:
                    continue
                altered = words[:trace_index] + (trace[:index] + (value,) + trace[index + 1:],) + words[trace_index + 1:]
                sign, word = canonical_product(altered)
                if sign:
                    answer[word] += coefficient * factor * sign
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def project(row, maximum_spin):
    # Expand the complete projector as a polynomial first, independently
    # of the production sequential factor application.
    polynomial = [1]
    for spin in range(1, maximum_spin + 1):
        following = [0] * (len(polynomial) + 1)
        for degree, coefficient in enumerate(polynomial):
            following[degree] += spin * (spin + 1) * coefficient
            following[degree + 1] -= coefficient
        polynomial = following
    answer = Counter()
    power = row
    for coefficient in polynomial:
        for word, value in power.items():
            answer[word] += coefficient * value
        power = act(act(power, True), False)
    answer = {word: value for word, value in answer.items() if value}
    if answer:
        divisor = gcd(*answer.values())
        if answer[min(answer)] < 0:
            divisor *= -1
        answer = {word: value // divisor for word, value in answer.items()}
    return answer


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in word)


def decode_row(row):
    return {decode_word(word): Fraction(value) for value, word in row}


def determinant_mod(matrix, prime):
    result = 1
    matrix = [[int(value) % prime for value in row] for row in matrix]
    for col in range(len(matrix)):
        pivot = next((row for row in range(col, len(matrix)) if matrix[row][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            result *= -1
        value = matrix[col][col]
        result = result * value % prime
        inverse = pow(value, -1, prime)
        for row in range(col + 1, len(matrix)):
            factor = matrix[row][col] * inverse % prime
            if factor:
                matrix[row][col:] = [(a - factor * b) % prime
                                     for a, b in zip(matrix[row][col:], matrix[col][col:])]
    return result % prime


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == '.gz' else data)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(source, output, with_characters=True):
    started = time.monotonic()
    data = load(source)
    rank, length, weight = data['rank'], data['length'], tuple(data['weight'])
    assert weight[0] == weight[1] and weight[3:] == (0, 0)
    generated, terms, controls = [], 0, 0
    for index, (recipe, stored) in enumerate(zip(data['recipes'], data['relations'])):
        letters = tuple((a, b, tuple(theta)) for a, b, theta in recipe['letters'])
        assert len(letters) == length
        assert all(a >= 0 and b >= 0 and theta in ((), (0,))
                   and (theta or a + b) for a, b, theta in letters)
        recipe_weight = (sum(a for a, b, theta in letters),
                         sum(b for a, b, theta in letters)) + tuple(
                             sum(index in theta for a, b, theta in letters)
                             for index in range(3))
        assert recipe_weight == weight, ('incorrect recipe charge', index)
        raw = reconstruct(letters, rank, recipe['pattern'])
        projected = project(raw, weight[0])
        assert projected == decode_row(stored), ('relation mismatch', index)
        assert not act(projected, True), ('not a highest weight', index)
        generated.append(projected)
        terms += len(projected)
        if index % 25 == 0:
            print('relation', length, index + 1, len(projected), time.monotonic() - started, flush=True)
    assert len(generated) == len(data['recipes']) == len(data['relations'])
    pivots = [decode_word(word) for word in data['minor']['coordinate_words']]
    determinant = determinant_mod([[row.get(word, 0) for word in pivots] for row in generated],
                                  data['minor']['prime'])
    assert determinant == data['minor']['determinant'] and determinant
    actual = formal = None
    char_controls = None
    if with_characters:
        char_controls = low_degree_controls()
        print('character_controls', char_controls, time.monotonic() - started, flush=True)
        actual, actual_weights = dimension(rank, weight, length)
        formal, formal_weights = dimension(length, weight, length)
        assert actual == data['native_dimension'] and formal == data['formal_dimension']
        assert formal - actual == len(generated)
    result = {
        'passed': True,
        'source': str(source), 'source_sha256': digest(source),
        'verifier_sha256': digest(Path(__file__)),
        'character_verifier_sha256': digest(Path(__file__).with_name('characters.py')),
        'rank': rank, 'length': length, 'weight': weight,
        'complete_relations_independently_reconstructed': len(generated),
        'exact_projected_coordinate_terms': terms,
        'all_exact_polynomials_match': True,
        'all_recipe_charges_and_native_letters_verified': True,
        'all_raising_residuals_zero': True,
        'independent_minor': {'prime': data['minor']['prime'], 'determinant': determinant},
        'independent_character': None if not with_characters else {
            'finite_dimension': actual, 'stable_dimension': formal,
            'finite_weight_multiplicities': actual_weights,
            'stable_weight_multiplicities': formal_weights,
            'relation_dimension': formal - actual,
            'literal_young_diagram_controls': char_controls},
        'native_imports': [],
        'wall_seconds': round(time.monotonic() - started, 6),
        'cpu_seconds': round(resource.getrusage(resource.RUSAGE_SELF).ru_utime
                             + resource.getrusage(resource.RUSAGE_SELF).ru_stime, 6),
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--skip-characters', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must remain enabled')
    verify(args.source, args.out, not args.skip_characters)
