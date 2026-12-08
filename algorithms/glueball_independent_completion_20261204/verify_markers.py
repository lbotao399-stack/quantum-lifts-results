#!/usr/bin/env python3
"""Independent complete Pfaffian-marker reconstruction for p=4,5,6.

Only the Python standard library is used. No native trace canonicalizer,
word enumerator, exterior polynomial engine, or Pfaffian implementation is
imported. The colour-trace coefficient is obtained by circular matchings,
explicit auxiliary H/E/F assignments, and dihedral stabilizers.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
import hashlib
from itertools import permutations, product
import json
from math import factorial, prod
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NATIVE_LETTERS = ((0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,)),
                  (0, 1, ()), (1, 0, ()))


def permutation_sign(values):
    return -1 if sum(a > b for i, a in enumerate(values)
                     for b in values[i + 1:]) % 2 else 1


@cache
def canonical_trace(word):
    """Graded cyclicity and antisymmetric-matrix transpose, literally."""
    count = sum(x >= 3 for x in word)
    reverse = (-1) ** (len(word) + count * (count - 1) // 2)
    orientations = defaultdict(set)
    for current, sign in ((word, 1), (word[::-1], reverse)):
        preceding = 0
        for cut, letter in enumerate(current):
            orientations[current[cut:] + current[:cut]].add(
                sign * (-1) ** (preceding * (count - preceding)))
            preceding += letter >= 3
    first = min(orientations)
    signs = orientations[first]
    return (0, first) if len(signs) == 2 else (next(iter(signs)), first)


@cache
def trace_choices(content):
    """Enumerate all independent traces of one specified multiset."""
    if sum(content) < 2:
        return ()
    remaining = list(content)
    first = next(i for i, n in enumerate(content) if n)
    remaining[first] -= 1
    word = [first]
    answer = set()

    def recurse():
        if not any(remaining):
            current = tuple(word)
            sign, canonical = canonical_trace(current)
            if sign and current == canonical:
                answer.add(current)
            return
        for letter, count in enumerate(remaining):
            if count:
                remaining[letter] -= 1
                word.append(letter)
                recurse()
                word.pop()
                remaining[letter] += 1

    recurse()
    return tuple(sorted(answer))


def complete_words(power):
    total = (1, 1, 1, power - 1, power - 1)
    inventory = []
    for content in product(*(range(n + 1) for n in total)):
        for trace in trace_choices(content):
            inventory.append((trace, content,
                              sum(x >= 3 for x in trace) % 2))
    inventory.sort()
    output = []

    def recurse(remaining, minimum, traces):
        if not any(remaining):
            output.append(traces)
            return
        first_remaining = next(i for i, n in enumerate(remaining) if n)
        for index in range(minimum, len(inventory)):
            trace, content, odd = inventory[index]
            if trace[0] < first_remaining:
                continue
            if trace[0] > first_remaining:
                break
            if all(a <= b for a, b in zip(content, remaining)):
                recurse(tuple(b - a for a, b in zip(content, remaining)),
                        index + odd, traces + (trace,))

    recurse(total, 0, ())
    return output


def matrix_trace(assignment):
    """Direct path multiplication of H=diag(1,-1), E01=1, F10=1."""
    answer = 0
    for initial in (0, 1):
        state, coefficient = initial, 1
        for slot in assignment:
            if slot == 0:
                coefficient *= 1 if state == 0 else -1
            elif slot == 1 and state == 0:
                state = 1
            elif slot == 2 and state == 1:
                state = 0
            else:
                coefficient = 0
                break
        if state == initial:
            answer += coefficient
    return answer


@cache
def auxiliary_coefficients(sequence):
    """Explicit marker assignments; no polynomial matrix recurrence."""
    positions = [[i for i, x in enumerate(sequence) if x == letter]
                 for letter in range(5)]
    if any(len(positions[x]) > 3 for x in (3, 4)):
        return ()
    scalar_letters = [x for x in range(3) if positions[x]]
    result = Counter()
    for scalar_slots in permutations(range(3), len(scalar_letters)):
        scalar_code = sum((slot + 1) << (2 * letter)
                          for letter, slot in zip(scalar_letters, scalar_slots))
        for minus_slots in permutations(range(3), len(positions[3])):
            for plus_slots in permutations(range(3), len(positions[4])):
                assignment = [None] * len(sequence)
                markers = [None] * len(sequence)
                for letter, slot in zip(scalar_letters, scalar_slots):
                    assignment[positions[letter][0]] = slot
                for letter, slots, offset in ((3, minus_slots, 3),
                                               (4, plus_slots, 0)):
                    for index, slot in zip(positions[letter], slots):
                        assignment[index] = slot
                        markers[index] = offset + slot
                coefficient = matrix_trace(assignment)
                if coefficient:
                    marker_order = [x for x in markers if x is not None]
                    mask = sum(1 << x for x in marker_order)
                    result[mask, scalar_code] += coefficient * permutation_sign(marker_order)
    return tuple((key, value) for key, value in result.items() if value)


def linear_matchings(word, limit):
    """Disjoint opposite-ghost edges in a path, including the empty set."""
    def recurse(index, sequence, pairs, sign):
        if index == len(word):
            yield tuple(sequence), pairs, sign
            return
        yield from recurse(index + 1, sequence + [word[index]], pairs, sign)
        if (pairs < limit and index + 1 < len(word)
                and {word[index], word[index + 1]} == {3, 4}):
            yield from recurse(index + 2, sequence, pairs + 1,
                               sign * (1 if word[index] == 4 else -1))
    yield from recurse(0, [], 0, 1)


@cache
def trace_coefficients(word, limit):
    """Circular-matching form of the Pfaffian cycle coefficient.

    A circular matching with k tiles has k admissible cuts. These cancel
    the k in the logarithmic cycle weight. The two orientations cancel
    its factor 2. Only the actual dihedral stabilizer remains.
    """
    length = len(word)
    orbit = {v[cut:] + v[:cut] for v in (word, word[::-1])
             for cut in range(length)}
    stabilizer = Fraction(2 * length, len(orbit))
    covers = list(linear_matchings(word, limit))
    if limit and {word[-1], word[0]} == {3, 4}:
        boundary_sign = (-1) ** (sum(x >= 3 for x in word) - 1)
        boundary_sign *= 1 if word[-1] == 4 else -1
        covers.extend((sequence, pairs + 1, sign * boundary_sign)
                      for sequence, pairs, sign
                      in linear_matchings(word[1:-1], limit - 1))
    result = Counter()
    for sequence, pairs, orientation in covers:
        tiles = length - pairs
        weight = Fraction((-1) ** (tiles + 1) * orientation, stabilizer)
        for (mask, scalar_code), coefficient in auxiliary_coefficients(sequence):
            result[mask, scalar_code, pairs] += weight * coefficient
    return tuple((key, value) for key, value in result.items() if value)


@cache
def merge_scalars(left, right):
    values = []
    for letter in range(3):
        a, b = (left >> (2 * letter)) & 3, (right >> (2 * letter)) & 3
        if a and b:
            return None
        if a or b:
            values.append(a or b)
    if len(values) != len(set(values)):
        return None
    return left | right


def exterior_join_sign(left, right):
    return (-1) ** sum((left >> (index + 1)).bit_count()
                      for index in range(6) if right & (1 << index))


@cache
def product_coefficients(words, limit):
    if not words:
        return (((0, 0, 0), Fraction(1)),)
    result = Counter()
    for (left, scalar_left, count_left), a in product_coefficients(words[:-1], limit):
        for (right, scalar_right, count_right), b in trace_coefficients(words[-1], limit):
            if left & right or count_left + count_right > limit:
                continue
            scalars = merge_scalars(scalar_left, scalar_right)
            if scalars is None:
                continue
            result[left | right, scalars, count_left + count_right] += (
                a * b * exterior_join_sign(left, right))
    return tuple((key, value) for key, value in result.items() if value)


def coefficient(words, power):
    answer = Fraction(0)
    for (mask, scalars, doubles), value in product_coefficients(words, power - 4):
        slots = [(scalars >> (2 * letter)) & 3 for letter in range(3)]
        if mask == 63 and doubles == power - 4 and sorted(slots) == [1, 2, 3]:
            answer += permutation_sign(slots) * value
    # Six odd auxiliary markers precede their odd colour matrices.
    # Moving the markers to the front crosses 5+4+3+2+1=15 odd matrices.
    return -answer / prod(factorial(n) for n in Counter(words).values())


def encoded(words):
    return [[[a, b, list(theta)] for a, b, theta
             in (NATIVE_LETTERS[letter] for letter in trace)] for trace in words]


def decode(words):
    return tuple(tuple(NATIVE_LETTERS.index((a, b, tuple(theta)))
                       for a, b, theta in trace) for trace in words)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run(power, output):
    started = time.monotonic()
    source_path = ROOT / 'algorithms/glueball_products_20261204/results' / f'source_p{power}.json.gz'
    # Read only the comparison relation, after fixing all algorithms above.
    source_bytes = source_path.read_bytes()
    source = json.loads(gzip.decompress(source_bytes))
    expected = {decode(word): Fraction(value) for word, value in source['relation']}
    words = complete_words(power)
    print('independent_words', power, len(words), time.monotonic() - started, flush=True)
    calculated = {}
    for index, word in enumerate(words, 1):
        value = coefficient(word, power)
        if value:
            calculated[word] = value
        if index % 5000 == 0:
            print('coefficient_progress', power, index, len(calculated), time.monotonic() - started, flush=True)
    differences = [(word, value, expected.get(word, 0))
                   for word, value in calculated.items()
                   if value != expected.get(word, 0)]
    differences.extend((word, 0, value) for word, value in expected.items()
                       if word not in calculated)
    assert not differences, differences[:3]
    assert len(words) == source['orthogonal_words']
    assert len(calculated) == source['relation_terms']
    first_word = next(iter(calculated))
    changed = dict(expected)
    changed[first_word] += 1
    assert changed != calculated
    deleted = dict(expected)
    del deleted[first_word]
    assert deleted != calculated
    zero_word = next(word for word in words if word not in calculated)
    inserted = dict(expected)
    inserted[zero_word] = Fraction(1)
    assert inserted != calculated
    relation = [[encoded(word), str(value)] for word, value in sorted(calculated.items())]
    report = {
        'power': power,
        'source_path': str(source_path.relative_to(ROOT)),
        'source_sha256': digest(source_bytes),
        'verifier_sha256': digest(Path(__file__).read_bytes()),
        'complete_independent_trace_coordinates': len(words),
        'nonzero_independent_marker_coefficients': len(calculated),
        'zero_independent_marker_coefficients': len(words) - len(calculated),
        'all_coordinates_match': True,
        'comparison_relation_sha256': digest(json.dumps(relation, separators=(',', ':')).encode()),
        'corruption_controls': {'changed_nonzero_coefficient': 'rejected',
                                'deleted_nonzero_coefficient': 'rejected',
                                'inserted_coefficient_on_zero_coordinate': 'rejected'},
        'native_imports': [],
        'wall_seconds': round(time.monotonic() - started, 6),
        'cpu_seconds': round(resource.getrusage(resource.RUSAGE_SELF).ru_utime
                             + resource.getrusage(resource.RUSAGE_SELF).ru_stime, 6),
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'scope': 'Complete first-family Pfaffian relation coefficients only; no physical normal-product bridge or score claim.'}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power', type=int, choices=(4, 5, 6), required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must be enabled')
    run(args.power, args.out)
