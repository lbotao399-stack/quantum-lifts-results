#!/usr/bin/env python3
"""Independent signed-trace checks on complete 3+3 and 3+3+3 word banks.

The reviewer implements canonicalization, Leibniz differentiation, raising
actions, and determinant-covariant orbit signs separately.  Only the native
single-letter Q0 definition is shared.  These are decisive algebra controls,
not a substitute for the full SO11 source/correction certificate.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
import argparse
import json
import time


def parity(letter):
    return (1 + len(letter[2])) % 2


@lru_cache(None)
def trace_canonical(trace):
    """Independent cyclic and orthogonal-reversal equivalence class."""
    presentations = {}
    reversed_sign = (-1) ** (len(trace) + sum(parity(a) * parity(b)
        for i, a in enumerate(trace) for b in trace[i + 1:]))
    for order, orientation in ((trace, 1), (trace[::-1], reversed_sign)):
        for cut in range(len(trace)):
            shifted = order[cut:] + order[:cut]
            sign = orientation * (-1) ** (sum(map(parity, order[:cut])) *
                                           sum(map(parity, order[cut:])))
            if shifted in presentations and presentations[shifted] != sign:
                return 0, ()
            presentations[shifted] = sign
    if not presentations:
        raise ValueError("Empty traces do not occur in these controls")
    key = min(presentations)
    return presentations[key], key


@lru_cache(None)
def canonical(word):
    factors = []
    sign = 1
    for trace in word:
        orientation, normalized = trace_canonical(trace)
        if not orientation:
            return 0, ()
        sign *= orientation
        factors.append(normalized)
    odd_factors = [tr for tr in factors if sum(map(parity, tr)) % 2]
    if len(odd_factors) != len(set(odd_factors)):
        return 0, ()
    sign *= (-1) ** sum(a > b for i, a in enumerate(odd_factors)
                       for b in odd_factors[i + 1:])
    return sign, tuple(sorted(factors))


def clean(row):
    return {key: value for key, value in row.items() if value}


def differential(row, single_letter_q):
    answer = Counter()
    for word, coefficient in row.items():
        prefix = 0
        for factor, trace in enumerate(word):
            for place, letter in enumerate(trace):
                for value, left, right in single_letter_q(letter):
                    replacement = trace[:place] + (left, right) + trace[place + 1:]
                    sign, term = canonical(word[:factor] + (replacement,) + word[factor + 1:])
                    if sign:
                        answer[term] += coefficient * value * sign * (-1) ** prefix
                prefix += parity(letter)
    return clean(answer)


def raising(row, root):
    answer = Counter()
    for word, coefficient in row.items():
        for factor, trace in enumerate(word):
            for place, (a, b, theta) in enumerate(trace):
                if root == 3:
                    if not b:
                        continue
                    changed, factor_value = (a + 1, b - 1, theta), a + 1
                else:
                    source, target = ((1, 0) if root == 1 else (2, 1))
                    if source not in theta or target in theta:
                        continue
                    changed = (a, b, tuple(sorted(target if z == source else z for z in theta)))
                    factor_value = 1
                replacement = trace[:place] + (changed,) + trace[place + 1:]
                sign, term = canonical(word[:factor] + (replacement,) + word[factor + 1:])
                if sign:
                    answer[term] += coefficient * factor_value * sign
    return clean(answer)


def independent_orbit(word):
    answers = {}
    for scalar_permutation in permutations(range(3)):
        determinant = (-1) ** sum(a > b for i, a in enumerate(scalar_permutation)
                                 for b in scalar_permutation[i + 1:])
        for swap in (False, True):
            coefficient = determinant * (-1 if swap else 1)
            factors = []
            for trace in word:
                letters = []
                for a, b, theta in trace:
                    indices = tuple(scalar_permutation[j] for j in theta)
                    coefficient *= (-1) ** sum(x > y for i, x in enumerate(indices)
                                               for y in indices[i + 1:])
                    letters.append((b, a, tuple(sorted(indices))) if swap
                                   else (a, b, tuple(sorted(indices))))
                factors.append(tuple(letters))
            orientation, term = canonical(tuple(factors))
            if not orientation:
                return word, 0
            value = coefficient * orientation
            if term in answers and answers[term] != value:
                return min(answers), 0
            answers[term] = value
    representative = min(answers)
    return representative, answers[representative]


def validate():
    import mixed_incoming  # Bootstrap the pinned runtime; no algebra operation is called here.
    from fortuity.full.letters import Q_letter
    from so11_algebra import natural_primitive, natural_leading_terms, coefficient_orbit

    alphabet = ((0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,)), (1, 0, ()), (0, 1, ()))
    traces = sorted({value[0] for letters in product(alphabet, repeat=3)
                     for sign, value in [canonical((letters,))] if sign})
    counts = Counter()
    all_parents = set()
    for factor_count in (2, 3):
        sources = sorted({word for raw in combinations_with_replacement(traces, factor_count)
                          for sign, word in [canonical(raw)] if sign})
        transpose = defaultdict(dict)
        for word in sources:
            primitive = natural_primitive(word)
            assert differential(primitive, Q_letter) == {word: 1}
            for parent, coefficient in primitive.items():
                assert canonical(parent) == (1, parent)
                transpose[parent][word] = coefficient
                all_parents.add(parent)
                counts['forward_entries'] += 1
            for root in (1, 2, 3):
                left = raising(primitive, root)
                right = Counter()
                for target, coefficient in raising({word: 1}, root).items():
                    for parent, value in natural_primitive(target).items():
                        right[parent] += coefficient * value
                assert left == clean(right)
                counts['independent_raising_commutators'] += 1
        for parent, row in sorted(transpose.items()):
            # Equality of complete columns catches extraneous inverse terms,
            # as well as missing or incorrectly signed forward terms.
            inverse = natural_leading_terms(parent)
            assert inverse == row, {'parent': parent, 'expected': row, 'actual': inverse}
            counts['complete_inverse_columns'] += 1
        counts[f'complete_{factor_count}_odd_trace_sources'] = len(sources)

    for parent in sorted(all_parents):
        expected = independent_orbit(parent)
        actual = coefficient_orbit(parent)
        if expected[1] == 0:
            assert actual[1] == 0
        else:
            assert actual == expected
        counts['independent_covariant_orbits'] += 1

    # Explicit negative stabilizers and repeated odd trace factors must vanish.
    negative_controls = 0
    for trace in traces:
        if sum(map(parity, trace)) % 2:
            assert canonical((trace, trace))[0] == 0
            negative_controls += 1
    return {'status': 'passed', 'shared_native_definition': 'Q_letter only; production homotopy is the object under test',
            'source_scope': 'Every canonical product of two or three length-three traces over all five first jets',
            'not_a_full_panel_certificate': True, 'negative_repeated_odd_factor_controls': negative_controls,
            **counts}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    from so11 import setup
    setup(args.sources)
    start = time.monotonic_ns()
    result = validate()
    result['wall_ns'] = time.monotonic_ns() - start
    result['code_sha256'] = {name: sha256((Path(__file__).parent / name).read_bytes()).hexdigest()
                             for name in ('so11_independent_algebra.py', 'so11_algebra.py')}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, sort_keys=True))
