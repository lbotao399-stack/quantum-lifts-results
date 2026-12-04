#!/usr/bin/env python3
"""Native symplectic Pfaffian relation and a six-trace descendant witness.

The Pfaffian of ten fundamental indices vanishes in dimension eight.  The
unique matching equal to the fixed matching gives the five-pair-trace
leading term.  This construction uses the original defining trace.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache
from itertools import product
import argparse
import json
from pathlib import Path
import time

import descendant_relations as dr


def pairings(indices):
    if not indices:
        yield ()
        return
    first = indices[0]
    for position, second in enumerate(indices[1:], 1):
        for rest in pairings(indices[1:position] + indices[position + 1:]):
            yield ((first, second),) + rest


def pfaffian_sign(matching):
    return (-1) ** sum(a < c < b < d for index, (a, b) in enumerate(matching)
                       for c, d in matching[index + 1:])


@lru_cache(None)
def contraction_diagrams(count):
    fixed = {i: i ^ 1 for i in range(2 * count)}
    result = []
    for matching in pairings(tuple(range(2 * count))):
        black = {a: b for i, j in matching for a, b in ((i, j), (j, i))}
        remaining, cycles, orientation = set(range(2 * count)), [], 1
        while remaining:
            first = min(remaining)
            current, edge, cycle = first, 0, []
            while True:
                cycle.append(current)
                remaining.remove(current)
                following = (black if edge == 0 else fixed)[current]
                orientation *= -1 if current > following else 1
                current, edge = following, 1 - edge
                if current == first:
                    break
            cycles.append(tuple(cycle))
        coefficient = (-1) ** count * pfaffian_sign(matching) * orientation
        result.append((tuple(cycles), coefficient))
    assert sum(len(cycles) == count for cycles, value in result) == 1
    assert next(value for cycles, value in result if len(cycles) == count) == 1
    return tuple(result)


@lru_cache(maxsize=10000)
def pfaffian_relation(pair_word):
    assert all(len(trace) == 2 for trace in pair_word)
    letters = tuple(letter for trace in pair_word for letter in trace)
    parities = [dr.transport.parity(letter) for letter in letters]
    result = Counter()
    for cycles, coefficient in contraction_diagrams(len(pair_word)):
        order = [index for cycle in cycles for index in cycle]
        coefficient *= (-1) ** sum(order[i] > order[j] and parities[order[i]] and parities[order[j]]
                                     for i in range(len(order)) for j in range(i + 1, len(order)))
        word = tuple(tuple(letters[index] for index in cycle) for cycle in cycles)
        sign, canonical = dr.canonical_literal(word)
        if sign:
            result[canonical] += sign * coefficient
    result = {word: value for word, value in result.items() if value}
    lead = {word: value for word, value in result.items() if len(word) == len(pair_word)}
    sign, canonical = dr.canonical_literal(pair_word)
    assert lead == ({canonical: sign} if sign else {})
    return tuple(result.items())


def pair_words(letters):
    if not letters:
        return {()}
    first, result = letters[0], set()
    seen = set()
    for index in range(1, len(letters)):
        second = letters[index]
        if second in seen:
            continue
        seen.add(second)
        for rest in pair_words(letters[1:index] + letters[index + 1:]):
            sign, word = dr.canonical_literal(((first, second),) + rest)
            if sign:
                result.add(word)
    return result


def six_trace_identity(highest):
    result = Counter()
    for word, value in highest.items():
        assert len(word) == 6 and all(len(trace) == 2 for trace in word)
        parities = [sum(dr.transport.parity(letter) for letter in trace) % 2 for trace in word]
        for omitted in range(6):
            rest = word[:omitted] + word[omitted + 1:]
            reorder = (-1) ** (parities[omitted] * sum(parities[omitted + 1:]))
            for relation, factor in pfaffian_relation(rest):
                sign, canonical = dr.canonical_literal(relation + (word[omitted],))
                if sign:
                    result[canonical] += value * reorder * factor * sign
    result = {word: value for word, value in result.items() if value}
    assert {word: value for word, value in result.items() if len(word) == 6} == {
        word: 6 * value for word, value in highest.items()}
    return result


def trace_product(matrix, word):
    import numpy as np
    result = 1
    for trace in word:
        value = np.eye(len(matrix[0]), dtype=object)
        for index in trace:
            value = value @ matrix[index]
        result *= int(sum(value[i, i] for i in range(len(value))))
    return result


def integer_colour_controls():
    """Independent literal matrix contraction of every small Pfaffian term."""
    import numpy as np
    checks = []
    for rank in (1, 2, 4):
        rng = np.random.default_rng(94819 + rank)
        size, count = 2 * rank, rank + 1
        form = np.zeros((size, size), dtype=object)
        form[:rank, rank:] = np.eye(rank, dtype=object)
        form[rank:, :rank] = -np.eye(rank, dtype=object)
        matrices = []
        for _ in range(2 * count):
            raw = rng.integers(-2, 3, (size, size)).astype(object)
            symmetric = raw + raw.T
            matrices.append(-form @ symmetric)
        result = sum(coefficient * trace_product(matrices, cycles)
                     for cycles, coefficient in contraction_diagrams(count))
        assert result == 0
        # A smaller Pfaffian is not a relation in a larger symplectic rank.
        controls = sum(coefficient * trace_product(matrices, cycles)
                       for cycles, coefficient in contraction_diagrams(count - 1))
        assert controls != 0
        checks.append({'rank': rank, 'matching_count': len(contraction_diagrams(count)),
                       'complete_integer_sum': result, 'lower_degree_negative_control': controls})
    return checks


def literal_two_odd_evaluation(row, rank, seed):
    """Independent exact coefficient of two exterior variables.

    No native polynomial evaluator, trace canonicalizer, or contraction
    diagram is used here.  Each of the two odd letters is a distinct
    exterior generator times an ordinary symplectic matrix.
    """
    import numpy as np
    rng = np.random.default_rng(seed)
    size = 2 * rank
    form = np.zeros((size, size), dtype=object)
    form[:rank, rank:] = np.eye(rank, dtype=object)
    form[rank:, :rank] = -np.eye(rank, dtype=object)
    alphabet = sorted({letter for word in row for trace in word for letter in trace})
    matrices = {}
    for letter in alphabet:
        raw = rng.integers(-1, 2, (size, size)).astype(object)
        matrices[letter] = -form @ (raw + raw.T)
    traces = {}
    answer = 0
    for word, coefficient in row.items():
        odd_order = [letter for trace in word for letter in trace if len(letter[2]) == 0]
        assert sorted(odd_order) == [(0, 1, ()), (1, 0, ())]
        coefficient *= -1 if odd_order[0] == (1, 0, ()) else 1
        for trace in word:
            if trace not in traces:
                value = np.eye(size, dtype=object)
                for letter in trace:
                    value = value @ matrices[letter]
                traces[trace] = int(sum(value[i, i] for i in range(size)))
            coefficient *= traces[trace]
        answer += coefficient
    return int(answer)


def build(output):
    start = time.monotonic()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    controls = integer_colour_controls()
    letters = tuple(sorted(((1, 0, ()), (0, 1, ())) + ((0, 0, (0,)),) * 6
                           + ((0, 0, (1,)),) * 2 + ((0, 0, (2,)),) * 2))
    words = sorted(pair_words(letters))
    print(json.dumps({'stage': 'all_six_pair_trace_monomials', 'count': len(words),
                      'seconds': time.monotonic() - start}), flush=True)
    highest, recipes, checks = dr.highest_combinations([{word: 1} for word in words])
    assert len(highest) == 1
    relation = six_trace_identity(highest[0])
    for operation in [('Etheta', 0, 1), ('Etheta', 1, 2), ('Ez', 0, 1)] + [
            ('A', i, direction) for i, direction in product(range(3), range(2))]:
        assert not dr.apply(relation, operation)
    assert not dr.native.q(relation)
    odd_checks = []
    for rank, seed in ((4, 94831), (4, 94841), (4, 94851), (6, 94861)):
        value = literal_two_odd_evaluation(relation, rank, seed)
        assert (value == 0) if rank == 4 else (value != 0)
        odd_checks.append({'rank': rank, 'seed': seed, 'exact_exterior_coefficient': value})
    word, coefficient = next(iter(highest[0].items()))
    receipt = {'passed': True, 'group': 'Sp4', 'native_weight': [1, 1, 6, 2, 2],
               'length': 12, 'coordinate_degree': 12,
               'full_GL_highest_shape': [4, 4, 1, 1, 1, 1],
               'complete_six_pair_monomials': len(words), 'highest_checks': checks,
               'finite_identity': 'Rank-eight Pfaffian on ten fundamental indices; sum over six omitted pairs.',
               'polynomial_terms': len(relation), 'six_trace_terms': len(highest[0]),
               'exact_Q0_residual_terms': 0, 'all_nine_exact_highest_residuals': 0,
               'detector_word': dr.native.encoded(word), 'detector_pairing': int(6 * coefficient),
               'detector_boundary_proof': 'Q0 preserves trace count, while every length-eleven cochain has at most five nonzero traces.',
               'integer_colour_controls': controls,
               'independent_full_two_odd_integer_controls': odd_checks,
               'code_sha256': dr.native.sha256(__file__), 'seconds': time.monotonic() - start}
    dr.native.save_json(output / 'polynomial.json.gz', {'polynomial': dr.encode(relation),
                        'six_trace_highest': dr.encode(highest[0]), 'six_trace_recipe': recipes[0]})
    dr.native.save_json(output / 'receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    build(args.output)
