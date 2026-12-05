#!/usr/bin/env python3
"""Fresh literal four-cubic networks; no evaluated value selects a recipe."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import hashlib
import json
from pathlib import Path
import random
import resource
import time

HERE = Path(__file__).resolve().parent


def sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def half_patterns():
    answer = []
    for a in range(4):
        for b, c in combinations([axis for axis in range(4) if axis != a], 2):
            for middle in combinations_with_replacement(range(4), 3):
                answer.append({'id': len(answer), 'end': [a, b, c], 'middle': list(middle)})
    assert len(answer) == 4 * 3 * 20 == 240
    return answer


def half_words(pattern, side, marked=False):
    """Literal native words on each open arm; side changes block order only.

    A bracket is expanded before any transpose is considered. Reversing the
    right half's application order reverses the *operator blocks*, not the
    two letters inside its native commutator.
    """
    assert side in ('left', 'right')
    for i, j in combinations(range(4), 2):
        other = [label for label in range(4) if label not in (i, j)]
        for k, l in (other, other[::-1]):
            bracket_terms = [(1, ((i, j),))] if marked else [
                (1, ((i,), (j,))), (-1, ((j,), (i,)))]
            for order in permutations(range(3)):
                for coefficient, mark in bracket_terms:
                    arms = [[] for _ in range(4)]
                    arms[pattern['end'][0]].append(mark)
                    arms[pattern['end'][1]].append(((k,),))
                    arms[pattern['end'][2]].append(((l,),))
                    for axis, label in zip(pattern['middle'], order):
                        arms[axis].append(((label,),))
                    if side == 'right':
                        arms = [blocks[::-1] for blocks in arms]
                    words = tuple(tuple(letter for block in blocks for letter in block) for blocks in arms)
                    yield coefficient * sign((i, j, k, l)) * sign(order), words


def literal_edge_words(candidate, halves=None, preimage=False):
    """Yield every scalar graph term, in original native X/Y normalization.

    Each term has four edge words. Edge r joins left arm r to right arm
    candidate['join'][r], with the original inverse metric after its word.
    The two internal edges of the two cubic pairs are plain inverse metrics.
    """
    if halves is None:
        halves = half_patterns()
    left = list(half_words(halves[candidate['left_half']], 'left', preimage))
    right = list(half_words(halves[candidate['right_half']], 'right', False))
    for (left_coefficient, left_words), (right_coefficient, right_words) in product(left, right):
        words = tuple(left_words[axis] + right_words[candidate['join'][axis]] for axis in range(4))
        yield left_coefficient * right_coefficient, words


def candidates(count=4096, seed=202612047701):
    rng = random.Random(seed)
    joins = tuple(permutations(range(4)))
    seen, answer = set(), []
    for index in range(count):
        left = index % 240
        join = joins[(index % 240 + index // 240) % 24]
        while True:
            right = rng.randrange(240)
            key = (left, right, join)
            if key not in seen:
                seen.add(key)
                break
        answer.append({'id': index, 'kind': 'literal_four_cubic_terminal',
                       'left_half': left, 'right_half': right, 'join': list(join),
                       'middle_preimage': 'Replace only the left native commutator by Y_ij.'})
    return answer


def symbolic_control(candidate, halves):
    expected = Counter()
    for coefficient, words in literal_edge_words(candidate, halves):
        expected[words] += coefficient
    expected = {words: coefficient for words, coefficient in expected.items() if coefficient}
    actual = Counter()
    source_terms = Counter()
    for coefficient, words in literal_edge_words(candidate, halves, preimage=True):
        source_terms[words] += coefficient
        marked = [(edge, at, letter) for edge, word in enumerate(words)
                  for at, letter in enumerate(word) if len(letter) == 2]
        assert len(marked) == 1
        edge, at, (i, j) = marked[0]
        for factor, replacement in ((1, ((i,), (j,))), (-1, ((j,), (i,)))):
            image = words[:edge] + (words[edge][:at] + replacement + words[edge][at + 1:],) + words[edge + 1:]
            actual[image] += coefficient * factor
    actual = {words: coefficient for words, coefficient in actual.items() if coefficient}
    assert actual == expected
    source_terms = {words: coefficient for words, coefficient in source_terms.items() if coefficient}
    for words in expected:
        assert sum(map(len, words)) == 14
        assert [sum(letter == (i,) for word in words for letter in word) for i in range(4)] == [4, 4, 4, 2]
    for words in source_terms:
        assert sum(map(len, words)) == 13
        assert [sum(i in letter for word in words for letter in word) for i in range(4)] == [4, 4, 4, 2]
    return {'candidate_id': candidate['id'], 'full_Q0_graph_word_identity': True,
            'collected_source_graph_terms': len(source_terms),
            'collected_terminal_graph_terms': len(expected),
            'scope': 'Literal free edge words and original Q0Y commutator only; no finite-colour evaluation.'}


def main():
    resource.setrlimit(resource.RLIMIT_AS, (512 * 1024**2, 512 * 1024**2))
    resource.setrlimit(resource.RLIMIT_CPU, (60, 65))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    halves, bank = half_patterns(), candidates()
    payload = {'schema': 'f4-fresh-literal-four-cubic-candidate-bank-v1',
               'seed': 202612047701, 'half_patterns': halves, 'candidates': bank,
               'evaluation_order': list(range(len(bank))),
               'candidate_count': len(bank), 'complete_invariant_span_claimed': False,
               'selection': 'Pure combinatorics; all240 left half patterns repeat in cycles, joins rotate across cycles, and seeded fresh right halves are chosen without any sampled value or historical pivot list.',
               'normalization': 'Coefficient one for the raw cubic/metric graph and the original12-term pairwise epsilon4 half, followed by the original six-term epsilon3 alternation; no division by the cubic contraction scalar k.'}
    output = HERE / 'candidates.json'
    output.write_text(json.dumps(payload, sort_keys=True, separators=(',', ':')) + '\n')
    controls = [symbolic_control(bank[i], halves) for i in (0, 17, 239, 240)]
    report = {'passed': True, 'generator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'candidate_bank_sha256': hashlib.sha256(output.read_bytes()).hexdigest(),
              'half_count': 240, 'candidate_count': 4096,
              'join_permutations_present': len({tuple(row['join']) for row in bank}),
              'controls': controls, 'colour_evaluations_performed': 0,
              'score_points': 0,
              'resources': {'CPU_ns': time.process_time_ns() - cpu,
                            'wall_ns': time.monotonic_ns() - wall,
                            'peak_RSS_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}}
    (HERE / 'symbolic-controls.json').write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
