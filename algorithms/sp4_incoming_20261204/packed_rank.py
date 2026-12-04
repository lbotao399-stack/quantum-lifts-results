#!/usr/bin/env python3
"""Complete literal identity-image rank lower bounds in compact coordinates.

Bytes encode the seven original undifferentiated native Taylor letters. They
do not change their ordering, normalization, parity or differential. All terms
of every generated polynomial are retained modulo the stated prime. Each
row is the reduction of an explicitly defined rational highest projection
of an exact symplectic Pfaffian identity; nonzero minors give rational rank
lower bounds, while no modular zero is used as a rational zero certificate.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import random
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import relations as original
from flint import nmod_mat

PRIME = 1000003
WEIGHT = (0, 0, 8, 3, 3)
SUBSETS = tuple(sorted(s for k in range(1, 4) for s in combinations(range(3), k)))
INDEX = {s: i for i, s in enumerate(SUBSETS)}
PARITY = tuple((len(s) + 1) % 2 for s in SUBSETS)
BUCKETS = 384
DOMAIN = b'sp4-incoming-packed-full-image-v1\0'


def encode_word(word):
    assert all(a == b == 0 for trace in word for a, b, _ in trace)
    return tuple(bytes(INDEX[s] for _, _, s in trace) for trace in word)


def decode_word(word):
    return tuple(tuple((0, 0, SUBSETS[i]) for i in trace) for trace in word)


@lru_cache(maxsize=120000)
def trace_canonical(trace):
    if len(trace) < 2:
        return 0, b''
    fermions = sum(PARITY[i] for i in trace)
    choices = {}
    for orient, initial in ((trace, 1), (trace[::-1], (-1) ** (len(trace) + fermions * (fermions - 1) // 2))):
        prefix = 0
        for shift in range(len(trace)):
            sign = initial * (-1) ** (prefix * (fermions - prefix))
            rotated = orient[shift:] + orient[:shift]
            if rotated in choices and choices[rotated] != sign:
                return 0, b''
            choices[rotated] = sign
            prefix += PARITY[orient[shift]]
    chosen = min(choices)
    return choices[chosen], chosen


@lru_cache(maxsize=120000)
def canonical(word):
    factor, traces = 1, []
    odd_traces = []
    for trace in word:
        sign, chosen = trace_canonical(trace)
        if not sign:
            return 0, ()
        factor *= sign
        if sum(PARITY[i] for i in chosen) % 2:
            if chosen in odd_traces:
                return 0, ()
            factor *= (-1) ** sum(previous > chosen for previous in odd_traces)
            odd_traces.append(chosen)
        traces.append(chosen)
    return factor, tuple(sorted(traces))


def clean(row):
    return {word: value % PRIME for word, value in row.items() if value % PRIME}


@lru_cache(maxsize=120000)
def action_word(word, i, j):
    result = Counter()
    for t, trace in enumerate(word):
        for position, letter in enumerate(trace):
            subset = SUBSETS[letter]
            if j not in subset or i in subset:
                continue
            target = tuple(sorted(i if x == j else x for x in subset))
            factor = (-1) ** (subset.index(j) + sum(x < i for x in subset if x != j))
            changed = word[:t] + (trace[:position] + bytes([INDEX[target]]) + trace[position + 1:],) + word[t + 1:]
            sign, output = canonical(changed)
            if sign:
                result[output] += sign * factor
    return tuple((word, value) for word, value in result.items() if value)


def action(row, i, j):
    result = Counter()
    for word, value in row.items():
        for target, coefficient in action_word(word, i, j):
            result[target] += value * coefficient
    return clean(result)


def highest(row):
    # The rational extremal projector uses these original root shifts.
    # Every divisor k*(weight+shift+k-1) is positive and below PRIME.
    for i, j, shift in ((1, 2, 2), (0, 2, 3), (0, 1, 2)):
        result, raised, coefficient, order = Counter(row), row, 1, 0
        while raised:
            order += 1
            raised = action(raised, i, j)
            if not raised:
                break
            divisor = order * (WEIGHT[2 + i] - WEIGHT[2 + j] + shift + order - 1)
            assert 0 < divisor < PRIME
            coefficient = -coefficient * pow(divisor, -1, PRIME) % PRIME
            lowered = raised
            for _ in range(order):
                lowered = action(lowered, j, i)
            for word, value in lowered.items():
                result[word] += coefficient * value
            result = Counter(clean(result))
        row = clean(result)
    assert not action(row, 0, 1) and not action(row, 1, 2)
    return row


def letter_splits(letter):
    subset = SUBSETS[letter]
    result = []
    for size in range(1, len(subset)):
        for first in combinations(subset, size):
            second = tuple(i for i in subset if i not in first)
            exponent = len(subset) + (len(first) + 1) * len(second) + sum(i > j for i in first for j in second)
            result.append((INDEX[first], INDEX[second], (-1) ** exponent))
    return tuple(result)


SPLITS = tuple(letter_splits(i) for i in range(7))


@lru_cache(maxsize=120000)
def q_word(word):
    result, preceding = Counter(), 0
    for t, trace in enumerate(word):
        for position, letter in enumerate(trace):
            for first, second, coefficient in SPLITS[letter]:
                changed = word[:t] + (trace[:position] + bytes([first, second]) + trace[position + 1:],) + word[t + 1:]
                sign, target = canonical(changed)
                if sign:
                    result[target] += (-1) ** preceding * coefficient * sign
            preceding += PARITY[letter]
    return tuple((word, coefficient) for word, coefficient in result.items() if coefficient)


def q(row):
    result = Counter()
    for word, value in row.items():
        for target, coefficient in q_word(word):
            result[target] += value * coefficient
    return clean(result)


def pfaffian(letters, pattern):
    parity = tuple(PARITY[i] for i in letters)
    result = Counter()
    for coefficient, cycles, inversions in original.relation.__globals__['contractions'](4, len(letters), pattern):
        coefficient *= (-1) ** sum(parity[i] * parity[j] for i, j in inversions)
        word = tuple(bytes(letters[i] for i in cycle) for cycle in cycles)
        sign, target = canonical(word)
        if sign:
            result[target] += sign * coefficient
    return clean(result)


@lru_cache(maxsize=160000)
def feature(word):
    payload = bytes([len(word)]) + b''.join(bytes([len(trace)]) + trace for trace in word)
    digest = hashlib.sha256(DOMAIN + payload).digest()
    return int.from_bytes(digest[:8], 'big') % BUCKETS, 1 if digest[8] & 1 else -1


def full_features(row):
    values = [0] * BUCKETS
    for word, value in row.items():
        slot, sign = feature(word)
        values[slot] += sign * value
    return [v % PRIME for v in values]


def write(path, data):
    original.write_json(path, data)


def controls(work):
    started = time.process_time_ns()
    checks, checked_words = [], 0
    for length in (10, 11, 12):
        path = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
        state = pickle.loads(gzip.decompress(path.read_bytes()))
        assert state['source_pins'] == original.pins()
        for block_id, block in sorted(state['blocks'].items()):
            if not block['rows']:
                continue
            for index in sorted({0, len(block['rows']) - 1}):
                recipe = block['recipes'][index]
                letters = tuple(INDEX[tuple(s)] for _, _, s in recipe['letters'])
                raw = pfaffian(letters, recipe['pattern'])
                source = highest(raw)
                expected = clean({encode_word(w): c for w, c in block['rows'][index].items()})
                assert bool(source) == bool(expected)
                factor = source[min(source)] * pow(expected[min(expected)], -1, PRIME) % PRIME
                assert source == {w: c * factor % PRIME for w, c in expected.items()}
                output = q(source)
                expected_output = clean({encode_word(w): c * factor for w, c in original.q_literal(block['rows'][index]).items()})
                assert output == expected_output
                assert not q(output)
                for word in source:
                    sign, target = original.canonical_literal(decode_word(word))
                    assert sign == 1 and encode_word(target) == word
                checked_words += len(source) + len(output)
                checks.append({'length': length, 'block': block_id, 'recipe_index': index,
                               'source_terms': len(source), 'image_terms': len(output), 'scalar_mod_prime': factor})
    receipt = {'schema': 'packed-native-full-polynomial-controls-v1', 'passed': True,
               'prime': PRIME, 'checks': checks, 'complete_compared_coordinates': checked_words,
               'source_sha256': original.sha(__file__), 'original_source_pins': original.pins(),
               'cpu_ns': time.process_time_ns() - started,
               'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               'claim': 'Every coefficient in every selected old control polynomial compared; new-rank run has not started.'}
    write(work / 'packed-controls.json', receipt)
    print(json.dumps({k: receipt[k] for k in ('passed', 'complete_compared_coordinates', 'cpu_ns', 'peak_rss_kib')}), flush=True)


def run(work, length, goal, soft_cpu):
    started, clock = time.process_time_ns(), time.monotonic_ns()
    control = json.loads((work / 'packed-controls.json').read_text())
    assert control['passed'] and control['source_sha256'] == original.sha(__file__)
    assert control['original_source_pins'] == original.pins()
    output = work / f'packed-rank-Y{length}.json'
    if output.exists():
        state = json.loads(output.read_text())
        assert state['source_sha256'] == original.sha(__file__)
        assert state['goal'] == goal and state['prime'] == PRIME
        assert state['original_source_pins'] == original.pins()
        assert state['length'] == length and tuple(state['weight']) == WEIGHT
        assert state['feature_domain_hex'] == DOMAIN.hex() and state['buckets'] == BUCKETS
    else:
        state = {'schema': 'packed-full-identity-image-rank-v1', 'length': length, 'weight': WEIGHT,
                 'group': 'Sp4', 'prime': PRIME, 'goal': goal, 'source_sha256': original.sha(__file__),
                 'original_source_pins': original.pins(),
                 'feature_domain_hex': DOMAIN.hex(), 'buckets': BUCKETS, 'attempts': 0,
                 'selected_recipes': [], 'rows': [], 'runs': [], 'complete_goal': False}
    if state['complete_goal']:
        print(json.dumps({'retained': output.name, 'rank_lower_bound': len(state['rows'])}), flush=True)
        return
    rng = random.Random(202612046500 + length)
    if 'rng_state' in state:
        r = state['rng_state']
        rng.setstate((r[0], tuple(r[1]), r[2]))
    contents = [tuple(INDEX[s] for _, _, s in c) for c in original.native.contents(WEIGHT, length)]
    count_patterns = len(original.patterns(4, length))
    space = original.RowSpace(PRIME)
    for values in state['rows']:
        assert space.add({i: v for i, v in enumerate(values) if v})
    while len(state['rows']) < goal and time.process_time_ns() - started < soft_cpu * 10**9:
        attempt = state['attempts']
        letters = list(contents[attempt % len(contents)])
        rng.shuffle(letters)
        pattern = (attempt // len(contents)) % count_patterns
        state['attempts'] += 1
        projected = highest(pfaffian(letters, pattern))
        image = q(projected)
        values = full_features(image)
        if space.add({i: v for i, v in enumerate(values) if v}):
            state['rows'].append(values)
            state['selected_recipes'].append({'letters': letters, 'pattern': pattern, 'attempt': attempt,
                                             'source_terms_mod_prime': len(projected), 'image_terms_mod_prime': len(image)})
            state['rng_state'] = rng.getstate()
            write(output, state)
            if len(state['rows']) % 10 == 0 or len(state['rows']) == goal:
                print(json.dumps({'stage': 'full_image_rank', 'length': length, 'rank_lower_bound': len(state['rows']),
                                  'goal': goal, 'attempts': state['attempts'],
                                  'cpu_seconds': (time.process_time_ns() - started) / 10**9,
                                  'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
    state['rng_state'] = rng.getstate()
    columns = space.pivots
    matrix = nmod_mat([[row[j] for j in columns] for row in state['rows']], PRIME)
    determinant = int(matrix.det()) if columns else 1
    assert determinant
    state['minor'] = {'columns': columns, 'determinant': determinant, 'order': len(columns)}
    state['complete_goal'] = len(state['rows']) == goal
    state['runs'].append({'cpu_ns': time.process_time_ns() - started, 'wall_ns': time.monotonic_ns() - clock,
                          'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          'attempts_at_end': state['attempts'], 'rank_at_end': len(state['rows'])})
    write(output, state)
    print(json.dumps({'length': length, 'rank_lower_bound': len(columns), 'goal_complete': state['complete_goal'],
                      'determinant': determinant, 'cpu_seconds': state['runs'][-1]['cpu_ns'] / 10**9}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--controls', action='store_true')
    parser.add_argument('--length', type=int, choices=(11, 12))
    parser.add_argument('--goal', type=int)
    parser.add_argument('--soft-cpu', type=int, default=525)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    if args.controls:
        controls(args.work)
    else:
        assert (args.length, args.goal) in ((11, 116), (12, 195))
        run(args.work, args.length, args.goal, args.soft_cpu)
