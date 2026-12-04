#!/usr/bin/env python3
"""Independent compact-SO adjoint Jacobian on every extracted variation.

This verifier does not import the native pair rule, Fierz reconnection, quantum
action, tree homotopy, or canonicalization.  It constructs the two inserted
compact-generator commutators, contracts their matrix indices with the checked
generator completeness tensor, and reads every resulting index loop.  All
Grassmann signs are obtained by reordering the distinct field occurrences.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import time

import numpy as np

PLUS, MINUS = (1, 0, ()), (0, 1, ())


def clean(expression):
    return {word: coefficient for word, coefficient in expression.items() if coefficient}


def decode(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in word)


def read_expression(rows):
    return {decode(word): Fraction(coefficient) for word, coefficient in rows}


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


@lru_cache(None)
def pure_trace_canonical(trace):
    """All entries are odd; include graded cyclicity and SO transposition."""
    if len(trace) < 2:
        return 0, ()
    candidates = []
    n = len(trace)
    for reversed_word, base in ((trace, 1), (trace[::-1], (-1) ** (n + n * (n - 1) // 2))):
        for k in range(n):
            candidates.append((reversed_word[k:] + reversed_word[:k], base * (-1) ** (k * (n - k))))
    best = min(word for word, _ in candidates)
    signs = {sign for word, sign in candidates if word == best}
    return (next(iter(signs)), best) if len(signs) == 1 else (0, ())


@lru_cache(None)
def pure_canonical(traces):
    coefficient = 1
    canonical = []
    for trace in traces:
        sign, word = pure_trace_canonical(trace)
        if not sign:
            return 0, ()
        coefficient *= sign
        canonical.append(word)
    for i, left in enumerate(canonical):
        for right in canonical[i + 1:]:
            if len(left) % 2 and len(right) % 2:
                if left == right:
                    return 0, ()
                if left > right:
                    coefficient = -coefficient
    return coefficient, tuple(sorted(canonical))


def compact_generators(n):
    """Store K_ab=E_ab-E_ba; the existing T_ab=i*K_ab/sqrt(2)."""
    generators = []
    for a in range(n):
        for b in range(a + 1, n):
            matrix = np.zeros((n, n), dtype=np.int64)
            matrix[a, b], matrix[b, a] = 1, -1
            generators.append(matrix)
    for left, a in enumerate(generators):
        for right, b in enumerate(generators):
            assert -int(np.trace(a @ b)) == 2 * int(left == right)
    tensor = -sum((np.einsum('ij,kl->ijkl', a, a) for a in generators),
                  np.zeros((n, n, n, n), dtype=np.int64))
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    assert int(tensor[i, j, k, l]) == int(i == l and j == k) - int(i == k and j == l)
    for a in generators:
        nested = sum((b @ (b @ a - a @ b) - (b @ a - a @ b) @ b for b in generators),
                     np.zeros((n, n), dtype=np.int64))
        assert np.array_equal(-nested, 2 * (n - 2) * a)
    return {'defining_dimension': n, 'generators': len(generators),
            'trace_metric': 'delta_AB',
            'completeness': '(delta_il delta_jk-delta_ik delta_jl)/2',
            'adjoint_casimir': n - 2, 'all_generator_entries_checked': True}


def index_contraction(words, scalar_index, replacement, n, before_first, before_second, twisted):
    """Contract an explicit two-generator matrix-index graph.

    Field occurrence zero is the source fermion; scalar_index is the unique
    differentiated scalar.  The replacement pair is ordered before the other
    odd fields in the anomaly.  Union-find imposes each Kronecker delta.
    """
    ids = []
    index = 0
    for word in words:
        ids.append(list(range(index, index + len(word))))
        index += len(word)
    inserted = []
    for trace in ids:
        tokens = []
        for occurrence in trace:
            if occurrence == 0 and before_first:
                tokens.append('first')
            if occurrence == scalar_index and before_second:
                tokens.append('second')
            tokens.append(occurrence)
            if occurrence == 0 and not before_first:
                tokens.append('first')
            if occurrence == scalar_index and not before_second:
                tokens.append('second')
        inserted.append(tokens)
    parent = []
    edges = {}
    generators = {}
    for trace in inserted:
        start = len(parent)
        parent.extend(range(start, start + len(trace)))
        for i, token in enumerate(trace):
            edge = start + i, start + (i + 1) % len(trace)
            if isinstance(token, str):
                generators[token] = edge
            else:
                edges[token] = edge
    def root(vertex):
        while parent[vertex] != vertex:
            parent[vertex] = parent[parent[vertex]]
            vertex = parent[vertex]
        return vertex
    def join(left, right):
        parent[root(right)] = root(left)
    a, b = generators['first']
    c, d = generators['second']
    for left, right in ((a, c), (b, d)) if twisted else ((a, d), (b, c)):
        join(left, right)
    edges = {key: (root(a), root(b)) for key, (a, b) in edges.items()}
    nodes = {root(i) for i in range(len(parent))}
    adjacency = defaultdict(list)
    for key, (left, right) in edges.items():
        adjacency[left].append(key)
        adjacency[right].append(key)
    assert all(len(incidences) == 2 for incidences in adjacency.values())
    empty_loops = len(nodes - set(adjacency))
    coefficient = Fraction((-1) ** (int(twisted) + int(not before_first) + int(not before_second)), 2)
    coefficient *= n ** empty_loops
    visited = set()
    loops = []
    occurrence_order = []
    original = [letter for trace in words for letter in trace]
    original[0], original[scalar_index] = replacement
    while len(visited) < len(edges):
        first = min(set(edges) - visited)
        start = edges[first][0]
        current, edge = start, first
        trace = []
        while True:
            assert edge not in visited
            visited.add(edge)
            left, right = edges[edge]
            if current == left:
                current = right
            else:
                assert current == right
                current = left
                coefficient = -coefficient  # X^T=-X, including odd X.
            occurrence_order.append(edge)
            trace.append(original[edge])
            if current == start:
                break
            following = [key for key in adjacency[current] if key not in visited]
            assert len(following) == 1
            edge = following[0]
        loops.append(tuple(trace))
    reference = [0, scalar_index] + [key for key in range(index) if key not in (0, scalar_index)]
    positions = {key: i for i, key in enumerate(reference)}
    coefficient *= permutation_sign([positions[key] for key in occurrence_order])
    sign, word = pure_canonical(tuple(loops))
    return word, coefficient * sign


@lru_cache(None)
def anomaly_column(matrix_word, spectators, n):
    """The physical-component adjoint Jacobian, in compact Tr(T_A T_B)=delta.

    This is -[T,lambda+] at psi and [T,lambda-] at the differentiated scalar,
    plus the exchanged dotted components.  The component sign is fixed by the
    original epsilon convention and is the same for all three physical psi_i.
    """
    psi = (0, 0, (1, 2))
    words = ((psi,) + matrix_word,) + spectators
    flat = [letter for trace in words for letter in trace]
    scalar = [index for index, letter in enumerate(flat) if len(letter[2]) == 1]
    assert len(scalar) == 1 and all(letter in (PLUS, MINUS) for index, letter in enumerate(flat)
                                      if index not in (0, scalar[0]))
    result = Counter()
    for replacement, component_sign in (((PLUS, MINUS), -1), ((MINUS, PLUS), 1)):
        for before_first in (True, False):
            for before_second in (True, False):
                for twisted in (False, True):
                    word, coefficient = index_contraction(words, scalar[0], replacement, n,
                                                          before_first, before_second, twisted)
                    if coefficient:
                        result[word] += component_sign * coefficient
    return tuple(sorted(clean(result).items()))


def main(source_path, output):
    started = time.monotonic()
    source = json.loads(gzip.decompress(source_path.read_bytes()))
    results = []
    for case in source['cases']:
        n = case['defining_dimension']
        colour = compact_generators(n)
        full = Counter()
        flavours = []
        row_count = 0
        for variation in source['adjoint_variations']:
            partial = Counter()
            row_hashes = []
            for row in variation['terms']:
                matrix_word = decode([row['matrix_word']])[0]
                spectators = decode(row['spectator_traces'])
                # Every flavour has the same physical epsilon component rule.
                matrix_word = tuple((a, b, (0,) if theta else ()) for a, b, theta in matrix_word)
                spectators = tuple(tuple((a, b, (0,) if theta else ()) for a, b, theta in trace)
                                   for trace in spectators)
                coefficient = Fraction(row['physical_component_coefficient'])
                column = anomaly_column(matrix_word, spectators, n)
                literal = json.dumps([[word, str(value)] for word, value in column], separators=(',', ':')).encode()
                row_hashes.append(hashlib.sha256(literal).hexdigest())
                for word, value in column:
                    partial[word] += coefficient * value
                row_count += 1
                if row_count % 1000 == 0:
                    print('anomaly_rows', n, source['power'], row_count, round(time.monotonic() - started, 3), flush=True)
            partial = clean(partial)
            for word, value in partial.items():
                full[word] += value
            flavours.append({'flavour_index': variation['flavour_index'],
                             'variation_terms': len(variation['terms']),
                             'anomaly': [[word, str(value)] for word, value in sorted(partial.items())],
                             'individual_column_sha256': row_hashes})
        full = clean(full)
        native = read_expression(case['first_image'])
        assert {word: 2 * value for word, value in full.items()} == native, (n, source['power'], full, native)
        # The mutation changes one actual source coefficient, so its whole
        # compact anomaly column must be detected by the exact comparison.
        changed_column = next((column for variation in source['adjoint_variations'] for row in variation['terms']
                               if (column := anomaly_column(decode([row['matrix_word']])[0], decode(row['spectator_traces']), n))), None)
        assert changed_column
        changed_source = Counter(full)
        for word, coefficient in changed_column:
            changed_source[word] += coefficient
        detected = {word: 2 * value for word, value in clean(changed_source).items()} != native
        assert detected
        changed_native_sign = dict(native)
        changed_word = next(iter(changed_native_sign))
        changed_native_sign[changed_word] = -changed_native_sign[changed_word]
        sign_detected = {word: 2 * value for word, value in full.items()} != changed_native_sign
        assert sign_detected
        results.append({'defining_dimension': n, 'power': source['power'],
                        'compact_colour': colour, 'variations_checked': row_count,
                        'flavours': flavours, 'full_anomaly_terms': len(full),
                        'full_anomaly': [[word, str(value)] for word, value in sorted(full.items())],
                        'twice_compact_anomaly_equals_full_native_first_image': True,
                        'coefficient_corruption_detected': detected,
                        'native_sign_corruption_detected': sign_detected})
        print('anomaly_passed', n, source['power'], row_count, len(full), round(time.monotonic() - started, 3), flush=True)
    result = {'source_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
              'independent_method': 'literal compact-generator adjoint Jacobian and matrix-index graph contraction',
              'native_action_or_canonicalization_imported': False, 'cases': results,
              'wall_seconds': round(time.monotonic() - started, 3)}
    output.write_text(json.dumps(result, separators=(',', ':'), sort_keys=True) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    assert __debug__
    main(args.source, args.out)
