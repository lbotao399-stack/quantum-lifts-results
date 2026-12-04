#!/usr/bin/env python3
"""Construct honest Sp4 source identities by graded Lie substitution.

The rank-eight Pfaffian is a universal identity for ten adjoint inputs.
Replacing a fresh adjoint input by a graded commutator gives an eleven-
letter identity.  This uses no finite-frame samples and no cohomology input.
Only nonzero rank minors, followed by all exact highest equations, are used.
"""
from collections import Counter
from itertools import combinations, product
import argparse
import json
from pathlib import Path
import time
from functools import lru_cache

import descendant_relations as dr
import minimal_relation_witness as pf
from flint import nmod_mat


LINEAR = ((1, 0, ()), (0, 1, ()), (0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,)))


def source_contents(weight):
    quadratic = [(1, 1, ())]
    quadratic += [(int(direction == 0), int(direction == 1), (i,))
                  for direction, i in product(range(2), range(3))]
    quadratic += [(0, 0, pair) for pair in combinations(range(3), 2)]
    for letter in quadratic:
        remaining = [a - b for a, b in zip(weight, dr.weight(((letter,),)))]
        if min(remaining) >= 0:
            yield tuple(sorted((letter,) + tuple(
                value for value, count in zip(LINEAR, remaining) for _ in range(count))))


def substitute_commutator(row, placeholder, left, right):
    result = Counter()
    backward = -(-1) ** (dr.transport.parity(left) * dr.transport.parity(right))
    for word, coefficient in row.items():
        found = [(i, j) for i, trace in enumerate(word) for j, letter in enumerate(trace)
                 if letter == placeholder]
        assert len(found) == 1
        i, j = found[0]
        for pair, factor in (((left, right), 1), ((right, left), backward)):
            trace = word[i][:j] + pair + word[i][j + 1:]
            sign, canonical = dr.canonical_literal(word[:i] + (trace,) + word[i + 1:])
            if sign:
                result[canonical] += coefficient * factor * sign
    return dr.integral({word: value for word, value in result.items() if value})


def add_independent(row, echelon, prime=1000003):
    column = {word: int(value) % prime for word, value in row.items() if int(value) % prime}
    while column:
        pivot = min(column)
        if pivot not in echelon:
            inverse = pow(column[pivot], -1, prime)
            echelon[pivot] = {word: value * inverse % prime for word, value in column.items()}
            return True
        factor = column[pivot]
        for word, value in echelon[pivot].items():
            changed = (column.get(word, 0) - factor * value) % prime
            if changed:
                column[word] = changed
            else:
                column.pop(word, None)
    return False


def build(kind, output, resume=False):
    start = time.monotonic()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    weight = (1, 0, 7, 2, 2) if kind == 'a' else (1, 1, 6, 2, 2)
    rows, recipes, echelon = [], [], {}
    trials = 0
    if resume:
        import gzip
        import ijson
        intern = {}
        with gzip.open(output / 'source.json.gz', 'rb') as stream:
            for value in ijson.items(stream, 'rows.item'):
                row = {}
                for coefficient, encoded in value:
                    word = dr.native.decoded(encoded)
                    word = intern.setdefault(word, word)
                    row[word] = int(coefficient)
                rows.append(row)
        print(json.dumps({'stage': 'resume_source', 'rows': len(rows), 'unique_words': len(intern)}), flush=True)
    for content_index, content in enumerate(() if resume else source_contents(weight)):
        pairs = set()
        for i in range(len(content)):
            for j in range(i + 1, len(content)):
                left, right = content[i], content[j]
                if left == right and dr.transport.parity(left) == 0:
                    continue
                pairs.add((left, right))
        for left, right in sorted(pairs):
            remaining = list(content)
            remaining.remove(left)
            remaining.remove(right)
            parity = (dr.transport.parity(left) + dr.transport.parity(right)) % 2
            placeholder = (99, 0, () if parity else (0,))
            assert dr.transport.parity(placeholder) == parity and placeholder not in remaining
            remaining.append(placeholder)
            for pair_word in sorted(pf.pair_words(tuple(sorted(remaining)))):
                trials += 1
                relation = dict(pf.pfaffian_relation(pair_word))
                row = substitute_commutator(relation, placeholder, left, right)
                if row and add_independent(row, echelon):
                    assert all(dr.weight(word) == weight for word in row)
                    rows.append(row)
                    recipes.append({'pair_word': dr.native.encoded(pair_word),
                                    'placeholder': list(placeholder[:2]) + [list(placeholder[2])],
                                    'left': list(left[:2]) + [list(left[2])],
                                    'right': list(right[:2]) + [list(right[2])]})
            pf.pfaffian_relation.cache_clear()
        print(json.dumps({'stage': 'direct_pfaffian_source', 'kind': kind,
                          'content_index': content_index, 'source_contents': len(list(source_contents(weight))),
                          'trials': trials, 'independent_rows': len(rows),
                          'terms': sum(map(len, rows)), 'seconds': time.monotonic() - start}), flush=True)
    if not resume:
        dr.native.save_json(output / 'source.json.gz', {'kind': kind, 'weight': weight,
                           'rows': [dr.encode(row) for row in rows], 'recipes': recipes,
                           'finite_identity_proof': 'Rank-eight Pfaffian with one homogeneous adjoint slot replaced by its graded Lie commutator.'})
    dr.word_operation.cache_clear()
    dr.word_operation = lru_cache(maxsize=8192)(dr.word_operation.__wrapped__)
    highest, combinations, controls = dr.highest_combinations_sequential(rows)
    print(json.dumps({'stage': 'full_highest_equations', **controls, 'seconds': time.monotonic() - start}), flush=True)
    images = [dr.native.q(row) for row in highest]
    selected, words = dr.independent_equations(images, with_keys=True)
    rank = len(selected)
    columns = dr.native.pivots(nmod_mat(selected, 1000003)) if rank else []
    minor = [[row[column] % 1000003 for column in columns] for row in selected]
    determinant = int(nmod_mat(minor, 1000003).det()) if rank else 1
    assert determinant
    certificate = {'prime': 1000003, 'rank': rank, 'source_columns': columns,
                   'coordinate_words': [dr.native.encoded(word) for word in words],
                   'determinant': determinant}
    dr.native.save_json(output / 'highest.json.gz', {'kind': kind, 'weight': weight,
                       'rows': [dr.encode(row) for row in highest], 'sequential_recipes': combinations,
                       'images': [dr.encode(row) for row in images], 'highest_control': controls,
                       'rank_certificate': certificate})
    receipt = {'passed_exact_identity_construction_and_highest_checks': True,
               'kind': kind, 'weight': weight, 'Pfaffian_substitution_trials': trials if not resume else 'see generation log',
               'selected_independent_source_rows': len(rows), 'highest_control': controls,
               'Q_image_rank_lower_bound': rank, 'terminal_relation_multiplicity': 9 if kind == 'a' else 13,
               'source_relation_multiplicity': 17 if kind == 'a' else 12,
               'rank_certificate': certificate,
               'source_sha256': dr.native.sha256(__file__), 'seconds': time.monotonic() - start}
    dr.native.save_json(output / 'receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind', choices=('a', 'b'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    build(args.kind, args.output, args.resume)
