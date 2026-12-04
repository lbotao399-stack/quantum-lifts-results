#!/usr/bin/env python3
"""Highest Sp4 terminal identities with a cubic adjoint Pfaffian input.

The fully graded-symmetric product of three adjoint matrices is again a
symplectic adjoint matrix.  The rank-eight Pfaffian therefore vanishes
when a fresh input is replaced by this cubic.  Highest kernels are taken
in the small decorated tensor domain before expanding trace identities.
"""
from collections import Counter
from itertools import combinations, permutations, product
import argparse
import json
import math
from pathlib import Path
import random
import time

import descendant_relations as dr
import minimal_relation_witness as pf
from flint import fmpz_mat


def symmetric(letters):
    counts = Counter(letters)
    if any(count > 1 and dr.transport.parity(letter) for letter, count in counts.items()):
        return 0, ()
    sign = (-1) ** sum(a > b and dr.transport.parity(a) and dr.transport.parity(b)
                       for i, a in enumerate(letters) for b in letters[i + 1:])
    return sign, tuple(sorted(letters))


def make_domain(letters):
    result = set()
    for indices in combinations(range(len(letters)), 3):
        triple = tuple(letters[i] for i in indices)
        sign, triple = symmetric(triple)
        if not sign:
            continue
        remaining = [letter for i, letter in enumerate(letters) if i not in indices]
        for single in set(remaining):
            rest = remaining.copy()
            rest.remove(single)
            for pairs in pf.pair_words(tuple(rest)):
                result.add((pairs, single, triple))
    return sorted(result)


def domain_action(basis, operation):
    pairs, single, triple = basis
    result = Counter()
    odd = operation[0] in ('A', 'B')
    for changed, value in dr.apply({pairs: 1}, operation).items():
        result[changed, single, triple] += value
    preceding = sum(dr.transport.parity(letter) for trace in pairs for letter in trace)
    change = dr.letter_operation(single, operation)
    if change:
        letter, value = change
        result[pairs, letter, triple] += value * (-1) ** (preceding if odd else 0)
    preceding += dr.transport.parity(single)
    for i, letter in enumerate(triple):
        change = dr.letter_operation(letter, operation)
        if change:
            changed, value = change
            sign, changed = symmetric(triple[:i] + (changed,) + triple[i + 1:])
            if sign:
                result[pairs, single, changed] += value * sign * (-1) ** (preceding if odd else 0)
        preceding += dr.transport.parity(letter)
    return {key: value for key, value in result.items() if value}


def expanded_basis(basis):
    pairs, single, triple = basis
    parity = sum(dr.transport.parity(letter) for letter in triple) % 2
    placeholder = (99, 0, () if parity else (0,))
    relation = pf.pfaffian_relation(pairs + ((single, placeholder),))
    expanded = []
    for order in permutations(range(3)):
        sign = (-1) ** sum(order[i] > order[j] and dr.transport.parity(triple[order[i]])
                          and dr.transport.parity(triple[order[j]])
                          for i in range(3) for j in range(i + 1, 3))
        expanded.append((tuple(triple[i] for i in order), sign))
    result = Counter()
    for word, coefficient in relation:
        found = [(i, j) for i, trace in enumerate(word) for j, letter in enumerate(trace)
                 if letter == placeholder]
        assert len(found) == 1
        i, j = found[0]
        for triple_word, factor in expanded:
            trace = word[i][:j] + triple_word + word[i][j + 1:]
            sign, changed = dr.canonical_literal(word[:i] + (trace,) + word[i + 1:])
            if sign:
                result[changed] += coefficient * factor * sign
    return {word: value for word, value in result.items() if value}


def cartan_coefficient(row, rank, seed):
    rng = random.Random(seed)
    letters = sorted({letter for word in row for trace in word for letter in trace})
    diagonal = {letter: [rng.randrange(-3, 4) for _ in range(rank)] for letter in letters}
    result = 0
    for word, value in row.items():
        odd = [letter for trace in word for letter in trace if dr.transport.parity(letter)]
        assert len(odd) == 2 and len(set(odd)) == 2
        value *= -1 if odd[0] > odd[1] else 1
        for trace in word:
            if len(trace) % 2:
                value = 0
                break
            value *= 2 * sum(math.prod(diagonal[letter][i] for letter in trace) for i in range(rank))
        result += value
    return int(result)


def build(output):
    start = time.monotonic()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    letters = tuple(sorted(((1, 0, ()), (0, 1, ())) + ((0, 0, (0,)),) * 6
                           + ((0, 0, (1,)),) * 2 + ((0, 0, (2,)),) * 2))
    domain = make_domain(letters)
    operations = [('Etheta', 0, 1), ('Etheta', 1, 2), ('Ez', 0, 1)] + [
        ('A', i, direction) for i, direction in product(range(3), range(2))]
    columns = []
    for basis in domain:
        column = {}
        for i, operation in enumerate(operations):
            for key, value in domain_action(basis, operation).items():
                column[i, key] = value
        columns.append(column)
    equations = dr.independent_equations(columns)
    kernel, count = fmpz_mat(equations).nullspace()
    print(json.dumps({'stage': 'cubic_decorated_highest', 'domain': len(domain),
                      'equation_rank': len(equations), 'highest_count': count,
                      'seconds': time.monotonic() - start}), flush=True)
    rows, recipes, controls = [], [], []
    for column in range(count):
        recipe = [int(kernel[i, column]) for i in range(len(domain))]
        divisor = math.gcd(*recipe)
        recipe = [value // divisor for value in recipe]
        assert not dr.combine(columns, recipe)
        row = Counter()
        for basis, coefficient in zip(domain, recipe):
            if coefficient:
                for word, value in expanded_basis(basis).items():
                    row[word] += coefficient * value
        row = dr.integral({word: value for word, value in row.items() if value})
        if not row:
            continue
        assert all(dr.weight(word) == (1, 1, 6, 2, 2) for word in row)
        for operation in operations:
            assert not dr.apply(row, operation), (column, operation)
        assert not dr.native.q(row)
        values = [cartan_coefficient(row, 6, seed) for seed in (56311, 56321, 56331, 56341)]
        for seed in (56211, 56221):
            assert cartan_coefficient(row, 4, seed) == 0
        rows.append(row)
        recipes.append(recipe)
        controls.append(values)
        print(json.dumps({'stage': 'cubic_native_identity', 'column': column,
                          'terms': len(row), 'Cartan_rank6_coefficients': values,
                          'seconds': time.monotonic() - start}), flush=True)
    dr.native.save_json(output / 'polynomials.json.gz', {'weight': [1, 1, 6, 2, 2],
                       'rows': [dr.encode(row) for row in rows], 'recipes': recipes,
                       'domain': [{'four_pairs': dr.native.encoded(pairs),
                                   'single': list(single[:2]) + [list(single[2])],
                                   'triple': [list(letter[:2]) + [list(letter[2])] for letter in triple]}
                                  for pairs, single, triple in domain]})
    receipt = {'passed_exact_finite_identity_and_highest_checks': True,
               'native_weight': [1, 1, 6, 2, 2], 'length': 12, 'coordinate_degree': 12,
               'decorated_domain_dimension': len(domain), 'full_highest_dimension': count,
               'nonzero_identity_rows': len(rows), 'all_nine_raising_residuals_exactly_zero': True,
               'Q0_residuals_exactly_zero': True,
               'finite_identity_proof': 'Rank-eight Pfaffian with one input replaced by the full graded-symmetric cubic product of three native first jets; this cubic is a symplectic adjoint.',
               'Cartan_rank6_seeds': [56311, 56321, 56331, 56341],
               'Cartan_rank6_coefficients': controls,
               'code_sha256': dr.native.sha256(__file__), 'seconds': time.monotonic() - start}
    dr.native.save_json(output / 'receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    build(args.output)
