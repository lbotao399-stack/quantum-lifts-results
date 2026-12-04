#!/usr/bin/env python3
"""A complete native stable detector for the other translation predecessor.

The five pair factors entering the rank-eight Pfaffian are distinguished
from the sixth pair.  This retains the (4,3,1^5) summand that disappears
under complete symmetrization of all six pair factors.
"""
from collections import Counter
from itertools import product
import argparse
import json
import math
from pathlib import Path
import time

import descendant_relations as dr
import minimal_relation_witness as pf
from flint import fmpz_mat


def domain_action(basis, operation):
    left, right = basis
    result = Counter()
    for word, value in dr.apply({left: 1}, operation).items():
        result[word, right] += value
    odd = operation[0] in ('A', 'B', 'contract_theta')
    parity = sum(dr.transport.parity(letter) for trace in left for letter in trace)
    sign = (-1) ** (parity if odd else 0)
    for word, value in dr.apply({(right,): 1}, operation).items():
        assert len(word) == 1
        result[left, word[0]] += sign * value
    return {key: value for key, value in result.items() if value}


def cartan_coefficient(row, rank, seed):
    """Literal Cartan matrices, with the single odd letter carrying xi."""
    import random
    rng = random.Random(seed)
    letters = sorted({letter for word in row for trace in word for letter in trace})
    diagonal = {letter: [rng.randrange(-3, 4) for _ in range(rank)] for letter in letters}
    total = 0
    for word, value in row.items():
        assert sum(dr.transport.parity(letter) for trace in word for letter in trace) == 1
        for trace in word:
            factor = sum(math.prod(diagonal[letter][i] for letter in trace) for i in range(rank))
            factor *= 1 + (-1) ** len(trace)
            value *= factor
        total += value
    return int(total)


def build(output):
    start = time.monotonic()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    letters = tuple(sorted(((1, 0, ()),) + ((0, 0, (0,)),) * 7
                           + ((0, 0, (1,)),) * 2 + ((0, 0, (2,)),) * 2))
    domain = set()
    for first in range(len(letters)):
        for second in range(first + 1, len(letters)):
            right_sign, right_word = dr.canonical_literal(((letters[first], letters[second]),))
            if not right_sign:
                continue
            remaining = letters[:first] + letters[first + 1:second] + letters[second + 1:]
            for left in pf.pair_words(remaining):
                domain.add((left, right_word[0]))
    domain = sorted(domain)
    operators = [('Etheta', 0, 1), ('Etheta', 1, 2), ('Ez', 0, 1)] + [
        ('A', i, direction) for i, direction in product(range(3), range(2))]
    columns = []
    for basis in domain:
        column = {}
        for index, operation in enumerate(operators):
            for key, value in domain_action(basis, operation).items():
                column[index, key] = value
        columns.append(column)
    equations = dr.independent_equations(columns)
    kernel, count = fmpz_mat(equations).nullspace()
    assert count == 1
    recipe = [int(kernel[i, 0]) for i in range(len(domain))]
    divisor = math.gcd(*recipe)
    recipe = [value // divisor for value in recipe]
    assert not dr.combine(columns, recipe)
    result = Counter()
    for (left, right), coefficient in zip(domain, recipe):
        if not coefficient:
            continue
        for word, value in pf.pfaffian_relation(left):
            sign, canonical = dr.canonical_literal(word + (right,))
            if sign:
                result[canonical] += coefficient * value * sign
    result = {word: value for word, value in result.items() if value}
    assert result and not any(len(word) == 6 for word in result)
    for operation in operators:
        assert not dr.apply(result, operation)
    assert not dr.native.q(result)
    controls = []
    for rank, seed in ((4, 12431), (4, 12441), (4, 12451), (6, 12461)):
        value = cartan_coefficient(result, rank, seed)
        assert (value == 0) if rank == 4 else (value != 0)
        controls.append({'rank': rank, 'seed': seed, 'exact_Cartan_exterior_coefficient': value})
    data = {'polynomial': dr.encode(result), 'input_domain': [
        {'five_pairs': dr.native.encoded(left), 'distinguished_pair': dr.native.encoded((right,)), 'coefficient': coefficient}
        for (left, right), coefficient in zip(domain, recipe) if coefficient]}
    dr.native.save_json(output / 'polynomial.json.gz', data)
    receipt = {'passed': True, 'group': 'Sp4', 'native_weight': [1, 0, 7, 2, 2],
               'length': 12, 'coordinate_degree': 12, 'GL_shape': [4, 3, 1, 1, 1, 1, 1],
               'input_domain_dimension': len(domain), 'highest_equation_rank': len(equations),
               'highest_dimension': count, 'all_nine_raising_equations_exact': True,
               'polynomial_terms': len(result),
               'trace_counts': dict(sorted(Counter(len(word) for word in result).items())),
               'exact_Q0_residual_terms': 0,
               'finite_identity_proof': 'Rank-eight Pfaffian on ten fundamental indices, multiplied by one genuine native pair trace.',
               'Cartan_controls': controls,
               'boundary_annihilation': 'All Q0 images vanish on arbitrary supercommuting Cartan matrices; the last coefficient is a stable separator.',
               'code_sha256': dr.native.sha256(__file__), 'seconds': time.monotonic() - start}
    dr.native.save_json(output / 'receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    build(args.output)
