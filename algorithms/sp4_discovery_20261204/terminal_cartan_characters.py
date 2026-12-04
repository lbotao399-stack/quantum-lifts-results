#!/usr/bin/env python3
"""Independent complete degree-12 terminal Cartan multiplicities.

After ordinary polarization, signed-permutation Cartan invariants are indexed
by set partitions into even blocks. Rank four allows at most four blocks.
The native global parity shift transposes the S_12 diagram. This program
computes every even-block orbit module by power-sum plethysm and computes
its Schur multiplicity by an independent Murnaghan--Nakayama recursion.
No native finite-colour character or cohomology constructor is imported.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path


@lru_cache(None)
def partitions(total, maximum=None):
    if total == 0:
        return ((),)
    maximum = total if maximum is None else min(maximum, total)
    return tuple((first,) + rest for first in range(maximum, 0, -1)
                 for rest in partitions(total - first, first))


def centralizer(partition):
    answer = 1
    for size, count in Counter(partition).items():
        answer *= size ** count * math.factorial(count)
    return answer


def multiply(left, right):
    result = {}
    for first, x in left.items():
        for second, y in right.items():
            key = tuple(sorted(first + second, reverse=True))
            result[key] = result.get(key, Fraction(0)) + x * y
    return {key: value for key, value in result.items() if value}


@lru_cache(None)
def complete(size):
    return {partition: Fraction(1, centralizer(partition))
            for partition in partitions(size)}


@lru_cache(None)
def symmetric_power_of_symmetric_power(count, size):
    result = {}
    for outer in partitions(count):
        term = {(): Fraction(1, centralizer(outer))}
        for cycle in outer:
            inner = {tuple(cycle * part for part in partition): coefficient
                     for partition, coefficient in complete(size).items()}
            term = multiply(term, inner)
        for key, value in term.items():
            result[key] = result.get(key, Fraction(0)) + value
    return result


@lru_cache(None)
def rim_hook_removals(diagram, size):
    answer = []
    for smaller in partitions(sum(diagram) - size):
        if len(smaller) > len(diagram) or any(
                value > diagram[index] for index, value in enumerate(smaller)):
            continue
        removed = {(i, j) for i, length in enumerate(diagram)
                   for j in range(smaller[i] if i < len(smaller) else 0, length)}
        if not removed:
            continue
        seen, pending = set(), [next(iter(removed))]
        while pending:
            cell = pending.pop()
            if cell in seen:
                continue
            seen.add(cell)
            i, j = cell
            pending.extend(other for other in
                           ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1))
                           if other in removed and other not in seen)
        if seen != removed:
            continue
        if any({(i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)} <= removed
               for i, j in removed):
            continue
        answer.append((smaller, (-1) ** (len({i for i, _ in removed}) - 1)))
    return tuple(answer)


@lru_cache(None)
def character(diagram, cycles):
    if not cycles:
        return int(not diagram)
    assert sum(diagram) == sum(cycles)
    return sum(sign * character(smaller, cycles[1:])
               for smaller, sign in rim_hook_removals(diagram, cycles[0]))


def transpose(diagram):
    return tuple(sum(length >= column for length in diagram)
                 for column in range(1, max(diagram) + 1))


def hook_dimension(diagram):
    columns = transpose(diagram)
    hooks = math.prod(length - j + columns[j] - i - 1
                      for i, length in enumerate(diagram) for j in range(length))
    return math.factorial(sum(diagram)) // hooks


def orbit_character(blocks):
    result = {(): Fraction(1)}
    for size, count in Counter(blocks).items():
        result = multiply(result, symmetric_power_of_symmetric_power(count, size))
    total = sum(blocks)
    dimension = math.factorial(total)
    for size, count in Counter(blocks).items():
        dimension //= math.factorial(size) ** count * math.factorial(count)
    assert result[(1,) * total] * math.factorial(total) == dimension
    return result, dimension


def compute():
    diagrams = {'a': (4, 3, 1, 1, 1, 1, 1), 'b': (4, 4, 1, 1, 1, 1)}
    table = []
    for half_blocks in partitions(6):
        blocks = tuple(2 * part for part in half_blocks)
        expansion, dimension = orbit_character(blocks)
        multiplicities = {}
        for name, native_diagram in diagrams.items():
            ordinary_diagram = transpose(native_diagram)
            value = sum(coefficient * character(ordinary_diagram, cycles)
                        for cycles, coefficient in expansion.items())
            assert value.denominator == 1 and value >= 0
            multiplicities[name] = value.numerator
        table.append({'trace_lengths': blocks, 'block_count': len(blocks),
                      'multilinear_orbit_dimension': dimension,
                      'multiplicities': multiplicities})
    result = {'passed': True, 'coordinate_degree': 12, 'finite_rank': 4,
              'complete_even_block_types': len(table), 'all_block_types': table,
              'method': 'Power-sum plethysm for the complete set-partition permutation modules; independent border-strip character recursion; native parity transposes the ordinary diagram.',
              'inputs_are_character_formulas_only': True, 'predecessors': {}}
    for name, native_diagram in diagrams.items():
        ordinary_diagram = transpose(native_diagram)
        values = {cycles: character(ordinary_diagram, cycles) for cycles in partitions(12)}
        dimension = hook_dimension(ordinary_diagram)
        assert values[(1,) * 12] == dimension
        assert sum(Fraction(value * value, centralizer(cycles))
                   for cycles, value in values.items()) == 1
        stable = sum(row['multiplicities'][name] for row in table)
        finite = sum(row['multiplicities'][name] for row in table if row['block_count'] <= 4)
        kernel = sum(row['multiplicities'][name] for row in table if row['block_count'] > 4)
        assert stable - finite == kernel
        result['predecessors'][name] = {
            'native_coordinate_diagram': native_diagram,
            'ordinary_polarized_diagram': ordinary_diagram,
            'Specht_dimension': dimension, 'character_norm': '1',
            'stable_terminal_cohomology_multiplicity': stable,
            'Sp4_Cartan_multiplicity': finite,
            'stable_to_Sp4_terminal_kernel_multiplicity': kernel,
            'full_character_table': [[list(cycles), values[cycles]] for cycles in partitions(12)]}
    assert result['predecessors']['a']['stable_to_Sp4_terminal_kernel_multiplicity'] == 1
    assert result['predecessors']['b']['stable_to_Sp4_terminal_kernel_multiplicity'] == 3
    result['interpretation_hypotheses'] = [
        'Terminal native cohomology is the invariant supercommuting first-jet ring.',
        'Symplectic terminal Cartan restriction is an isomorphism, including the multilinear parity transfer.',
        'At stable rank at least six, degree-twelve traces have no Cartan relation because distinct-slot orbit sums form a triangular basis.',
        'Exactness of the polynomial covariant category permits extraction of each whole GL(2|3) multiplicity from the long exact sequence.'
    ]
    result['code_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    assert __debug__
    result = compute()
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'passed': result['passed'], 'complete_even_block_types': result['complete_even_block_types'],
                      'multiplicities': {name: {key: value for key, value in record.items()
                                               if key != 'full_character_table'}
                                         for name, record in result['predecessors'].items()}}, indent=2))
