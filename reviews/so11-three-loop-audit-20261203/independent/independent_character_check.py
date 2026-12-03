#!/usr/bin/env python3
"""SO(11) relation dimensions using explicit Young-diagram rim strips.

No upstream imports. The upstream code uses beta-set bead moves; here every
skew diagram is enumerated as actual cells, tested for connectedness and for
absence of a 2-by-2 square, and assigned its row-height sign.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import json
import time


@lru_cache(None)
def partitions(n, maximum=None):
    if not n:
        return ((),)
    if maximum is None:
        maximum = n
    return tuple((first,) + tail
                 for first in range(min(maximum, n), 0, -1)
                 for tail in partitions(n - first, first))


def centralizer(cycles):
    return prod(k ** m * factorial(m) for k, m in Counter(cycles).items())


def transpose(shape):
    return tuple(sum(row >= col for row in shape) for col in range(1, max(shape, default=0) + 1))


@lru_cache(None)
def dimension(shape):
    hooks = []
    for row, width in enumerate(shape):
        for col in range(width):
            hooks.append(width - col + sum(other > col for other in shape[row + 1:]))
    return factorial(sum(shape)) // prod(hooks)


@lru_cache(None)
def rim_strips(shape, length):
    wanted = sum(shape) - length
    result = []

    def visit(row, previous, remaining, inner):
        if row == len(shape):
            if remaining:
                return
            cells = {(i, j) for i, width in enumerate(shape)
                     for j in range(inner[i], width)}
            if len(cells) != length or not cells:
                return
            if any({(i + 1, j), (i, j + 1), (i + 1, j + 1)} <= cells for i, j in cells):
                return
            found = {next(iter(cells))}
            todo = list(found)
            while todo:
                i, j = todo.pop()
                for neighbour in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                    if neighbour in cells and neighbour not in found:
                        found.add(neighbour)
                        todo.append(neighbour)
            if found == cells:
                smaller = tuple(x for x in inner if x)
                sign = (-1) ** (len({i for i, _ in cells}) - 1)
                result.append((smaller, sign))
            return
        for width in range(min(shape[row], previous, remaining), -1, -1):
            rest = remaining - width
            if rest > sum(min(other, width) for other in shape[row + 1:]):
                continue
            visit(row + 1, width, rest, inner + (width,))

    if wanted >= 0:
        visit(0, shape[0] if shape else 0, wanted, ())
    return tuple(result)


@lru_cache(None)
def character(shape, cycles):
    assert sum(shape) == sum(cycles)
    if not cycles:
        return 1
    if cycles[0] == 1:
        return dimension(shape)
    return sum(sign * character(smaller, cycles[1:])
               for smaller, sign in rim_strips(shape, cycles[0]))


@lru_cache(None)
def missing_vector(cycles, colours):
    degree = sum(cycles) // 2
    shapes = [transpose(tuple(2 * x for x in shape))
              for shape in partitions(degree) if len(shape) > colours]
    return (-1) ** (sum(cycles) - len(cycles)) * sum(character(shape, cycles) for shape in shapes)


@lru_cache(None)
def missing_adjoint(cycles, colours):
    # Project every vector pair onto its antisymmetric square. A crossed
    # length-k adjoint cycle gives one vector cycle of length2k; an uncrossed
    # cycle gives two length-k cycles. The 2^(-#cycles) is the projector.
    types = sorted(Counter(cycles).items())
    answer = 0
    for crossed in product(*(range(number + 1) for _, number in types)):
        vector = []
        coefficient = 1
        for (length, number), count in zip(types, crossed):
            vector += [2 * length] * count + [length] * (2 * (number - count))
            coefficient *= (-1) ** count * comb(number, count)
        answer += coefficient * missing_vector(tuple(sorted(vector, reverse=True)), colours)
    result = Fraction(answer, 2 ** len(cycles))
    assert result.denominator == 1
    return int(result)


def relation_dimension(grade, power=6, colours=11):
    ghosts = power - grade
    scalar_terms = []
    if grade == 2:
        for cycles in partitions(6):
            scalar_terms.append((cycles, Fraction(character((2, 2, 2), cycles), centralizer(cycles))))
    else:
        for triple in product(partitions(grade), repeat=3):
            cycles = tuple(sorted(sum(triple, ()), reverse=True))
            scalar_terms.append((cycles, Fraction(1, prod(map(centralizer, triple)))))
    result = Fraction()
    summands = 0
    for plus, minus in product(partitions(ghosts), repeat=2):
        odd = Fraction((-1) ** (len(plus) + len(minus)), centralizer(plus) * centralizer(minus))
        for scalar, multiplicity in scalar_terms:
            if multiplicity:
                cycles = tuple(sorted(plus + minus + scalar, reverse=True))
                result += odd * multiplicity * missing_adjoint(cycles, colours)
                summands += 1
    assert result.denominator == 1
    return int(result), summands


def main():
    start = time.monotonic()
    # Independently check character orthogonality for every partition through8.
    controls = 0
    for n in range(1, 9):
        for shape in partitions(n):
            norm = sum(Fraction(character(shape, cycles) ** 2, centralizer(cycles)) for cycles in partitions(n))
            assert norm == 1
            controls += 1
    results = {}
    for grade, expected in ((0, 0), (1, 0), (2, 29)):
        value, count = relation_dimension(grade)
        assert value == expected
        results[str(grade)] = {'multiplicity': value, 'weighted_cycle_summands': count}
        print('grade', grade, 'full multiplicity', value, 'summands', count, flush=True)
    receipt = {'passed': True, 'group': 'SO(11)', 'target_power': 6,
               'independent_algorithm': 'Actual-cell skew-diagram enumeration, connected rim strips, no upstream imports',
               'character_norm_controls_through_degree8': controls,
               'results': results, 'seconds': time.monotonic() - start,
               'character_cache_entries': character.cache_info().currsize}
    output = Path(__file__).resolve().with_suffix('.json')
    output.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
