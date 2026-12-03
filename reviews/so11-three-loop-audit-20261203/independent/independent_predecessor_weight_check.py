#!/usr/bin/env python3
"""Independently count length13 relations by raw weights and Weyl alternation.

Unlike the Schur-shape calculation in the theory audit, enumerate all12
second jets and project the scalar-flavour weights by the six-term GL3
Weyl denominator. Imports only this audit's independent rim-strip code.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import json

from independent_character_check import partitions, centralizer, missing_adjoint


@lru_cache(None)
def ordinary_weight(plus, minus, scalars):
    if min((plus, minus) + scalars) < 0:
        return Fraction()
    answer = Fraction()
    for cycles in product(partitions(plus), partitions(minus), *(partitions(n) for n in scalars)):
        sign = (-1) ** (plus + minus - len(cycles[0]) - len(cycles[1]))
        permutation_cycles = tuple(sorted((1,) + sum(cycles, ()), reverse=True))
        answer += Fraction(sign * missing_adjoint(permutation_cycles, 11),
                           prod_centralizers(cycles))
    return answer


def prod_centralizers(cycles):
    result = 1
    for component in cycles:
        result *= centralizer(component)
    return result


def jets():
    rows = []
    for i, j in combinations(range(3), 2):
        theta = tuple(int(k in (i, j)) for k in range(3))
        rows.append(('beta', 0, 0, theta))
    for spin in (0, 1):
        for i in range(3):
            rows.append(('derivative_scalar_plus' if spin == 0 else 'derivative_scalar_minus',
                         int(spin == 0), int(spin == 1), tuple(int(k == i) for k in range(3))))
    rows += [('ghost_plus_plus', 2, 0, (0, 0, 0)),
             ('ghost_plus_minus', 1, 1, (0, 0, 0)),
             ('ghost_minus_minus', 0, 2, (0, 0, 0))]
    assert len(rows) == 12
    return rows


def dimension(plus, minus):
    total = {}
    for perm in permutations((2, 1, 0)):
        # Sign relative to the descending identity (2,1,0).
        sign = (-1) ** sum(perm[i] < perm[j] for i in range(3) for j in range(i + 1, 3))
        required = tuple(2 + rho - moved for rho, moved in zip((2, 1, 0), perm))
        for kind, a, b, theta in jets():
            remaining = tuple(x - y for x, y in zip(required, theta))
            total[kind] = total.get(kind, Fraction()) + sign * ordinary_weight(plus - a, minus - b, remaining)
    assert all(value.denominator == 1 for value in total.values())
    result = {key: int(value) for key, value in total.items()}
    result['total'] = sum(result.values())
    return result


def main():
    balanced, next_weight = dimension(4, 4), dimension(5, 3)
    assert balanced['total'] == 50
    assert next_weight['total'] == 35
    result = {'passed': True,
              'method': 'All12 second jets; raw symmetric/exterior weight counts; independent six-term GL3 Weyl alternation',
              'balanced_4_4': balanced,
              'adjacent_5_3': next_weight,
              'dotted_singlet': balanced['total'] - next_weight['total']}
    assert result['dotted_singlet'] == 15
    out = Path(__file__).resolve().with_suffix('.json')
    out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
