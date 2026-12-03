#!/usr/bin/env python3
"""Distinguish the manuscript's predecessor length13 from dual length14.

Uses the independently implemented actual-cell rim-strip character checker
in the sibling audit directory, not the archived research implementation.
"""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'independent'))
from independent_character_check import partitions, centralizer, character, missing_adjoint


def dimension(shape, plus, minus):
    total = Fraction()
    for x, y, z in product(partitions(plus), partitions(minus), partitions(sum(shape))):
        value = character(shape, z)
        if value:
            total += Fraction((-1) ** (plus + minus - len(x) - len(y)) * value,
                              centralizer(x) * centralizer(y) * centralizer(z)) * missing_adjoint(
                                  tuple(sorted((1,) + x + y + z, reverse=True)), 11)
    assert total.denominator == 1
    return int(total)


def main():
    rows = {}
    for plus, minus in ((4, 4), (5, 3)):
        row = {
            'beta': dimension((2, 1, 1), plus, minus),
            'derivative_scalar_plus': dimension((2, 2, 1), plus - 1, minus),
            'derivative_scalar_minus': dimension((2, 2, 1), plus, minus - 1),
            'ghost_plus_plus': dimension((2, 2, 2), plus - 2, minus),
            'ghost_plus_minus': dimension((2, 2, 2), plus - 1, minus - 1),
            'ghost_minus_minus': dimension((2, 2, 2), plus, minus - 2),
        }
        row['total'] = sum(row.values())
        rows[f'{plus},{minus}'] = row
    rows['dotted_singlet_multiplicity'] = rows['4,4']['total'] - rows['5,3']['total']
    assert rows['4,4']['total'] == 50
    assert rows['5,3']['total'] == 35
    assert rows['dotted_singlet_multiplicity'] == 15
    path = Path(__file__).with_name('predecessor_relation_dimensions.json')
    path.write_text(json.dumps(rows, indent=2) + '\n')
    print(json.dumps(rows, indent=2))


if __name__ == '__main__':
    main()
