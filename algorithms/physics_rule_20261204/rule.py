#!/usr/bin/env python3
"""Exact predictions for the native scalar flavour-singlet cohomology.

This is the hypothesis/prediction implementation.  Independent native target
verification must not import this module.  No target answer is an input.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import factorial


@cache
def partitions(total, maximum=None):
    if total == 0:
        return ((),)
    if maximum is None:
        maximum = total
    return tuple((head,) + tail
                 for head in range(min(total, maximum), 0, -1)
                 for tail in partitions(total - head, head))


def class_centralizer(cycles):
    out = 1
    for length, count in Counter(cycles).items():
        out *= length ** count * factorial(count)
    return out


def complete_characters(cycles, through):
    """Coefficients of (1-t)/product(1-t**cycle_length)."""
    values = [0] * (through + 1)
    values[0] = 1
    for length in cycles:
        for degree in range(length, through + 1):
            values[degree] += values[degree - length]
    return [values[n] - (values[n - 1] if n else 0)
            for n in range(through + 1)]


def sign(order):
    return (-1) ** sum(order[i] > order[j]
                       for i in range(len(order))
                       for j in range(i + 1, len(order)))


def schur_character(cycles, equal_flavour_charge):
    m = equal_flavour_charge
    h = complete_characters(cycles, m + 2)
    def at(n):
        return h[n] if n >= 0 else 0
    total = 0
    for order in permutations(range(3)):
        term = sign(order)
        for row, column in enumerate(order):
            term *= at(m - row + column)
        total += term
    return total


def cycle_index_prediction(colours, equal_flavour_charge):
    if colours not in (4, 5, 6) or equal_flavour_charge < 0:
        raise ValueError('Declared domain: SU(4), SU(5), SU(6), m >= 0')
    total = sum((Fraction(schur_character(c, equal_flavour_charge),
                          class_centralizer(c))
                 for c in partitions(colours)), Fraction())
    if total.denominator != 1 or total < 0:
        raise ArithmeticError('The character average is not a multiplicity')
    return int(total)


def invariant_partition_coefficient(degree):
    """Coefficient of 1/((1-t^2)(1-t^3)(1-t^4)(1-t^5))."""
    if degree < 0:
        return 0
    coefficients = [0] * (degree + 1)
    coefficients[0] = 1
    for weight in (2, 3, 4, 5):
        for n in range(weight, degree + 1):
            coefficients[n] += coefficients[n - weight]
    return coefficients[degree]


def prediction(colours, equal_flavour_charge):
    if equal_flavour_charge < 1 or colours not in (4, 5, 6):
        raise ValueError('Declared physical domain: N=4,5,6 and m>=1')
    if colours == 4:
        return int(equal_flavour_charge % 2 == 0)
    if colours == 5:
        degree = equal_flavour_charge
        if degree % 2:
            degree -= 10
        return invariant_partition_coefficient(degree)
    return cycle_index_prediction(colours, equal_flavour_charge)


def sector(colours, equal_flavour_charge):
    return {
        'group': f'SU({colours})',
        'gauge_algebra_rank': colours - 1,
        'theta': [equal_flavour_charge] * 3,
        'n_plus': 0,
        'n_minus': 0,
        'Y': 3 * equal_flavour_charge,
        'j': 6 * equal_flavour_charge,
        'flavour_representation': 'SU(3) singlet',
        'predicted_complete_classical_multiplicity':
            prediction(colours, equal_flavour_charge),
        'predicted_complete_formal_survivor_multiplicity':
            prediction(colours, equal_flavour_charge),
    }


if __name__ == '__main__':
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group', type=int, choices=(4, 5, 6), required=True)
    parser.add_argument('--charge', type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(sector(args.group, args.charge), indent=2))
