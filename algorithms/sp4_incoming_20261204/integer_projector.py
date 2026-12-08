#!/usr/bin/env python3
"""The existing compact highest projector, accumulated with integers.

At a single root, D_k=k! product_{j=0}^{k-1}(weight+shift+j).
R_k=D_k sum_{j=0}^k (-1)^j F^j E^j(row)/D_j satisfies the integer recurrence
R_k=k(weight+shift+k-1) R_{k-1}+(-1)^k F^k E^k(row).
No intermediate R_k is rescaled. Primitive normalization is applied only after
a complete root projector. The final primitive polynomial is unchanged.
"""
from collections import Counter
from functools import lru_cache
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
from sp3_verify import canonical_literal
sys.path.insert(0, str(ROOT / 'algorithms/primitive_search_continuation_20261204'))
from project_parent_highest_weight import letter_action
sys.path.insert(0, str(ROOT / 'algorithms/symplectic_relations_20261204'))
from pfaffian import dotted


def primitive(row):
    row = {word: int(value) for word, value in row.items() if value}
    if not row:
        return {}
    divisor = math.gcd(*row.values())
    if row[min(row)] < 0:
        divisor = -divisor
    return {word: value // divisor for word, value in row.items()}


@lru_cache(maxsize=30000)
def flavour_word(word, i, j):
    out = Counter()
    for ti, trace in enumerate(word):
        for position, letter in enumerate(trace):
            change = letter_action(letter, i, j)
            if change is None:
                continue
            target_letter, factor = change
            target = word[:ti] + (trace[:position] + (target_letter,) + trace[position + 1:],) + word[ti + 1:]
            sign, target = canonical_literal(target)
            if sign:
                out[target] += factor * sign
    return tuple((word, value) for word, value in out.items() if value)


def flavour(row, i, j):
    out = Counter()
    for word, coefficient in row.items():
        for target, factor in flavour_word(word, i, j):
            out[target] += coefficient * factor
    return {word: value for word, value in out.items() if value}


def root_project(row, raise_action, lower_action, weight, shift):
    result, raised, order = Counter(row), row, 0
    while raised:
        raised = raise_action(raised)
        if not raised:
            break
        order += 1
        lowered = raised
        for _ in range(order):
            lowered = lower_action(lowered)
        factor = order * (weight + shift + order - 1)
        assert factor > 0
        result = Counter({word: coefficient * factor for word, coefficient in result.items()})
        sign = -1 if order % 2 else 1
        for word, coefficient in lowered.items():
            result[word] += sign * coefficient
    return primitive(result)


def highest(row, weight):
    a, b, u, v, w = weight
    assert a >= b and u >= v >= w
    if b:
        row = root_project(row, lambda r: dotted(r, True, canonical_literal),
                           lambda r: dotted(r, False, canonical_literal), a - b, 2)
    for i, j, shift in ((1, 2, 2), (0, 2, 3), (0, 1, 2)):
        if row:
            row = root_project(row, lambda r: flavour(r, i, j), lambda r: flavour(r, j, i),
                               weight[2 + i] - weight[2 + j], shift)
    assert not flavour(row, 0, 1) and not flavour(row, 1, 2)
    assert not dotted(row, True, canonical_literal)
    return primitive(row)
