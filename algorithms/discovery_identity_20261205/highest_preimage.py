"""The existing compact highest projector, preserving the primitive's scale.

The root order and denominators are those already used in
primitive_search_continuation_20261204/general_highest_projector.py.
Unlike its identity-generator output, this function does not divide the
result by a common coefficient: Q0 of the primitive stays the exact target.
"""
from collections import Counter
from fractions import Fraction


def even_action(row, native, flavour=None, dotted_up=None):
    answer = Counter()
    for word, coefficient in row.items():
        for trace_index, trace in enumerate(word):
            for position, (a, b, theta) in enumerate(trace):
                if flavour is not None:
                    i, j = flavour
                    if j not in theta or i in theta:
                        continue
                    factor = (-1) ** (theta.index(j) + sum(t < i for t in theta if t != j))
                    letter = (a, b, tuple(sorted(i if t == j else t for t in theta)))
                elif dotted_up:
                    if not b:
                        continue
                    factor, letter = a + 1, (a + 1, b - 1, theta)
                else:
                    if not a:
                        continue
                    factor, letter = b + 1, (a - 1, b + 1, theta)
                changed = word[:trace_index] + (trace[:position] + (letter,) + trace[position + 1:],) + word[trace_index + 1:]
                sign, changed = native.canonical(changed)
                if sign:
                    answer[changed] += coefficient * factor * sign
    return {word: value for word, value in answer.items() if value}


def root_project(row, raising, lowering, weight, shift):
    result, raised, factor, order = Counter(row), row, Fraction(1), 0
    while raised:
        order += 1
        raised = raising(raised)
        if not raised:
            break
        factor = -factor / (order * (weight + shift + order - 1))
        lowered = raised
        for _ in range(order):
            lowered = lowering(lowered)
        for word, value in lowered.items():
            result[word] += factor * value
    return {word: value for word, value in result.items() if value}


def highest(row, weight, native):
    a, b, u, v, w = weight
    if not (a >= b >= 0 and u >= v >= w >= 0):
        raise ValueError('The existing compact projector requires dominant native weight')
    if b:
        row = root_project(row, lambda r: even_action(r, native, dotted_up=True),
                           lambda r: even_action(r, native, dotted_up=False), a - b, 2)
    for i, j, shift in ((1, 2, 2), (0, 2, 3), (0, 1, 2)):
        row = root_project(row, lambda r: even_action(r, native, flavour=(i, j)),
                           lambda r: even_action(r, native, flavour=(j, i)),
                           weight[2 + i] - weight[2 + j], shift)
    for operator in (1, 2, 3):
        raised = Counter()
        for word, coefficient in row.items():
            for target, factor in native.raising(word, operator).items():
                raised[target] += coefficient * factor
        if any(raised.values()):
            raise AssertionError('Compact projector failed a full native raising equation')
    return row


def primitive(row, target, weight, native):
    if highest(target, weight, native) != target:
        raise ValueError('The target relation must already be exactly highest weight')
    if native.q(row) != target:
        raise ValueError('The supplied row is not an exact primitive of this target')
    answer = highest(row, weight, native)
    if native.q(answer) != target:
        raise AssertionError('Projected primitive failed literal Q0 equality')
    return answer
