"""Independent Python-integer exterior matrix oracle for bounded trace review.

This module intentionally imports neither the production trace backend nor the
historical evaluator.  Matrices are nested Python lists, products use Python
integers, and exterior signs are recomputed from ordered generator subsets.
"""
from __future__ import annotations

from itertools import combinations
from math import factorial


def ordered_masks(generator_count, degree):
    return [sum(1 << index for index in subset)
            for subset in combinations(range(generator_count), degree)]


def exterior_sign(left_mask, right_mask):
    if left_mask & right_mask:
        return 0
    left = [i for i in range(left_mask.bit_length()) if left_mask & (1 << i)]
    right = [i for i in range(right_mask.bit_length()) if right_mask & (1 << i)]
    return -1 if sum(i > j for i in left for j in right) % 2 else 1


def integer_matrix_product(left, right):
    size = len(left)
    return [[sum(int(left[i][j]) * int(right[j][k]) for j in range(size))
             for k in range(size)] for i in range(size)]


def exterior_matrix_product(left, right, size):
    result = {}
    for a, first in left.items():
        for b, second in right.items():
            sign = exterior_sign(a, b)
            if not sign:
                continue
            values = integer_matrix_product(first, second)
            target = result.setdefault(a | b, [[0] * size for _ in range(size)])
            for i in range(size):
                for j in range(size):
                    target[i][j] += sign * values[i][j]
    return result


def exterior_scalar_product(left, right):
    result = {}
    for a, first in left.items():
        for b, second in right.items():
            sign = exterior_sign(a, b)
            if sign:
                result[a | b] = result.get(a | b, 0) + sign * first * second
    return result


def evaluate_words(letters, parities, words, generator_count, degree):
    """Return exact integer rows, point-major then native subset order.

    ``letters[id][point][subset][row][column]`` contains Python integers.
    ``parities[id]`` must be zero or one. ``words`` is a sequence of tuples of
    trace tuples, each trace containing positive integer letter identifiers.
    """
    if generator_count < 0 or not 0 <= degree <= generator_count:
        raise ValueError("Invalid exterior degree")
    if set(letters) != set(parities) or not letters:
        raise ValueError("Mismatched letter inputs")
    if any(parity not in (0, 1) for parity in parities.values()):
        raise ValueError("Only degree-zero/one native letters are admitted")
    first = next(iter(letters.values()))
    points = len(first)
    size = len(first[0][0])
    if points <= 0 or size <= 0:
        raise ValueError("Empty integer frame")
    for identifier, data in letters.items():
        if identifier <= 0 or len(data) != points:
            raise ValueError("Invalid identifier or point count")
        required = len(ordered_masks(generator_count, parities[identifier]))
        for point in data:
            if len(point) != required:
                raise ValueError("Wrong homogeneous letter shape")
            for matrix in point:
                if len(matrix) != size or any(len(row) != size for row in matrix):
                    raise ValueError("Wrong matrix shape")
                if any(type(value) is not int for row in matrix for value in row):
                    raise ValueError("The independent oracle requires Python integers")
    columns = ordered_masks(generator_count, degree)
    output = []
    for word in words:
        if not word or any(len(trace) < 2 for trace in word):
            raise ValueError("Native words have traces of length at least two")
        if any(identifier not in letters for trace in word for identifier in trace):
            raise ValueError("Unknown letter")
        if sum(parities[identifier] for trace in word for identifier in trace) != degree:
            raise ValueError("Wrong word exterior degree")
        row = []
        for point in range(points):
            accumulated = {0: 1}
            for trace in word:
                product = None
                for identifier in trace:
                    polynomial = dict(zip(ordered_masks(generator_count, parities[identifier]),
                                          letters[identifier][point]))
                    product = polynomial if product is None else exterior_matrix_product(
                        product, polynomial, size)
                traced = {mask: sum(matrix[i][i] for i in range(size))
                          for mask, matrix in product.items()}
                accumulated = exterior_scalar_product(accumulated, traced)
            row.extend(accumulated.get(mask, 0) for mask in columns)
        output.append(row)
    return output


def universal_word_bound(words, parities, matrix_size, maximum_entry):
    """Bound every multiplication and partial signed accumulation separately."""
    if matrix_size <= 0 or maximum_entry < 0:
        raise ValueError("Invalid size or entry bound")
    answer = 0
    for word in words:
        length = sum(map(len, word))
        degree = sum(parities[identifier] for trace in word for identifier in trace)
        answer = max(answer, factorial(degree) *
                     (matrix_size * max(maximum_entry, 1)) ** length)
    return answer
