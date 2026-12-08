"""Exact Gram-product differentiation and native terminal identity checks."""
from itertools import permutations

import numpy as np


def determinant(matrix, prime):
    size = len(matrix)
    answer = 0
    for order in permutations(range(size)):
        sign = (-1) ** sum(order[i] > order[j] for i in range(size) for j in range(i + 1, size))
        term = sign
        for i, j in enumerate(order):
            term = term * int(matrix[i][j]) % prime
        answer = (answer + term) % prime
    return answer


def gram_product(native):
    """Differentiate the original coefficient-one Tr26 Gram determinant product."""
    prime = native.prime
    first = native.first.astype(np.int64)
    gram = np.einsum("aij,bji->ab", first, first, optimize=False) % prime
    traces = np.einsum("aij,bji->ba", native.generators, first, optimize=False) % prime
    values, gradients = [], []
    for size in (3, 4):
        matrix = gram[:size, :size]
        value = determinant(matrix, prime)
        cofactors = np.zeros((size, size), dtype=np.int64)
        for i in range(size):
            for j in range(size):
                minor = [[int(matrix[a, b]) for b in range(size) if b != j]
                         for a in range(size) if a != i]
                cofactors[i, j] = (-1) ** (i + j) * determinant(minor, prime) % prime
        gradient = np.zeros((4, 52), dtype=np.int64)
        gradient[:size] = ((cofactors + cofactors.T) @ traces[:size]) % prime
        values.append(value)
        gradients.append(gradient)
    return (values[1] * gradients[0] + values[0] * gradients[1]) % prime, values[0] * values[1] % prime


def gram_dual_coordinate(native, coordinate):
    """Independent literal permutation expansion with one ordinary dual number."""
    prime = native.prime
    index, colour = divmod(coordinate, 52)
    first = native.first.astype(np.int64)
    generator = native.generators[colour]
    entries = [[(int(np.sum(first[i] * first[j].T)) % prime,
                 (int(np.sum(generator * first[j].T)) * (i == index)
                  + int(np.sum(first[i] * generator.T)) * (j == index)) % prime)
                for j in range(4)] for i in range(4)]
    determinants = []
    for size in (3, 4):
        total = [0, 0]
        for order in permutations(range(size)):
            sign = (-1) ** sum(order[i] > order[j] for i in range(size) for j in range(i + 1, size))
            value, derivative = sign, 0
            for i, j in enumerate(order):
                scalar, perturbation = entries[i][j]
                value, derivative = value * scalar % prime, (derivative * scalar + value * perturbation) % prime
            total[0] = (total[0] + value) % prime
            total[1] = (total[1] + derivative) % prime
        determinants.append(total)
    return (determinants[0][0] * determinants[1][1] + determinants[0][1] * determinants[1][0]) % prime


def check_terminal(gradient, source, coefficients, prime, gauge=None):
    if gradient.shape != (4, 52) or np.any(gradient < 0) or np.any(gradient >= prime):
        raise ArithmeticError("the complete terminal derivative vector has invalid residues")
    contractions = gradient @ np.asarray(coefficients[:4], dtype=np.int64).T % prime
    for i, weight in enumerate((4, 4, 4, 2)):
        if int(contractions[i, i]) != weight * source % prime:
            raise ArithmeticError("terminal weight identity failed")
    for j in range(4):
        for i in range(4):
            if i != j and (j == 3 or i < 3) and int(contractions[j, i]):
                raise ArithmeticError("terminal highest-weight identity failed")
    if int(np.trace(contractions) % prime) != 14 * source % prime:
        raise ArithmeticError("terminal Euler identity failed")
    if gauge is not None and np.any(np.asarray(gauge, dtype=np.int64) @ gradient.reshape(208) % prime):
        raise ArithmeticError("terminal full native gauge identity failed")
