"""Generic exact full-jet construction using pinned SO/Sp native conventions.

The only imported project data are source-code modules. All frame samples,
bases, finite identities and quotient data are constructed after disclosure.
"""
import hashlib
import json
import math
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
from pathlib import Path

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat
from scipy.sparse import csr_matrix

BASE_PRIME = 1000003


def initialize(code):
    runtime = code / "algorithms/su3_independent_prime_20261118/runtime/work"
    os.environ["N4_TRACE_RUNTIME"] = str(runtime / "sp3-native.nosync")
    sys.path[:0] = [str(code / "algorithms/dual_singlets_20261118"),
                   str(runtime / "sp3-native.nosync"),
                   str(runtime / "cluster-next-v2.nosync/work/so8-protected"),
                   str(runtime / "cluster-next-v2.nosync/work/so8-bmn/src")]
    import mixed_incoming as m
    from screen_gaugino_source_dimensions_v1 import content_patterns
    from sp_dimensions import multiplicity_parts
    return m, content_patterns, multiplicity_parts


def characters(weight, length, rank, content_patterns, multiplicity_parts):
    counts = Counter()
    for shift, spin_sign in ((0, 1), (1, -1)):
        for perm in permutations(range(3)):
            shifted = (weight[0] + shift, weight[1] - shift) + tuple(
                weight[2 + i] + perm[i] - i for i in range(3))
            sign = spin_sign * (-1) ** sum(a > b for i, a in enumerate(perm) for b in perm[i + 1:])
            for bosons, fermions, count in content_patterns(shifted, length):
                counts[sum(fermions)] += sign * count * multiplicity_parts(bosons, fermions, rank)
    assert all(value >= 0 for value in counts.values())
    return {degree: count for degree, count in sorted(counts.items()) if count}


def highest_weights(m, weight, length):
    rows = defaultdict(list)
    for block in m.words_by_shape(length, weight).values():
        for row in m.singlets(block):
            degree, = {m.nferm(word) for word in row}
            rows[degree].append(row)
    return dict(rows)


def integer_frame(m, rank, points, degree, alphabet, seed, prime):
    frame = m.Frame(rank, points, degree + 1, [degree], alphabet, seed=seed,
                    p=BASE_PRIME, group="Sp")
    eye = np.eye(rank, dtype=np.int64)
    zero = np.zeros_like(eye)
    symplectic = np.block([[zero, eye], [-eye, zero]])
    for letter, (odd, values) in frame.L.items():
        centred = np.where(values > BASE_PRIME // 2, values - BASE_PRIME, values)
        integer = np.sign(centred) * (np.abs(centred) % 3)
        assert np.max(np.abs(integer)) <= 2
        assert not np.any(integer.swapaxes(-1, -2) @ symplectic + symplectic @ integer)
        frame.L[letter] = odd, integer % prime
    frame.p = prime
    return frame


def coordinates(m, rows, degree, alphabet, samples, rank, library, prime):
    words = sorted({word for row in rows for word in row if m.nferm(word) == degree})
    width = sum(len(keep) for points, seed, keep in samples)
    if not words:
        return np.zeros((len(rows), width), dtype=np.int64)
    ids = {word: i for i, word in enumerate(words)}
    entries, indices, starts = [], [], [0]
    for row in rows:
        for word, coefficient in row.items():
            if word in ids:
                value = Fraction(coefficient)
                entries.append(value.numerator * pow(value.denominator, -1, prime) % prime)
                indices.append(ids[word])
        starts.append(len(entries))
    assert max(np.diff(starts), default=0) * (prime - 1) ** 2 < 2 ** 63
    sparse = csr_matrix((np.asarray(entries, np.int64), indices, starts), shape=(len(rows), len(words)))
    blocks = []
    for points, seed, keep in samples:
        frame = integer_frame(m, rank, points, degree, alphabet, seed, prime)
        block = np.zeros((len(rows), len(keep)), dtype=np.int64)
        for lo in range(0, len(words), 2048):
            hi = min(lo + 2048, len(words))
            values = m.values(words[lo:hi], frame, library)
            block = (block + sparse[:, lo:hi] @ values[:, keep]) % prime
        blocks.append(block)
    return np.column_stack(blocks)


def finite_frame(m, rows, dimension, degree, alphabet, rank, library, seed):
    points = math.ceil((dimension + 16) / (degree + 1))
    samples = [(min(8, points - i), seed + 6151 * i,
                list(range(min(8, points - i) * (degree + 1)))) for i in range(0, points, 8)]
    table = coordinates(m, rows, degree, alphabet, samples, rank, library, BASE_PRIME)
    for extra in range(32):
        field = nmod_mat(table.tolist(), BASE_PRIME)
        columns = m.pivotcols(field)
        assert len(columns) <= dimension
        if len(columns) == dimension:
            break
        sample = (8, seed + 6151 * (points + 8 * extra), list(range(8 * (degree + 1))))
        samples.append(sample)
        table = np.column_stack((table, coordinates(m, rows, degree, alphabet, [sample], rank, library, BASE_PRIME)))
    else:
        raise RuntimeError("Native invariants did not reach the independent character dimension.")
    rows_selected = m.pivotcols(nmod_mat(table[:, columns].T.tolist(), BASE_PRIME))
    determinant = int(nmod_mat(table[np.ix_(rows_selected, columns)].tolist(), BASE_PRIME).det())
    assert len(rows_selected) == dimension and determinant
    selected = set(columns)
    compact, offset = [], 0
    for points, point_seed, keep in samples:
        retained = [j for j in keep if offset + j in selected]
        if retained:
            compact.append((points, point_seed, retained))
        offset += len(keep)
    return table[:, columns], dict(character_dimension=dimension, degree=degree,
                                   minor_rows=rows_selected, samples=compact,
                                   determinant_mod_prime=determinant, prime=BASE_PRIME)


def rational_reconstruction(value, modulus):
    value = int(value) % modulus
    if not value:
        return Fraction(0)
    old_r, r, old_t, t = modulus, value, 0, 1
    bound = math.isqrt((modulus - 1) // 2)
    while abs(r) > bound:
        quotient = old_r // r
        old_r, r, old_t, t = r, old_r - quotient * r, t, old_t - quotient * t
    if not t or abs(t) > bound or math.gcd(r, t) != 1:
        raise ValueError("More primes are required for rational reconstruction.")
    answer = Fraction(r, t)
    if (answer.numerator - value * answer.denominator) % modulus:
        raise ValueError("Rational reconstruction residue mismatch.")
    return answer


def combine(rows, coefficients):
    result = Counter()
    for i, coefficient in coefficients.items():
        for word, value in rows[i].items():
            result[word] += coefficient * value
    return {word: coefficient for word, coefficient in result.items() if coefficient}


def clear(row):
    denominator = math.lcm(*(Fraction(value).denominator for value in row.values()))
    return {key: int(value * denominator) for key, value in row.items()}, denominator


def sparse_matrix(rows, words=None):
    words = sorted({word for row in rows for word in row}) if words is None else words
    lookup = {word: i for i, word in enumerate(words)}
    ri, ci, values = [], [], []
    for i, row in enumerate(rows):
        for word, coefficient in row.items():
            ri.append(i)
            ci.append(lookup[word])
            values.append(int(coefficient))
    return csr_matrix((np.asarray(values, np.int64), (ri, ci)), shape=(len(rows), len(words))), words


def minor(m, array, prime=BASE_PRIME):
    field = nmod_mat(array.tolist(), prime)
    columns = m.pivotcols(field)
    rows = m.pivotcols(field.transpose())
    assert len(rows) == len(columns)
    square = nmod_mat([[field[i, j] for j in columns] for i in rows], prime)
    determinant = int(square.det())
    assert determinant or not rows
    return dict(rank=len(rows), rows=rows, columns=columns, determinant=determinant, prime=prime)


def kernel_row(matrix, free_column, pivot_columns=None):
    reduced, rank = matrix.rref()
    pivots = []
    column = 0
    for i in range(rank):
        while not reduced[i, column]:
            column += 1
        pivots.append(column)
        column += 1
    if pivot_columns is not None:
        assert pivots == pivot_columns
    assert free_column not in pivots
    vector = [0] * matrix.ncols()
    vector[free_column] = 1
    for i, column in enumerate(pivots):
        vector[column] = int(-reduced[i, free_column])
    return vector, pivots


def all_kernel_rows(matrix):
    reduced, rank = matrix.rref()
    pivots, column = [], 0
    for i in range(rank):
        while not reduced[i, column]:
            column += 1
        pivots.append(column)
        column += 1
    free = sorted(set(range(matrix.ncols())) - set(pivots))
    rows = []
    for j in free:
        row = [0] * matrix.ncols()
        row[j] = 1
        for i, column in enumerate(pivots):
            row[column] = int(-reduced[i, j])
        rows.append(row)
    return rows, pivots, free
