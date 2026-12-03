"""Lossless multigrading of every native jet-order/type sector.

All blocks are retained. This is a direct-sum coordinate system for the
complete cochain space, not a colour restriction or an ansatz for its kernel.
"""
from collections import Counter, defaultdict
from itertools import permutations
import math

import numpy as np


def skeleton(word):
    return tuple(sorted((a + b, len(theta)) for trace in word for a, b, theta in trace))


def content_skeleton(content):
    return tuple(sorted((a + b, len(theta)) for a, b, theta in content))


def dimensions(weight, length, rank, native):
    result = Counter()
    for spin, spin_sign in ((0, 1), (1, -1)):
        for perm in permutations(range(3)):
            shifted = (weight[0] + spin, weight[1] - spin) + tuple(
                weight[2 + j] + perm[j] - j for j in range(3))
            sign = spin_sign * (-1) ** sum(x > y for k, x in enumerate(perm) for y in perm[k + 1:])
            for content in native.contents(shifted, length):
                counts = Counter(content)
                bosons = tuple(sorted((count for letter, count in counts.items()
                                       if not native.is_ferm(letter)), reverse=True))
                fermions = tuple(sorted((count for letter, count in counts.items()
                                        if native.is_ferm(letter)), reverse=True))
                result[content_skeleton(content)] += sign * native.multiplicity_parts(bosons, fermions, rank)
    assert all(value >= 0 for value in result.values())
    return dict(sorted(result.items()))


def character_frame(rows, weight, length, degree, alphabet, rank, prime, lib, seed, native):
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        keys = {skeleton(word) for word in row}
        assert len(keys) == 1
        groups[next(iter(keys))].append(index)
    dims = dimensions(weight, length, rank, native)
    assert not set(groups).difference(dims)
    assert all(value == 0 or key in groups for key, value in dims.items())
    total = sum(dims.values())
    table = np.zeros((len(rows), total), dtype=np.int64)
    blocks, all_basis, offset = [], [], 0
    for index, (key, source_indices) in enumerate(sorted(groups.items())):
        dim = dims[key]
        if not dim:
            blocks.append({"skeleton": key, "source_indices": source_indices, "dimension": 0,
                           "degree": degree, "alphabet": [], "samples": [], "minor_rows": [],
                           "determinant": 1, "prime": prime, "rank": rank})
            continue
        polynomials = [rows[i] for i in source_indices]
        letters = sorted({letter for row in polynomials for word in row for trace in word for letter in trace})
        values, frame = native.character_frame(polynomials, dim, degree, letters, rank, prime, lib,
                                               seed + 104729 * index)
        table[np.ix_(source_indices, range(offset, offset + dim))] = values
        all_basis.extend(source_indices[i] for i in frame["minor_rows"])
        frame.update(skeleton=key, source_indices=source_indices, coordinate_offset=offset)
        blocks.append(frame)
        offset += dim
    assert offset == total
    determinant = math.prod(block["determinant"] for block in blocks) % prime
    assert determinant
    return table, {"rank": rank, "degree": degree, "dimension": total, "formal_rows": len(rows),
        "minor_rows": all_basis, "determinant": determinant, "prime": prime,
        "samples": {"blocks": blocks}, "alphabet": alphabet,
        "complete_skeleton_count": len(groups),
        "lossless_direct_sum": "All jet-order/type multidegrees; independent rescaling of each full letter-type alphabet separates the blocks."}


def evaluate(rows, degree, sample_map, rank, prime, lib, controls, native):
    pieces = []
    for block in sample_map["blocks"]:
        if not block["dimension"]:
            continue
        key = tuple(tuple(pair) for pair in block["skeleton"])
        polynomials = [{word: coefficient for word, coefficient in row.items() if skeleton(word) == key}
                       for row in rows]
        alphabet = [(a, b, tuple(theta)) for a, b, theta in block["alphabet"]]
        pieces.append(native.evaluate(polynomials, degree, alphabet, block["samples"], rank, prime, lib,
                                      controls=controls))
    if not pieces:
        return np.zeros((len(rows), 0), dtype=np.int64)
    result = np.column_stack(pieces)
    allowed = {tuple(tuple(pair) for pair in block["skeleton"]) for block in sample_map["blocks"]}
    assert all(skeleton(word) in allowed for row in rows for word in row)
    return result
