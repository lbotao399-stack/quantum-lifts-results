"""Complete native frames with every fermion degree retained.

Only evaluation coordinates split by native jet-order/type skeleton. The
differential, its kernel, and the final quotient are never split by degree.
"""
from collections import defaultdict
import math

import numpy as np
from flint import nmod_mat

import sp3_native as native
from sp3_blocks import dimensions, skeleton


def degree_from_skeleton(key):
    return sum(1 - (theta_count % 2) for _, theta_count in key)


def character_frame(rows, weight, length, rank, prime, lib, seed):
    """One injective frame of the complete finite highest-weight quotient."""
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        keys = {skeleton(word) for word in row}
        assert len(keys) == 1
        key = next(iter(keys))
        assert {native.nferm(word) for word in row} == {degree_from_skeleton(key)}
        groups[key].append(index)
    dims = dimensions(weight, length, rank, native)
    assert not set(groups).difference(dims)
    assert all(value == 0 or key in groups for key, value in dims.items())
    total = sum(dims.values())
    table = np.zeros((len(rows), total), dtype=np.int64)
    blocks, all_basis, offset = [], [], 0
    for index, (key, source_indices) in enumerate(sorted(groups.items())):
        degree = degree_from_skeleton(key)
        dim = dims[key]
        if not dim:
            blocks.append({"skeleton": key, "source_indices": source_indices,
                "coordinate_offset": offset, "dimension": 0, "degree": degree,
                "alphabet": [], "samples": [], "minor_rows": [],
                "determinant": 1, "prime": prime, "rank": rank})
            continue
        polynomials = [rows[i] for i in source_indices]
        letters = sorted({letter for row in polynomials for word in row
                          for trace in word for letter in trace})
        if degree > 9 or degree + 1 > 14 or len(letters) > 255:
            raise ValueError("Native frame degree/alphabet limit; no quotient decided")
        values, frame = native.character_frame(polynomials, dim, degree, letters,
            rank, prime, lib, seed + 104729 * index)
        table[np.ix_(source_indices, range(offset, offset + dim))] = values
        all_basis.extend(source_indices[i] for i in frame["minor_rows"])
        frame.update(skeleton=key, source_indices=source_indices, coordinate_offset=offset)
        blocks.append(frame)
        offset += dim
    assert offset == total
    determinant = math.prod(block["determinant"] for block in blocks) % prime
    assert determinant
    return table, {"rank": rank, "degrees": sorted({block["degree"] for block in blocks}),
        "dimension": total, "formal_rows": len(rows), "minor_rows": all_basis,
        "determinant": determinant, "prime": prime,
        "samples": {"blocks": blocks},
        "alphabet": sorted({letter for row in rows for word in row
                            for trace in word for letter in trace}),
        "complete_skeleton_count": len(groups),
        "lossless_direct_sum": "Every native jet-order/type skeleton and every fermion degree; Q0 is evaluated on their joint direct sum."}


def evaluate(rows, frame, rank, prime, lib, controls=False):
    """Evaluate all components of each row, including Q0's coupled degrees."""
    pieces = []
    allowed = {tuple(tuple(pair) for pair in block["skeleton"])
               for block in frame["samples"]["blocks"]}
    assert all(skeleton(word) in allowed for row in rows for word in row)
    for block in frame["samples"]["blocks"]:
        if not block["dimension"]:
            continue
        key = tuple(tuple(pair) for pair in block["skeleton"])
        assert block["degree"] == degree_from_skeleton(key)
        polynomials = [{word: coefficient for word, coefficient in row.items()
                        if skeleton(word) == key} for row in rows]
        alphabet = [(a, b, tuple(theta)) for a, b, theta in block["alphabet"]]
        pieces.append(native.evaluate(polynomials, block["degree"], alphabet,
            block["samples"], rank, prime, lib, controls=controls))
    result = np.column_stack(pieces) if pieces else np.zeros((len(rows), 0), dtype=np.int64)
    assert result.shape == (len(rows), frame["dimension"])
    return result


def relation_residues(table, basis, prime, free=None, columns=None):
    """All requested row relations, with correct zero-dimensional shapes."""
    if columns is None:
        columns = list(range(table.shape[1]))
    if free is None:
        free = sorted(set(range(len(table))) - set(basis))
    assert len(basis) == len(columns)
    result = np.zeros((len(free), len(table)), dtype=np.int64)
    if not free:
        return result, free
    result[np.arange(len(free)), free] = 1
    if basis:
        square = nmod_mat(table[np.ix_(basis, columns)].T.tolist(), prime)
        rhs = nmod_mat(table[np.ix_(free, columns)].T.tolist(), prime)
        solved = np.asarray(square.solve(rhs).tolist(), dtype=np.int64).T
        result[:, basis] = -solved % prime
    else:
        assert not np.any(table)
    # Python arbitrary precision in this identity avoids an unchecked dense
    # int64 product when the complete mixed-degree source is large.
    left = nmod_mat(result.shape[0], result.shape[1], result.ravel().tolist(), prime)
    right = nmod_mat(table.shape[0], table.shape[1], table.ravel().tolist(), prime)
    assert not any((left * right).entries())
    return result, free


def certify_zero(rows, rank, length, frame, workdir, *, label, primes, limit=16):
    """Exact zero of every component on an injective complete finite frame."""
    integral, denominators = native.clear_rows(rows)
    maximum_degree = max(frame["degrees"], default=0)
    bound = native.polynomial_bound(integral, rank, length, maximum_degree)
    base = {"label": label, "integer_absolute_bound": bound, "rows": len(rows),
        "denominators": denominators, "degrees": frame["degrees"],
        "maximum_degree": maximum_degree,
        "complete_frame_dimension": frame["dimension"],
        "complete_frame_minor": frame["determinant"],
        "complete_frame_prime": frame["prime"]}
    if not any(integral):
        return {**base, "passed": True, "crt_modulus": 1, "checks": []}
    modulus, checks = 1, []
    for attempt, prime in enumerate(primes()):
        if attempt >= limit:
            raise RuntimeError("Bounded CRT zero proof exhausted its prime budget; result unknown")
        lib = native.library(workdir, 2 * rank, prime)
        table = evaluate(integral, frame, rank, prime, lib, controls=not checks)
        if np.any(table):
            return {**base, "passed": False, "failed_prime": prime,
                "nonzero_residues": int(np.count_nonzero(table))}
        modulus *= prime
        checks.append({"prime": prime, "zero_coordinates": int(table.size)})
        if modulus > 2 * bound:
            return {**base, "passed": True, "crt_modulus": modulus, "checks": checks}
    raise AssertionError("unreachable")
