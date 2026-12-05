#!/usr/bin/env python3
"""Independent exact-rational checks of the modular zero-only certificate."""
from __future__ import annotations

import argparse
from fractions import Fraction
from itertools import combinations
import hashlib
import json
from pathlib import Path
import random
import time

import numpy as np
from scipy.sparse import csr_matrix

import modular_zero

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def rref(rows, columns):
    values = [[Fraction(x) for x in row] for row in rows]
    selected, pivot_row = [], 0
    for column in range(columns):
        chosen = next((i for i in range(pivot_row, len(values)) if values[i][column]), None)
        if chosen is None:
            continue
        values[pivot_row], values[chosen] = values[chosen], values[pivot_row]
        divisor = values[pivot_row][column]
        values[pivot_row] = [x / divisor for x in values[pivot_row]]
        for i in range(len(values)):
            if i != pivot_row and values[i][column]:
                coefficient = values[i][column]
                values[i] = [a - coefficient * b for a, b in zip(values[i], values[pivot_row])]
        selected.append(column)
        pivot_row += 1
        if pivot_row == len(values):
            break
    return values, selected


def rank(values):
    return len(rref(values.tolist(), values.shape[1])[1])


def determinant(values):
    n = len(values)
    matrix = [[Fraction(x) for x in row] for row in values]
    result = Fraction(1)
    for column in range(n):
        selected = next((i for i in range(column, n) if matrix[i][column]), None)
        if selected is None:
            return 0
        if selected != column:
            matrix[column], matrix[selected] = matrix[selected], matrix[column]
            result = -result
        value = matrix[column][column]
        result *= value
        for i in range(column + 1, n):
            coefficient = matrix[i][column] / value
            for j in range(column, n):
                matrix[i][j] -= coefficient * matrix[column][j]
    assert result.denominator == 1
    return int(result)


def unit_minor(values, size, prime):
    for ii in combinations(range(values.shape[0]), size):
        for jj in combinations(range(values.shape[1]), size):
            det = determinant(values[np.ix_(ii, jj)].tolist())
            if det % prime:
                return list(ii), list(jj), det
    raise ValueError("No unit minor of requested exact rank")


def kernel(source):
    n, r = source.shape
    reduced, pivots = rref(source.T.tolist(), n)
    rows = []
    for free in sorted(set(range(n)) - set(pivots)):
        row = [Fraction(0)] * n
        row[free] = Fraction(1)
        for i, pivot in enumerate(pivots):
            row[pivot] = -reduced[i][free]
        rows.append(row)
    return np.asarray(rows, dtype=object).reshape(len(rows), n)


def packet(source, differential, target, prime):
    n, r = source.shape
    rr = rank(differential)
    ii, jj, det = unit_minor(differential, rr, prime)
    basis, columns, source_det = unit_minor(source, r, prime)
    assert columns == list(range(r))
    source_frame = {"dimension": r, "samples": {"blocks": []}}
    if n:
        source_frame["samples"]["blocks"].append({"source_indices": list(range(n)),
            "dimension": r, "coordinate_offset": 0, "minor_rows": basis,
            "determinant": source_det % prime})
    stable_rank = {"completed": True, "rank": rr, "rows": ii, "columns": jj, "determinant": str(det)}
    finite = np.asarray(differential[ii] @ target, dtype=np.int64)
    return source_frame, stable_rank, finite


def check(source, differential, target, prime):
    identities = kernel(source)
    assert all(x == 0 for x in (identities @ differential @ target).flat)
    fullrank = rank(differential)
    finite_rank = rank(differential @ target)
    identity_rank = rank(identities @ differential)
    exact = fullrank - finite_rank - identity_rank
    assert exact >= 0
    frame, stable, finite = packet(source, differential, target, prime)
    certificate = modular_zero.certify(source % prime, frame, csr_matrix(differential), stable,
                                       finite % prime, prime)
    assert certificate["stable_image_rank_over_Q"] == fullrank
    assert certificate["finite_image_rank_lower_bound"] <= finite_rank
    assert certificate["identity_image_rank_lower_bound"] <= identity_rank
    assert certificate["fortuitous_dimension_upper_bound"] >= exact
    assert certificate["complete_identity_dimension"] == len(source) - source.shape[1]
    assert not certificate["positive_dimension_claim"]
    if certificate["status"] == "proved-zero":
        assert exact == certificate["fortuitous_dimension_claim"] == 0
    else:
        assert certificate["status"] == "unresolved" and certificate["fortuitous_dimension_claim"] is None
    return {"source_dimension": len(source), "finite_source_dimension": source.shape[1],
            "target_dimension": differential.shape[1], "finite_target_dimension": target.shape[1],
            "stable_rank": fullrank, "finite_rank": finite_rank, "identity_image_rank": identity_rank,
            "exact_fortuity": exact, "modular_upper": certificate["fortuitous_dimension_upper_bound"],
            "status": certificate["status"]}


def unimodular(size, rng):
    matrix, inverse = np.eye(size, dtype=np.int64), np.eye(size, dtype=np.int64)
    if size < 2:
        return matrix, inverse
    for _ in range(2 * size):
        i, j = rng.sample(range(size), 2)
        value = rng.choice((-2, -1, 1, 2))
        matrix[i] += value * matrix[j]
        inverse[:, j] -= value * inverse[:, i]
    np.testing.assert_array_equal(matrix @ inverse, np.eye(size, dtype=np.int64))
    return matrix, inverse


def run(output):
    start = time.monotonic_ns()
    rng = random.Random(202612050655)
    prime = 101
    controls, discarded_unlucky_inputs = [], 0
    for _ in range(180):
        n, m = rng.randrange(1, 7), rng.randrange(1, 7)
        r, s = rng.randrange(n + 1), rng.randrange(m + 1)
        u, _ = unimodular(n, rng)
        v, vi = unimodular(m, rng)
        middle = np.asarray([[rng.randrange(-3, 4) for _ in range(m)] for _ in range(n)], dtype=np.int64)
        middle[r:, :s] = 0
        source, differential, target = u[:, :r], u @ middle @ vi, v[:, :s]
        try:
            controls.append(check(source, differential, target, prime))
        except ValueError as error:
            assert str(error) == "No unit minor of requested exact rank"
            discarded_unlucky_inputs += 1
    # Valid exact-zero input whose modular upper bound remains positive.
    source = np.asarray([[1], [0]], np.int64)
    differential = np.asarray([[1], [prime]], np.int64)
    target = np.empty((1, 0), np.int64)
    unresolved_zero = check(source, differential, target, prime)
    assert unresolved_zero["exact_fortuity"] == 0 and unresolved_zero["modular_upper"] == 1
    # Actual nonzero fortuity must never become a positive claim by this helper.
    positive = check(np.eye(2, dtype=np.int64), np.eye(2, dtype=np.int64),
                     np.asarray([[1], [0]], np.int64), prime)
    assert positive["exact_fortuity"] == positive["modular_upper"] == 1
    empty = check(np.empty((0, 0), np.int64), np.empty((0, 0), np.int64),
                  np.empty((0, 0), np.int64), prime)
    frame, stable, finite = packet(source, differential, target, prime)
    mutations = []
    bad_frames = []
    for name, change in (
        ("missing complete source", lambda f: f["samples"]["blocks"][0].update(source_indices=[0])),
        ("wrong source minor", lambda f: f["samples"]["blocks"][0].update(determinant=2)),
        ("duplicate source rows", lambda f: f["samples"]["blocks"][0].update(source_indices=[0, 0])),
        ("unsaturated character dimension", lambda f: f.update(dimension=2))):
        f = json.loads(json.dumps(frame))
        change(f)
        bad_frames.append((name, f))
    for name, f in bad_frames:
        try:
            modular_zero.certify(source, f, csr_matrix(differential), stable, finite, prime)
        except (ValueError, AssertionError):
            mutations.append(name)
        else:
            raise AssertionError((name, "accepted"))
    for name, mod, st, table in (
        ("composite modulus", 100, stable, source),
        ("missing exact upper rank", prime, {**stable, "completed": False}, source),
        ("nonunit stable minor", prime, {**stable, "determinant": str(prime)}, source),
        ("floating source input", prime, stable, source.astype(float))):
        try:
            modular_zero.certify(table, frame, csr_matrix(differential), st, finite, mod)
        except (ValueError, AssertionError):
            mutations.append(name)
        else:
            raise AssertionError((name, "accepted"))
    try:
        modular_zero.certify(source, frame, csr_matrix(differential.astype(float)), stable, finite, prime)
    except ValueError:
        mutations.append("floating literal differential")
    else:
        raise AssertionError("Floating literal differential accepted")
    result = {"passed": True, "method": "Independent Fraction Gaussian elimination, exact rational source kernels, explicit integer minors and compatible full quotient formula; no producer rank or kernel routine reused",
              "random_compatible_controls": len(controls), "unlucky_unit_minor_controls_skipped": discarded_unlucky_inputs,
              "proved_zero_controls": sum(c["status"] == "proved-zero" for c in controls),
              "unresolved_controls": sum(c["status"] == "unresolved" for c in controls),
              "all_controls": controls, "exact_zero_remaining_unresolved": unresolved_zero,
              "nonzero_quotient_remaining_unresolved": positive, "empty_boundary": empty,
              "rejected_mutations": mutations,
              "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in (Path(__file__), HERE / "modular_zero.py")},
              "wall_ns": time.monotonic_ns() - start,
              "scope": "Generic algorithm controls, not physical task evidence or a scored result"}
    Path(output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "all_controls"}, sort_keys=True))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "MODULAR_ZERO_REVIEW.json")
    args = parser.parse_args()
    run(args.output)
