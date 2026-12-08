#!/usr/bin/env python3
"""Independent Fraction Gaussian checks of integral sparse rank and minors.

The oracle uses fixed left-to-right columns and arbitrary-precision Python
fractions. It does not use GMP/FLINT rank, the sparse pivot policy, or the
producer's elimination steps. A bounded unfinished run is checked only as a
lower bound, never promoted to a rational rank upper bound.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import random
import tempfile
import time

import numpy as np
from scipy.sparse import csr_matrix

import exact_rank


def dense_rank(values, columns):
    matrix = [[Fraction(value) for value in row] for row in values]
    rank = 0
    for column in range(columns):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        value = matrix[rank][column]
        matrix[rank] = [entry / value for entry in matrix[rank]]
        for i in range(rank + 1, len(matrix)):
            value = matrix[i][column]
            if value:
                matrix[i] = [entry - value * other
                             for entry, other in zip(matrix[i], matrix[rank])]
        rank += 1
    return rank


def determinant(values):
    matrix = [[Fraction(value) for value in row] for row in values]
    size = len(matrix)
    assert all(len(row) == size for row in matrix)
    answer = Fraction(1)
    for column in range(size):
        pivot = next((i for i in range(column, size) if matrix[i][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
            answer = -answer
        value = matrix[column][column]
        answer *= value
        for i in range(column + 1, size):
            multiplier = matrix[i][column] / value
            for j in range(column, size):
                matrix[i][j] -= multiplier * matrix[column][j]
    return answer


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(output):
    started = time.monotonic_ns()
    here = Path(__file__).resolve().parent
    source_pins = {path.name: sha(path) for path in
                   (Path(__file__), here / "exact_rank.py", here / "exact_schur.cpp",
                    here / "sparse_rank.py")}
    rng = random.Random(2026120508)
    arrays = [
        np.zeros((0, 0), np.int64), np.zeros((0, 4), np.int64),
        np.zeros((4, 0), np.int64), np.zeros((3, 5), np.int64),
        np.array([[0, -6], [10, 15]], np.int64),
        np.array([[1000003, 0], [0, -2]], np.int64),
        np.array([[-2**63, 0], [0, 2**63-1]], np.int64),
        np.array([[6, 9, 0], [4, 6, 0], [0, 0, -10]], np.int64),
        np.array([[2**31-1, 2**31-2], [2**31-2, 2**31-3]], np.int64),
        np.array([[1, 1, 1], [1, 1, 2], [2, 2, 3]], np.int64),
    ]
    for _ in range(48):
        n, m = rng.randrange(1, 13), rng.randrange(1, 13)
        values = [[rng.randint(-20, 20) if rng.random() < 0.45 else 0
                   for _ in range(m)] for _ in range(n)]
        if n > 1 and rng.randrange(2):
            values[-1] = [2 * value for value in values[0]]
        arrays.append(np.asarray(values, dtype=np.int64))
    comparisons = complete = unfinished = rejections = 0
    with tempfile.TemporaryDirectory(prefix="independent-integral-schur-") as work:
        binary = exact_rank.executable(work)
        for values in arrays:
            expected = dense_rank(values.tolist(), values.shape[1])
            for cap in (0, 1, 8):
                receipt = exact_rank.exact_minor(csr_matrix(values), binary, work, bit_limit=cap)
                rows, columns = receipt["rows"], receipt["columns"]
                assert len(rows) == len(set(rows)) == len(columns) == len(set(columns))
                assert all(0 <= i < values.shape[0] for i in rows)
                assert all(0 <= j < values.shape[1] for j in columns)
                original = [[int(values[i, j]) for j in columns] for i in rows]
                value = determinant(original)
                assert value.denominator == 1 and value
                assert value == int(receipt["determinant"])
                assert receipt["rank_lower_bound"] == len(rows) <= expected
                if receipt["completed"]:
                    assert receipt["exact_rank"] == expected == len(rows)
                    assert receipt["residual_sparse_entries"] == 0
                    complete += 1
                else:
                    assert receipt["exact_rank"] is None
                    assert cap and receipt["maximum_intermediate_coefficient_bits"] > cap
                    assert receipt["residual_sparse_entries"] > 0
                    unfinished += 1
                assert receipt["peak_sparse_entries"] >= np.count_nonzero(values)
                comparisons += 1

        def rejects(matrix, error, cap=4096):
            nonlocal rejections
            try:
                exact_rank.exact_minor(matrix, binary, work, bit_limit=cap)
            except error:
                rejections += 1
            else:
                raise AssertionError("Malformed exact input was accepted")

        rejects(csr_matrix(np.array([[1.0]])), TypeError)
        rejects(csr_matrix(np.array([[2**63]], dtype=np.uint64)), ValueError)
        rejects(csr_matrix(np.array([[1]], dtype=np.int64)), ValueError, -1)
        rejects(csr_matrix(np.array([[1]], dtype=np.int64)), TypeError, 1.5)
        duplicate = csr_matrix((np.array([2, 3, 4], np.int64),
                                np.array([1, 0, 1]), np.array([0, 3])), shape=(1, 2))
        rejects(duplicate, ValueError)
        for dtype in (np.int8, np.int16, np.int32, np.int64, np.uint8, np.uint64):
            values = np.array([[100, 1], [2, 3]], dtype=dtype)
            receipt = exact_rank.exact_minor(csr_matrix(values), binary, work)
            original = [[int(values[i, j]) for j in receipt["columns"]]
                        for i in receipt["rows"]]
            assert receipt["completed"] and receipt["exact_rank"] == 2
            assert determinant(original) == int(receipt["determinant"])
            comparisons += 1

        rows = [{("a",): 6, ("b",): 9}, {("a",): 4, ("b",): 6},
                {}, {("c",): -10}, {("d",): 1000003}]
        receipt, _, words = exact_rank.formal_rank(rows, workdir=work)
        assert receipt["completed"] and receipt["rank"] == 3
        original = [[rows[i].get(words[j], 0) for j in receipt["columns"]]
                    for i in receipt["rows"]]
        assert determinant(original) == int(receipt["determinant"])
        assert receipt["dense_map_entries_initialized"] == 0
        assert any(c["independent_original_minor_mod_prime"]["determinant"] == 0
                   for c in receipt["components"])
        comparisons += 1
    assert unfinished and complete
    for name, value in source_pins.items():
        assert sha(here/name) == value, "A reviewed source changed during the run"
    result = {"passed": True, "schema": "independent-exact-sparse-review-v1",
              "independent_oracle": "Python Fraction left-to-right dense Gaussian elimination and exact original-minor determinant",
              "exact_rank_or_minor_comparisons": comparisons,
              "complete_runs": complete, "correctly_unfinished_runs": unfinished,
              "invalid_input_rejections": rejections,
              "prime_divisible_minor_is_not_rejected_as_Q_zero": True,
              "selected_minor_order_and_sign_verified": True,
              "source_pins": source_pins, "wall_ns": time.monotonic_ns()-started}
    Path(output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.output), sort_keys=True))
