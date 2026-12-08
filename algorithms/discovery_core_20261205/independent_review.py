#!/usr/bin/env python3
"""Independent Python-integer review of sparse rank/minor certificates."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import random
import tempfile

import numpy as np
from scipy.sparse import csr_matrix

import sparse_rank


HERE = Path(__file__).resolve().parent


def exact_modular_rank(values, prime):
    rows = [[int(value) % prime for value in row] for row in values]
    if not rows:
        return 0
    rank = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][column], -1, prime)
        rows[rank] = [(value * inverse) % prime for value in rows[rank]]
        for i in range(rank + 1, len(rows)):
            factor = rows[i][column]
            rows[i] = [(x - factor*y) % prime for x, y in zip(rows[i], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def exact_modular_determinant(values, prime):
    rows = [[int(value) % prime for value in row] for row in values]
    determinant = 1
    for column in range(len(rows)):
        pivot = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            determinant = -determinant
        coefficient = rows[column][column]
        determinant = determinant * coefficient % prime
        inverse = pow(coefficient, -1, prime)
        for i in range(column + 1, len(rows)):
            factor = rows[i][column] * inverse % prime
            rows[i] = [(x - factor*y) % prime for x, y in zip(rows[i], rows[column])]
    return determinant % prime


def python_dense(matrix):
    result = [[0] * matrix.shape[1] for _ in range(matrix.shape[0])]
    for row in range(matrix.shape[0]):
        for index in range(matrix.indptr[row], matrix.indptr[row+1]):
            result[row][int(matrix.indices[index])] += int(matrix.data[index])
    return result


def run():
    source_pins = {name: hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                   for name in ("sparse_rank.py", "sparse_schur.cpp", "independent_review.py")}
    rng = random.Random(882021)
    counts = 0
    dtype_controls = 0
    rejected = 0
    with tempfile.TemporaryDirectory(prefix="independent-schur-") as work:
        binary = sparse_rank.executable(work)
        for prime in (2, 101, 1000003, 2147483647):
            cases = [csr_matrix(np.array([[0, 2, 1], [3, 0, 4], [0, 0, 5]], dtype=np.int64)),
                     csr_matrix(np.array([[prime, 0, 0], [0, prime, 0]], dtype=np.int64)),
                     csr_matrix((0, 7), dtype=np.int64), csr_matrix((5, 0), dtype=np.int64)]
            for _ in range(10):
                height, width = rng.randrange(1, 11), rng.randrange(1, 12)
                cases.append(csr_matrix(np.array([
                    [rng.randint(-100, 100) if rng.random() < .35 else 0 for _ in range(width)]
                    for _ in range(height)], dtype=np.int64)))
            for dtype in (np.int8, np.int16, np.int32, np.int64, np.uint8, np.uint64):
                data = [100, 100, 1, 2, 3] if dtype != np.uint64 else [2**64-1, 100, 1, 2, 3]
                cases.append(csr_matrix((np.array(data, dtype=dtype),
                                         np.array([0, 0, 1, 0, 1]), np.array([0, 3, 5])),
                                        shape=(2, 2)))
                dtype_controls += 1
            for matrix in cases:
                dense = python_dense(matrix)
                for limit in (0, 1, 7):
                    record = sparse_rank.schur_minor(matrix, prime, binary, work, limit)
                    assert record["rank"] == exact_modular_rank(dense, prime)
                    selected = [[dense[r][c] for c in record["columns"]] for r in record["rows"]]
                    assert record["determinant"] == exact_modular_determinant(selected, prime)
                    assert len(record["rows"]) == len(set(record["rows"]))
                    assert len(record["columns"]) == len(set(record["columns"]))
                    counts += 1
        for invalid_prime, invalid_cap in ((1, 0), (4, 0), (2**31, 0), (101, -1)):
            try:
                sparse_rank.schur_minor(csr_matrix(np.eye(2, dtype=np.int64)),
                                        invalid_prime, binary, work, invalid_cap)
            except (ValueError, TypeError):
                rejected += 1
            else:
                raise AssertionError("Invalid field/work bound accepted")
        for invalid in (0.5, Fraction(1, 2)):
            try:
                sparse_rank.formal_rank([{0: invalid}], 101, workdir=work)
            except (ValueError, TypeError):
                rejected += 1
            else:
                raise AssertionError("Fractional input was truncated")
        rows = [{0: 1, 2: 2}, {}, {1: 3}, {0: 2, 2: 4}, {1: -3}, {4: 101}]
        record, matrix, _ = sparse_rank.formal_rank(rows, 101, workdir=work)
        dense = python_dense(matrix)
        assert record["rank"] == exact_modular_rank(dense, 101)
        selected = [[dense[r][c] for c in record["columns"]] for r in record["rows"]]
        assert record["determinant"] == exact_modular_determinant(selected, 101)
        counts += 1
    for name, value in source_pins.items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest() == value
    return {"passed": True, "schema": "independent-sparse-schur-review-v1",
            "complete_rank_and_original_minor_checks": counts,
            "duplicate_sparse_dtype_inputs": dtype_controls,
            "invalid_input_rejections": rejected,
            "source_sha256": source_pins,
            "independent_oracle": "Python arbitrary-precision first-column Gaussian rank and determinant",
            "scope": "Exact finite-field ranks and nonzero original-coordinate minors; rational rank lower bounds only",
            "score_points_claimed": 0}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run()
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))
