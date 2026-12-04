#!/usr/bin/env python3
"""Independent tuple-based replay of the complete Sp4 identity action.

No packed canonicalizer, packed differential, packed highest projector or
producer function is imported. The literal Pfaffian contraction inventory is
the disclosed shared mathematical input. Exact tuple polynomials are rebuilt
with the original integer projector and the independently implemented literal
Taylor differential. All coefficients, not selected image components, agree.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path
import pickle
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
from sp3_verify import canonical_literal, q_literal
sys.path.insert(0, str(ROOT / "algorithms/symplectic_relations_20261204"))
from pfaffian import relation
sys.path.insert(0, str(ROOT / "algorithms/sp4_incoming_20261204"))
from integer_projector import highest

P = 1000003
WEIGHT = (0, 0, 8, 3, 3)
SUBSETS = tuple(sorted(s for n in (1, 2, 3) for s in combinations(range(3), n)))
LETTERS = tuple((0, 0, s) for s in SUBSETS)
CODES = {letter: code for code, letter in enumerate(LETTERS)}
SOURCE_DOMAIN = b"sp4-complete-identity-source-20261205\0"
IMAGE_DOMAIN = b"sp4-incoming-packed-full-image-v1\0"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n")
    temporary.replace(path)


def unpack(row):
    return {tuple(tuple(LETTERS[i] for i in trace) for trace in word): int(value)
            for word, value in row.items()}


def packed_word(word):
    return tuple(bytes(CODES[letter] for letter in trace) for trace in word)


def polynomial_digest(row):
    h = hashlib.sha256(b"sp4-packed-integer-polynomial-v1\0")
    for word, coefficient in sorted(row.items()):
        traces = packed_word(word)
        payload = bytes([len(traces)]) + b"".join(bytes([len(t)]) + t for t in traces)
        value = str(coefficient).encode()
        h.update(len(payload).to_bytes(4, "big")); h.update(payload)
        h.update(len(value).to_bytes(4, "big")); h.update(value)
    return h.hexdigest()


@lru_cache(maxsize=150000)
def functional(word, domain, buckets):
    traces = packed_word(word)
    payload = bytes([len(traces)]) + b"".join(bytes([len(t)]) + t for t in traces)
    digest = hashlib.sha256(domain + payload).digest()
    return int.from_bytes(digest[:8], "big") % buckets, 1 if digest[8] & 1 else -1


def features(row, domain, buckets):
    result = [0] * buckets
    for word, coefficient in row.items():
        j, sign = functional(word, domain, buckets)
        result[j] += sign * coefficient
    return result


def determinant(matrix):
    """Standard-library modular elimination, independent of FLINT."""
    rows = [[int(x) % P for x in row] for row in matrix]
    result = 1
    for col in range(len(rows)):
        pivot = next((i for i in range(col, len(rows)) if rows[i][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]
            result = -result
        entry = rows[col][col]
        result = result * entry % P
        inverse = pow(entry, -1, P)
        for i in range(col + 1, len(rows)):
            multiplier = rows[i][col] * inverse % P
            if multiplier:
                for j in range(col + 1, len(rows)):
                    rows[i][j] = (rows[i][j] - multiplier * rows[col][j]) % P
                rows[i][col] = 0
    return result % P


def rank_and_columns(matrix):
    """Row-echelon selection over the recorded good prime."""
    echelon, selected, pivots = {}, [], []
    for i, original in enumerate(matrix):
        row = [int(x) % P for x in original]
        for pivot in sorted(echelon):
            if row[pivot]:
                scale = row[pivot]
                previous = echelon[pivot]
                row = [(x - scale * y) % P for x, y in zip(row, previous)]
        pivot = next((j for j, x in enumerate(row) if x), None)
        if pivot is not None:
            inverse = pow(row[pivot], -1, P)
            echelon[pivot] = [x * inverse % P for x in row]
            selected.append(i); pivots.append(pivot)
    return selected, pivots


def check_columns(work, length, output, soft_cpu, limit):
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    basis_path = work / f"complete-identity-Y{length}.json"
    action_path = work / f"exact-action-Y{length}.json"
    basis, action = json.loads(basis_path.read_text()), json.loads(action_path.read_text())
    assert basis["complete_source"] and tuple(basis["weight"]) == WEIGHT
    assert action["basis_sha256"] == sha(basis_path)
    assert basis["dimension"] == {10: 16, 11: 132, 12: 311}[length]
    if output.exists():
        result = json.loads(output.read_text())
        assert result["basis_sha256"] == sha(basis_path)
        assert result["verifier_sha256"] == sha(__file__)
    else:
        result = {"schema": "Sp4-independent-exact-identity-action-v1",
                  "basis_sha256": sha(basis_path), "verifier_sha256": sha(__file__),
                  "length": length, "source_dimension": basis["dimension"],
                  "shared_pfaffian_inventory": "algorithms/symplectic_relations_20261204/pfaffian.py",
                  "shared_inventory_sha256": sha(ROOT / "algorithms/symplectic_relations_20261204/pfaffian.py"),
                  "independent_differential": "algorithms/native_solver_20261204/sp3_verify.py",
                  "independent_differential_sha256": sha(ROOT / "algorithms/native_solver_20261204/sp3_verify.py"),
                  "columns": [], "runs": [], "passed": False}
    end = min(len(action["columns"]), len(result["columns"]) + limit)
    for i in range(len(result["columns"]), end):
        if time.process_time_ns() - cpu >= soft_cpu * 10**9:
            break
        recipe, expected = basis["recipes"][i], action["columns"][i]
        file = work / f"exact-Y{length}" / f"{i:03d}.pkl.gz"
        assert sha(file) == expected["file_sha256"]
        supplied = pickle.loads(gzip.decompress(file.read_bytes()))
        supplied_source, supplied_image = unpack(supplied["source"]), unpack(supplied["image"])
        letters = tuple(LETTERS[code] for code in recipe["letters"])
        assert len(letters) == length
        assert tuple(sum(k in s for _, _, s in letters) for k in range(3)) == (8, 3, 3)
        source = highest(relation(letters, 4, recipe["pattern"], canonical_literal), WEIGHT)
        assert source == supplied_source, ("full exact source mismatch", i)
        image = q_literal(source)
        assert image == supplied_image, ("full exact differential mismatch", i)
        assert polynomial_digest(source) == expected["source_digest"]
        assert polynomial_digest(image) == expected["image_digest"]
        image_values = features(image, IMAGE_DOMAIN, 384)
        assert image_values == expected["image_features"]
        source_values = features(source, SOURCE_DOMAIN, 512)
        scale = expected["modular_scale"]
        assert [x % P for x in source_values] == [x * scale % P for x in basis["source_values"][i]]
        result["columns"].append({"index": i, "source_terms": len(source), "image_terms": len(image),
                                  "source_digest": polynomial_digest(source), "image_digest": polynomial_digest(image),
                                  "source_file_sha256": expected["file_sha256"],
                                  "all_exact_source_coefficients_checked": True,
                                  "all_exact_Q0_coefficients_checked": True,
                                  "nilpotence_basis": "Inherited exact generating-letter identity and graded derivation"})
        write(output, result)
        print(json.dumps({"stage": "independent_exact_native_column", "done": i + 1,
                          "total": basis["dimension"], "source_terms": len(source), "image_terms": len(image),
                          "cpu_seconds": (time.process_time_ns() - cpu) / 10**9}), flush=True)
    result["all_columns_complete"] = len(result["columns"]) == basis["dimension"]
    if result["all_columns_complete"]:
        columns = basis["source_minor"]["columns"]
        value = determinant([[row[j] for j in columns] for row in basis["source_values"]])
        assert value == basis["source_minor"]["determinant"] and value
        result["source_minor"] = {"order": len(columns), "prime": P, "determinant": value}
    result["runs"].append({"cpu_ns": time.process_time_ns() - cpu, "wall_ns": time.monotonic_ns() - wall,
                           "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                           "columns_at_end": len(result["columns"])})
    write(output, result)


def check_kernel(work, length, output):
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    result = json.loads(output.read_text())
    assert result["all_columns_complete"]
    assert result["verifier_sha256"] == sha(__file__)
    action_path = work / f"exact-action-Y{length}.json"
    action = json.loads(action_path.read_text())
    assert action["complete"]
    dimension = result["source_dimension"]
    matrix = [entry["image_features"] for entry in action["columns"]]
    selected, pivots = rank_and_columns(matrix)
    rank = len(pivots)
    assert rank == action["exact_rank"]
    det = determinant([[matrix[i][j] for j in pivots] for i in selected])
    assert det
    vectors = action["integer_kernel_vectors"]
    assert len(vectors) == dimension - rank
    kernel_selected, _ = rank_and_columns(vectors)
    assert len(kernel_selected) == len(vectors), "Kernel vectors must be independently nonzero"
    checks = []
    for k, vector in enumerate(vectors):
        assert len(vector) == dimension
        assert all(sum(vector[i] * matrix[i][j] for i in range(dimension)) == 0 for j in range(384))
        residual = Counter()
        for i, coefficient in enumerate(vector):
            if not coefficient:
                continue
            file = work / f"exact-Y{length}" / f"{i:03d}.pkl.gz"
            assert sha(file) == result["columns"][i]["source_file_sha256"]
            image = unpack(pickle.loads(gzip.decompress(file.read_bytes()))["image"])
            for word, value in image.items():
                residual[word] += coefficient * value
        assert not {word: value for word, value in residual.items() if value}, ("Full kernel residual", k)
        checks.append({"column": k, "full_integer_residual_terms": 0})
    result.update({"passed": True, "exact_rank": rank, "kernel_dimension": len(vectors),
                   "action_sha256": sha(action_path), "full_kernel_checks": checks,
                   "image_minor": {"rows": selected, "columns": pivots, "order": rank,
                                   "prime": P, "determinant": det},
                   "kernel_independence_mod_prime": True,
                   "complete_source_and_image_coefficients_verified": True})
    result["runs"].append({"stage": "kernel", "cpu_ns": time.process_time_ns() - cpu,
                           "wall_ns": time.monotonic_ns() - wall,
                           "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    write(output, result)
    print(json.dumps({"passed": True, "rank": rank, "source_dimension": dimension}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--length", type=int, choices=(10, 11, 12), default=11)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--soft-cpu", type=int, default=480)
    parser.add_argument("--limit", type=int, default=132)
    parser.add_argument("--stage", choices=("columns", "kernel"), default="columns")
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    if args.stage == "columns":
        check_columns(args.work, args.length, args.output, args.soft_cpu, args.limit)
    else:
        check_kernel(args.work, args.length, args.output)
