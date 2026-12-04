#!/usr/bin/env python3
"""Lossless private-coordinate reconstruction of the complete incoming map.

Every differential is reconstructed as a full rational native polynomial.
Complete trace-total signatures block diagonalize the formal map; no finite
rank conclusion is inferred from this formal stage.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import pickle
import resource
import sys
import time

from flint import nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native

P = 1000003


def signature(word):
    return tuple(sorted((sum(a+b for a,b,t in trace), sum(len(t) for a,b,t in trace)) for trace in word))


def write_checkpoint(path, data):
    tmp = path.with_name(path.name + ".partial")
    tmp.write_bytes(gzip.compress(pickle.dumps(data, protocol=5), mtime=0))
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    before = time.process_time_ns()
    own_hash = native.sha256(Path(__file__))
    source_path, target_path = [args.work / f"highest-Y{y}.pkl.gz" for y in (10, 11)]
    source = pickle.loads(gzip.decompress(source_path.read_bytes()))["rows"]
    target = pickle.loads(gzip.decompress(target_path.read_bytes()))["rows"]
    counts = Counter(w for row in target for w in row)
    private = [min((w for w in row if counts[w] == 1), key=lambda w: (abs(row[w]), w)) for row in target]
    lookup = {word: (j, target[j][word]) for j, word in enumerate(private)}
    assert len(lookup) == len(target) == 13191
    checkpoint = args.work / "exact-incoming-coordinates.pkl.gz"
    pins = {"source": native.sha256(source_path), "target": native.sha256(target_path), "code": own_hash}
    if checkpoint.exists():
        state = pickle.loads(gzip.decompress(checkpoint.read_bytes()))
        assert state["pins"] == pins
        coordinates = state["coordinates"]
    else:
        coordinates = []
    for i in range(len(coordinates), len(source)):
        image = native.q(source[i])
        row = {lookup[w][0]: Fraction(c, lookup[w][1]) for w,c in image.items() if w in lookup}
        assert native.combine(target, row) == image
        coordinates.append(row)
        if (i+1) % 1000 == 0 or i+1 == len(source):
            write_checkpoint(checkpoint, {"pins": pins, "coordinates": coordinates})
            native.differential.cache_clear()
            print(json.dumps({"stage": "exact_full_polynomial_reconstruction", "columns": i+1,
                              "cpu_seconds": (time.process_time_ns()-before)/1e9}), flush=True)
    native.differential.cache_clear()
    source_groups, target_groups = defaultdict(list), defaultdict(list)
    for i,row in enumerate(source):
        values = {signature(w) for w in row}
        assert len(values) == 1
        source_groups[values.pop()].append(i)
    for i,row in enumerate(target):
        values = {signature(w) for w in row}
        assert len(values) == 1
        target_groups[values.pop()].append(i)
    saved = args.work / "formal-incoming-coordinate-minors.json"
    if saved.exists():
        state = json.loads(saved.read_text())
        assert state["pins"] == pins
        blocks = state["blocks"]
    else:
        blocks = []
    for block_index, (key, source_ids) in enumerate(sorted(source_groups.items())):
        if block_index < len(blocks):
            continue
        target_ids = target_groups.get(key, [])
        local = {j: k for k, j in enumerate(target_ids)}
        matrix = nmod_mat(len(source_ids), len(target_ids), P)
        for i, sid in enumerate(source_ids):
            assert set(coordinates[sid]).issubset(local)
            for j,c in coordinates[sid].items():
                matrix[i, local[j]] = c.numerator * pow(c.denominator, -1, P) % P
        reduced, rank = matrix.rref()
        columns = []
        pivot = 0
        for i in range(rank):
            while not reduced[i, pivot]:
                pivot += 1
            columns.append(pivot)
        del reduced
        transposed = nmod_mat(len(columns), len(source_ids), P)
        for i,j in enumerate(columns):
            for k in range(len(source_ids)):
                transposed[i,k] = matrix[k,j]
        reduced, second_rank = transposed.rref()
        assert rank == second_rank
        rows = []
        pivot = 0
        for i in range(rank):
            while not reduced[i,pivot]:
                pivot += 1
            rows.append(pivot)
        del transposed, reduced
        minor = nmod_mat(rank, rank, P)
        for i,r in enumerate(rows):
            for j,c in enumerate(columns):
                minor[i,j] = matrix[r,c]
        determinant = int(minor.det())
        assert determinant
        blocks.append({"signature": key, "source_dimension": len(source_ids),
                       "target_dimension": len(target_ids), "rank": rank,
                       "source_rows": [source_ids[i] for i in rows],
                       "target_columns": [target_ids[j] for j in columns],
                       "determinant": determinant})
        del matrix, minor
        native.save_json(saved, {"schema": "complete-formal-coordinate-rank-v1", "pins": pins,
                                "source_dimension": len(source), "target_dimension": len(target),
                                "full_polynomial_reconstructions": len(coordinates), "blocks": blocks,
                                "prime": P, "rank_lower_bound": sum(x["rank"] for x in blocks),
                                "complete": len(blocks) == len(source_groups),
                                "cpu_seconds": (time.process_time_ns()-before)/1e9,
                                "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                                "finite_rank_claim": False})
        print(json.dumps({"stage": "complete_signature_block", "block": block_index,
                          "shape": [len(source_ids),len(target_ids)], "rank": rank,
                          "aggregate_rank": sum(x["rank"] for x in blocks)}), flush=True)


if __name__ == "__main__":
    main()
