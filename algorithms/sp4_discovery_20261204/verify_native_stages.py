#!/usr/bin/env python3
"""Independent native verification, split into authenticated work checkpoints.

The default complete verifier recomputes every check.  Passing a checkpoint
directory explicitly permits reuse of this verifier's earlier work only when
the full semantic inputs and every verification dependency have the same hash.
These checkpoints are execution receipts, not substitute scientific inputs.
No construction or integer-word acceleration routine is imported.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from flint import nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import check_bounded_zero, decode_rows, frame_value, load
from sp3_blocks import dimensions, skeleton


def canonical_frame(frame):
    return {key: frame[key] for key in (
        "alphabet", "degree", "determinant", "dimension", "formal_rows",
        "minor_rows", "prime", "rank", "samples") if key in frame}


def input_digest(kind, rows, frame, extra):
    # Include data, not paths: the final aggregate packet has the same exact
    # rows and frames even when it is moved to its permanent certificate path.
    dependencies = native.source_inputs() + [
        {"path": str(Path(__file__).relative_to(ROOT)), "sha256": native.sha256(__file__)},
        {"path": "algorithms/native_solver_20261204/sp3_verify.py",
         "sha256": native.sha256(ROOT / "algorithms/native_solver_20261204/sp3_verify.py")},
        {"path": "algorithms/native_solver_20261204/sp3_blocks.py",
         "sha256": native.sha256(ROOT / "algorithms/native_solver_20261204/sp3_blocks.py")},
    ]
    value = {"kind": kind, "rows": native.export_rows(rows),
             "frame": canonical_frame(frame), "extra": extra,
             "verification_dependencies": dependencies}
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def checked(kind, rows, frame, extra, calculate, checkpoints=None):
    digest = input_digest(kind, rows, frame, extra)
    destination = Path(checkpoints) / (digest + ".json") if checkpoints else None
    if destination and destination.exists():
        receipt = load(destination)
        assert receipt["passed"] and receipt["kind"] == kind and receipt["input_sha256"] == digest
        print(json.dumps({"stage": "reuse_independent_work", "kind": kind,
                          "input_sha256": digest, "coordinates": receipt["coordinates"]}), flush=True)
        return receipt["coordinates"]
    start = time.monotonic_ns()
    print(json.dumps({"stage": "start_independent_work", "kind": kind,
                      "input_sha256": digest, "rows": len(rows),
                      "frame_dimension": frame["dimension"]}), flush=True)
    coordinates = calculate()
    receipt = {"passed": True, "kind": kind, "input_sha256": digest,
               "coordinates": coordinates, "wall_ns": time.monotonic_ns() - start,
               "original_modular_backend": True, "independent_numpy_controls": True}
    if destination:
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_suffix(".partial")
        native.save_json(temporary, receipt)
        temporary.replace(destination)
    print(json.dumps({"stage": "finished_independent_work", **receipt}), flush=True)
    return coordinates


def verify_frame(rows, frame, workdir, checkpoints=None):
    frame = frame_value(frame)
    def calculate():
        lib = native.library(workdir, 2 * frame["rank"], frame["prime"])
        values = native.evaluate(rows, frame["degree"], frame["alphabet"], frame["samples"],
                                 frame["rank"], frame["prime"], lib, controls=True)
        assert values.shape == (len(rows), frame["dimension"])
        determinant = int(nmod_mat(values[frame["minor_rows"]].tolist(), frame["prime"]).det())
        assert determinant and determinant == frame["determinant"]
        return int(values.size)
    return checked("complete-native-frame", rows, frame, {}, calculate, checkpoints)


def verify_zero(rows, proof, rank, length, degree, frame, workdir, checkpoints=None):
    frame = frame_value(frame)
    return checked("complete-bounded-CRT-zero", rows, frame,
                   {"proof": proof, "rank": rank, "length": length, "degree": degree},
                   lambda: check_bounded_zero(rows, proof, rank, length, degree, frame, workdir),
                   checkpoints)


def verify_block(formal_workdir, frame_workdir, length, block, workdir, checkpoints):
    formal_workdir, frame_workdir, workdir = map(Path, (formal_workdir, frame_workdir, workdir))
    workdir.mkdir(parents=True, exist_ok=True)
    rows = decode_rows(load(formal_workdir / f"formal_length{length}.json.gz")["basis"])
    grouped = {}
    for index, row in enumerate(rows):
        keys = {skeleton(word) for word in row}
        assert len(keys) == 1
        grouped.setdefault(next(iter(keys)), []).append(index)
    key = sorted(grouped)[block]
    indices = grouped[key]
    local = [rows[index] for index in indices]
    frame = frame_value(load(frame_workdir / f"frame_length{length}_block{block}.json"))
    assert frame["rank"] == 4 and frame["dimension"] == dimensions((3, 3, 7, 0, 0), length, 4, native)[key]
    coordinates = verify_frame(local, frame, workdir, checkpoints)
    crt = 0
    if length == 11:
        data = load(frame_workdir / f"identities_block{block}.json.gz")
        coefficients = [{int(i): Fraction(c) for i, c in row} for row in data["coefficients"]]
        relations = [native.combine(local, row) for row in coefficients]
        assert relations == decode_rows(data["polynomials"])
        assert len(relations) == len(local) - frame["dimension"]
        free = data["proof"]["independent_free_rows"]
        assert all([row.get(j, 0) for j in free] == [int(i == k) for k in range(len(free))]
                   for i, row in enumerate(coefficients))
        if relations:
            crt = verify_zero(relations, data["proof"], 4, length, frame["degree"],
                              frame, workdir, checkpoints)
    print(json.dumps({"passed": True, "length": length, "block": block,
                      "native_coordinates": coordinates, "CRT_coordinates": crt}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--formal-workdir", type=Path, required=True)
    parser.add_argument("--frame-workdir", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--checkpoints", type=Path, required=True)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--block", type=int, required=True)
    args = parser.parse_args()
    verify_block(args.formal_workdir, args.frame_workdir, args.length, args.block, args.workdir, args.checkpoints)
