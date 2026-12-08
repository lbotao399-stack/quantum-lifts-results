#!/usr/bin/env python3
"""Exact generic regression controls for complete mixed-degree assembly."""
from __future__ import annotations

import argparse
import copy
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
import mixed_frame
import independent_review as independent


def run(work, output):
    start = time.monotonic_ns()
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    prime = 1000003
    # This exact finite-dimensional chain example obeys d -> d-1 or d+1.
    # Source degrees 1,3; target degrees 2,4; outgoing identity = target degree4.
    # There are no source identities, and the next differential is zero.
    differential = fmpz_mat([[1, 0], [1, 1]])
    finite_differential = fmpz_mat([[1], [1]])
    joint_fortuity = differential.rank() - finite_differential.rank()
    separate_fortuity = sum(fmpz_mat([row]).rank() - fmpz_mat([[row[0]]]).rank()
                            for row in differential.tolist())
    assert joint_fortuity == 1 and separate_fortuity == 0
    mixed_cycle = fmpz_mat([[-1, 1]])
    assert (mixed_cycle * finite_differential).is_zero()
    assert (mixed_cycle * differential).tolist() == [[0, 1]]
    # A literal finite native evaluation control in Sp(3), not a sector scan.
    # Both words have weight (1,1,1,1,0), length3, but exterior degrees1 and3.
    raw_words = [(((1, 0, ()), (0, 0, (0,)), (0, 1, (1,))),),
                 (((1, 0, ()), (0, 1, ()), (0, 0, (0, 1))),)]
    words = []
    for word in raw_words:
        sign, canonical = independent.literal.canonical_literal(word)
        assert sign
        words.append(canonical)
    assert [native.nferm(word) for word in words] == [1, 3]
    rows = [{words[0]: 1}, {words[1]: 1}, {words[0]: Fraction(2, 3), words[1]: Fraction(-5, 7)}]
    blocks = []
    for word, seed in zip(words, (2026120571, 2026120573)):
        degree = native.nferm(word)
        letters = sorted({letter for trace in word for letter in trace})
        blocks.append({"skeleton": independent.skeleton(word), "degree": degree,
                       "dimension": 2 * (degree + 1), "alphabet": letters,
                       "samples": [[2, seed, list(range(2 * (degree + 1)))]]})
    frame = {"samples": {"blocks": blocks}, "dimension": sum(b["dimension"] for b in blocks)}
    lib = native.library(work, 6, prime)
    actual = mixed_frame.evaluate(rows, frame, 3, prime, lib, controls=True)
    expected = independent.evaluate(rows, frame, 3, prime, work)
    np.testing.assert_array_equal(actual, expected)
    assert actual.shape == (3, 12)
    assert not np.any(actual[0, 4:]) and not np.any(actual[1, :4])
    np.testing.assert_array_equal(actual[2],
        (actual[0] * (2 * pow(3, -1, prime) % prime)
         + actual[1] * (-5 * pow(7, -1, prime) % prime)) % prime)
    rejections = []
    broken = copy.deepcopy(frame)
    broken["samples"]["blocks"][1]["degree"] = 1
    for name, value in (("wrong exterior degree", broken),
                        ("dropped exterior block", {"samples": {"blocks": blocks[:1]}, "dimension": 4})):
        for label, evaluator in (("producer", lambda f: mixed_frame.evaluate(rows, f, 3, prime, lib)),
                                 ("reviewer", lambda f: independent.evaluate(rows, f, 3, prime, work))):
            try:
                evaluator(value)
            except AssertionError:
                rejections.append({"mutation": name, "implementation": label, "rejected": True})
            else:
                raise AssertionError((name, label, "incorrect assembly accepted"))
    # Shape regressions cover the historically failing zero-dimensional kernels.
    empty_shapes = []
    for table, basis in ((np.zeros((0, 0), np.int64), []),
                         (np.zeros((3, 0), np.int64), []),
                         (np.eye(3, dtype=np.int64), [0, 1, 2])):
        relations, free = mixed_frame.relation_residues(table, basis, prime)
        assert relations.shape == (len(table) - len(basis), len(table))
        assert free == sorted(set(range(len(table))) - set(basis))
        empty_shapes.append({"input": list(table.shape), "kernel": list(relations.shape)})
    paths = [Path(__file__), HERE / "mixed_frame.py", HERE / "independent_review.py"]
    result = {"passed": True, "scope": "Generic exact assembly and failure controls; no physical discovery or score claim",
              "coupled_kernel_example": {"source_degrees": [1, 3], "target_degrees": [2, 4],
                "differential": [[int(x) for x in row] for row in differential.tolist()],
                "finite_differential": [[int(x) for x in row] for row in finite_differential.tolist()],
                "joint_fortuitous_dimension": int(joint_fortuity),
                "incorrect_separate_degree_result": int(separate_fortuity),
                "mixed_cycle_coefficients": [-1, 1], "nonzero_identity_defect": [0, 1]},
              "native_mixed_frame_coordinates": int(actual.size),
              "frame_sha256": hashlib.sha256(actual.astype('<i8').tobytes()).hexdigest(),
              "rejected_assembly_mutations": rejections, "empty_kernel_shapes": empty_shapes,
              "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
              "wall_ns": time.monotonic_ns() - start}
    Path(output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=HERE / "REVIEW_CONTROLS.json")
    args = parser.parse_args()
    run(args.workdir, args.output)
