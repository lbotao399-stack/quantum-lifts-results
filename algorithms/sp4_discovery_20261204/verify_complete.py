#!/usr/bin/env python3
"""Independent complete checks of the registered Sp(4) omega certificate.

The native Taylor splitter and dihedral signs are the independent literal
implementation in sp3_verify, not the construction differential.  Every
finite frame coordinate and every rational relation/dual is checked.
This verifier proves classical fortuity only; it never awards a primitive
seed, physical-protection, quantum-lift, or resource-benchmark conclusion.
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
from flint import fmpz_mat, nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import (canonical_literal, check_bounded_zero, decode_rows,
                        frame_value, load, q_literal, raising_literal)
from verify_native_stages import verify_frame, verify_zero
from verify_formal_stage import check as check_formal
from stream_packet import load_formal_packet


def assert_equal(left, right, description):
    if left != right:
        raise AssertionError((description, left, right))


def block_frame_check(rows, frame, workdir, checkpoints=None):
    """Reconstruct every entry, with no global square of mostly zero blocks."""
    from sp3_blocks import dimensions, skeleton
    rank, prime = frame["rank"], frame["prime"]
    lib = native.library(workdir, 2 * rank, prime)
    blocks = frame["samples"]["blocks"]
    actual_dimensions = dimensions((3, 3, 7, 0, 0),
                                   sum(map(len, next(iter(rows[0])))), rank, native)
    seen, basis, determinant, coordinates, offset = [], [], 1, 0, 0
    for record in blocks:
        key = tuple(tuple(pair) for pair in record["skeleton"])
        ids = record["source_indices"]
        seen.extend(ids)
        assert all({skeleton(word) for word in rows[i]} == {key} for i in ids)
        assert_equal(record["dimension"], actual_dimensions[key], "character block")
        local = [rows[i] for i in ids]
        if not record["dimension"]:
            assert record["minor_rows"] == [] and record["determinant"] == 1
            continue
        fixed = frame_value(record)
        selected = record["minor_rows"]
        assert len(selected) == len(set(selected)) == record["dimension"]
        coordinates += verify_frame(local, fixed, workdir, checkpoints)
        got = record["determinant"]
        basis.extend(ids[i] for i in selected)
        determinant = determinant * got % prime
        if "coordinate_offset" in record:
            assert_equal(record["coordinate_offset"], offset, "direct sum offset")
        offset += record["dimension"]
    assert_equal(sorted(seen), list(range(len(rows))), "full disjoint formal-row coverage")
    assert_equal(basis, frame["minor_rows"], "complete frame row order")
    assert_equal(offset, frame["dimension"], "complete native dimension")
    assert_equal(determinant, frame["determinant"], "complete native minor")
    return coordinates


def verify(workdir, checkpoints=None):
    start = time.monotonic_ns()
    workdir = Path(workdir).resolve()
    receipt = load(workdir / "receipt.json")
    assert receipt["passed"]
    assert receipt["group"] in ("Sp", "Sp4", "Sp(4)") and receipt["rank"] == 4
    assert_equal(receipt["weight"], [3, 3, 7, 0, 0], "registered weight")
    assert_equal(receipt["all_adjacent_lengths"], [10, 11, 12], "complete lengths")
    assert_equal(receipt["centre_length"], 11, "registered centre")
    for name, expected in receipt["output_sha256"].items():
        path = workdir / name
        assert path.resolve().is_relative_to(workdir)
        assert_equal(hashlib.sha256(path.read_bytes()).hexdigest(), expected, name)
    for source in receipt["source_only_inputs"]:
        path = ROOT / source["path"]
        assert path.resolve().is_relative_to(ROOT)
        assert_equal(native.sha256(path), source["sha256"], source["path"])

    formal, incoming, outgoing = load_formal_packet(workdir)
    assert_equal(sorted(formal), [10, 11, 12], "entire adjacent complex")
    assert len(incoming) == len(formal[10]) and len(outgoing) == len(formal[11])
    stable = load(workdir / "stable_certificate.json")
    formal_check = check_formal(formal, incoming, outgoing, receipt["weight"], stable, workdir, checkpoints)
    word_checks = formal_check["highest_weight_word_checks"]
    rin = {"rank": formal_check["incoming_rank"]}

    frames = {int(k): frame_value(v) for k, v in load(workdir / "native_frames.json.gz").items()}
    assert_equal(sorted(frames), [10, 11, 12], "complete native frames")
    native_coordinates = 0
    for length, frame in frames.items():
        assert frame["rank"] == 4
        assert_equal(native.dimensions(tuple(receipt["weight"]), length, 4),
                     {frame["degree"]: frame["dimension"]}, "finite character")
        native_coordinates += block_frame_check(formal[length], frame, workdir, checkpoints)

    finite = load(workdir / "finite_certificate.json")
    quotient = load(workdir / "quotient.json.gz")
    coefficients = [{i: Fraction(c) for i, c in row}
                    for row in quotient["source_relation_coefficients"]]
    relations = [native.combine(formal[11], row) for row in coefficients]
    representatives = decode_rows(quotient["representatives"])
    representative_coefficients = [{i: Fraction(c) for i, c in row}
                                   for row in quotient["representative_coefficients"]]
    assert_equal(representatives, [native.combine(formal[11], row)
                                  for row in representative_coefficients], "representative recipe")
    proof = load(workdir / "identity_proof.json")
    assert proof["passed"]
    assert_equal(len(coefficients), len(formal[11]) - frames[11]["dimension"],
                 "complete finite relation count")
    crt_coordinates, relation_ids, free_rows = 0, [], []
    for block in proof["blocks"]:
        ids = block["relation_indices"]
        source_ids = block["source_indices"]
        relation_ids.extend(ids)
        subproof = block["proof"]
        subframe = frame_value(block["frame"])
        assert all(set(coefficients[i]).issubset(source_ids) for i in ids)
        free = [source_ids[j] for j in subproof["independent_free_rows"]]
        free_rows.extend(free)
        assert len(free) == len(ids)
        for i, relation_id in enumerate(ids):
            assert [coefficients[relation_id].get(j, 0) for j in free] == [int(i == k) for k in range(len(ids))]
        if ids:
            crt_coordinates += verify_zero([relations[i] for i in ids], subproof,
                                           4, 11, frames[11]["degree"], subframe, workdir, checkpoints)
    assert_equal(sorted(relation_ids), list(range(len(relations))), "every finite identity")
    assert len(free_rows) == len(set(free_rows)) == len(relations)
    for i, row in enumerate(coefficients):
        assert [row.get(j, 0) for j in free_rows] == [int(i == k) for k in range(len(relations))]

    images = [q_literal(row) for row in relations]
    defects = [q_literal(row) for row in representatives]
    if defects:
        crt_coordinates += verify_zero(defects, load(workdir / "representative_proof.json"),
                                       4, 12, frames[12]["degree"], frames[12], workdir, checkpoints)
    matrix, words = native.sparse_matrix(native.clear_rows(images)[0])
    exact_image_rank = int(fmpz_mat(matrix.toarray().tolist()).rank()) if images else 0
    assert_equal(exact_image_rank, finite["finite_identity_image_rank"], "exact relation-image rank")
    detector_words = [native.decoded(word) for word in quotient["detector_coordinate_words"]]
    detectors = [{detector_words[i]: Fraction(c) for i, c in row["coefficients"]}
                 for row in quotient["detectors"]]
    assert len(detectors) == len(representatives)
    for i, detector in enumerate(detectors):
        assert all(sum(detector.get(word, 0) * c for word, c in row.items()) == 0 for row in images)
        assert_equal([sum(detector.get(word, 0) * c for word, c in row.items()) for row in defects],
                     [int(i == j) for j in range(len(representatives))], "exact dual separation")
    lib = native.library(workdir, 8, 1000003)
    selected = stable["outgoing"]["rows"]
    minor = finite["outgoing_minor"]
    # Reconstruct the entire certified outgoing minor using its actual native
    # rows.  The independent literal Q0 already verified every omitted column.
    chosen_sources = [outgoing[selected[i]] for i in minor["rows"]]
    values = native.evaluate(chosen_sources, frames[12]["degree"], frames[12]["alphabet"],
                             frames[12]["samples"], 4, 1000003, lib, controls=True)
    square = values[:, minor["columns"]]
    det = int(nmod_mat(square.shape[0], square.shape[1],
                       (int(value) for value in square.flat), 1000003).det())
    assert det and det == minor["determinant"]
    incoming_rank = rin["rank"] - (len(relations) - exact_image_rank)
    upper = frames[11]["dimension"] - incoming_rank - len(minor["rows"])
    assert_equal(upper, len(representatives), "matching full upper and lower bounds")
    assert_equal(upper, finite["fortuitous_quotient_dimension"], "fortuitous quotient")
    assert_equal(upper, finite["cohomology_dimension"], "entire classical cohomology")
    assert_equal(incoming_rank, finite["incoming_rank"], "complete finite incoming rank")
    assert_equal(len(minor["rows"]), finite["outgoing_rank"], "complete finite outgoing rank")
    assert finite["universal_closed_image_dimension"] == 0
    result = {
        "passed": True, "registered_native_weight": receipt["weight"], "rank": 4,
        "independent_literal_Q0_inputs": len(incoming) + len(outgoing),
        "independent_literal_nilpotence_inputs": len(incoming) + len(outgoing),
        "highest_weight_word_checks": word_checks,
        "complete_native_frame_coordinates": native_coordinates,
        "complete_CRT_zero_coordinates": crt_coordinates,
        "finite_source_relations": len(relations), "exact_relation_image_rank": exact_image_rank,
        "finite_incoming_rank": incoming_rank, "finite_outgoing_rank": len(minor["rows"]),
        "fortuitous_quotient_dimension": upper,
        "primitive_quotient_proved": False, "quantum_or_physical_claim": False,
        "verifier_sha256": native.sha256(Path(__file__)), "wall_ns": time.monotonic_ns() - start,
        "shared_dependencies": "Independent literal Q0 and dihedral signs from sp3_verify; complete native C++ matrix/exterior evaluations and character arithmetic are shared, with separate NumPy evaluation controls. No construction routine is imported.",
    }
    native.save_json(workdir / "independent_verification.json", result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--reuse-independent-checkpoints", type=Path,
                        help="Explicitly resume this verifier's hash-matched earlier work; omitted by default.")
    args = parser.parse_args()
    verify(args.workdir, args.reuse_independent_checkpoints)
