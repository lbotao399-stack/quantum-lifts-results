#!/usr/bin/env python3
"""Complete native Sp fortuity quotient from group and single-flavour charges.

The constructor uses the relative image of the actual differential. It makes
no stable-acyclicity assumption and accepts no candidate, rank or relation.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gc
import hashlib
import json
import math
from pathlib import Path
import resource
import sys
import time
import traceback

import numpy as np
from flint import fmpz

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "algorithms/native_solver_20261204"),
                str(ROOT / "algorithms/discovery_core_20261205")]
import sp3 as existing
import sp3_native as native
from sp3_blocks import character_frame
import exact_rank

PRIME = 1000003
MAX_RECONSTRUCTION_PRIMES = 16


def relations(source, table, frame, rank, length, work):
    basis = frame["minor_rows"]
    if len(source) == len(basis):
        return [], [], {"passed": True, "label": "all finite source identities",
            "rows": 0, "relation_dimension": 0, "formal_dimension": len(source),
            "integer_absolute_bound": 0, "crt_modulus": 1, "checks": [],
            "denominators": [], "independent_free_rows": [],
            "complete_frame_dimension": frame["dimension"],
            "complete_frame_minor": frame["determinant"], "complete_frame_prime": PRIME}
    residues, free = existing.relation_residues(table, basis, PRIME)
    accumulated, modulus, used, failures = residues, PRIME, [PRIME], []
    for attempt, prime in enumerate(existing.primes()):
        if attempt >= MAX_RECONSTRUCTION_PRIMES:
            native.save_json(work / "identity_reconstruction_incomplete.json",
                {"status": "unknown", "attempts": failures, "primes": used})
            raise RuntimeError("Identity reconstruction exhausted its prime budget; result remains unknown")
        if prime != PRIME:
            lib = native.library(work, 2 * rank, prime)
            values = native.evaluate(source, frame["degree"], frame["alphabet"],
                                     frame["samples"], rank, prime, lib)
            new, _ = existing.relation_residues(values, basis, prime, free)
            accumulated, modulus = existing.crt_extend(accumulated, modulus, new, prime)
            used.append(prime)
        try:
            coefficients = existing.reconstruct_rows(accumulated, modulus)
        except ValueError as error:
            failures.append({"modulus": modulus, "reason": str(error)})
            continue
        polynomials = [native.combine(source, row) for row in coefficients]
        proof = existing.certify_zero(polynomials, rank, length, frame["degree"], frame,
                                      work, label="all finite source identities")
        if not proof["passed"]:
            failures.append(proof)
            continue
        assert all(coefficients[i].get(free[j], 0) == int(i == j)
                   for i in range(len(free)) for j in range(len(free)))
        proof.update(reconstruction_primes=used, failed_reconstructions=failures,
                     formal_dimension=len(source), relation_dimension=len(free),
                     independent_free_rows=free)
        return coefficients, polynomials, proof
    raise AssertionError("unreachable")


def representatives(source, images, selected, table, finite, free, frame,
                    rank, length, work):
    if not free:
        return [], [], {"passed": True, "candidate_count": 0, "checks": []}
    residues, _ = existing.relation_residues(table, finite["rows"], PRIME, free,
                                            columns=finite["columns"])
    accumulated, modulus, used, failures = residues, PRIME, [PRIME], []
    for attempt, prime in enumerate(existing.primes()):
        if attempt >= MAX_RECONSTRUCTION_PRIMES:
            native.save_json(work / "representative_reconstruction_incomplete.json",
                {"status": "unknown", "attempts": failures, "primes": used})
            raise RuntimeError("Representative reconstruction exhausted its prime budget; result remains unknown")
        if prime != PRIME:
            lib = native.library(work, 2 * rank, prime)
            values = native.evaluate([images[i] for i in selected], frame["degree"],
                frame["alphabet"], frame["samples"], rank, prime, lib)
            new, _ = existing.relation_residues(values, finite["rows"], prime, free,
                                               columns=finite["columns"])
            accumulated, modulus = existing.crt_extend(accumulated, modulus, new, prime)
            used.append(prime)
        try:
            reduced = existing.reconstruct_rows(accumulated, modulus)
        except ValueError as error:
            failures.append({"modulus": modulus, "reason": str(error)})
            continue
        coefficients = [{selected[i]: value for i, value in row.items()} for row in reduced]
        values = [native.combine(source, row) for row in coefficients]
        defects = [native.q(row) for row in values]
        proof = existing.certify_zero(defects, rank, length + 1, frame["degree"], frame,
                                      work, label="all generated finite closed representatives")
        if not proof["passed"]:
            failures.append(proof)
            continue
        proof.update(reconstruction_primes=used, failed_reconstructions=failures,
                     chosen_free_rows=free, candidate_count=len(values))
        return coefficients, values, proof
    raise AssertionError("unreachable")


def validate_input(rank, weight, length):
    if rank < 3:
        raise ValueError("This public discovery domain starts at Sp(3)")
    if len(weight) != 5 or min(weight) < 0 or weight[0] < weight[1]:
        raise ValueError("Nonnegative native dominant dotted charges required")
    if weight[3:] != (0, 0):
        raise ValueError("Mixed-flavour coupled fermion degrees are explicitly unsupported")
    if length < 0 or length > sum(weight):
        raise ValueError("Length outside the complete native charge window")


def solve(rank, weight, length, work):
    validate_input(rank, weight, length)
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        raise ValueError("A fresh candidate-free constructor requires an empty workspace")
    stages = []

    def checkpoint(name, **data):
        entry = {"name": name, "wall_ns_from_start": time.monotonic_ns() - start,
                 "cpu_ns_from_start": time.process_time_ns() - cpu, **data}
        stages.append(entry)
        native.save_json(work / "progress.json", {"stages": stages})
        print(json.dumps(entry), flush=True)

    finite_dims = {k: native.dimensions(weight, k, rank) for k in (length, length + 1)}
    stable_dims = {k: native.dimensions(weight, k, max(k, 1)) for k in (length, length + 1)}
    for k in finite_dims:
        assert all(value <= stable_dims[k].get(d, 0) for d, value in finite_dims[k].items())
    source_dim = sum(finite_dims[length].values())
    outgoing_relations = sum(stable_dims[length + 1].values()) - sum(finite_dims[length + 1].values())
    checkpoint("complete independent characters", finite=finite_dims, stable=stable_dims)
    if not source_dim or not outgoing_relations:
        result = {"passed": True, "group": "Sp", "rank": rank, "weight": weight,
                  "source_length": length, "fortuitous_quotient_dimension": 0,
                  "finite_dimensions": finite_dims, "stable_dimensions": stable_dims,
                  "complete_source_dimension": source_dim,
                  "complete_outgoing_identity_dimension": outgoing_relations,
                  "proof": "The complete fortuitous quotient injects into outgoing identity cohomology; a zero source or zero outgoing identity space forces zero fortuity.",
                  "requested_output": "complete-classical-fortuitous-quotient",
                  "ordinary_finite_cohomology_claim": None, "quantum_lift_claim": None,
                  "score_claim": None}
        native.save_json(work / "finite_certificate.json", result)
        return result

    formal, frames, counts = {}, {}, {}
    for k in (length, length + 1):
        pieces, counts[k] = native.highest_weights(weight, k)
        assert len(pieces) == 1 and set(pieces) == set(stable_dims[k])
        degree, rows = next(iter(pieces.items()))
        assert degree == k - weight[2]
        assert len(rows) == stable_dims[k][degree]
        independence, _, _ = native.formal_rank(rows, PRIME)
        assert independence["rank"] == len(rows)
        formal[k] = rows
        checkpoint("complete formal basis", length=k, degree=degree, dimension=len(rows))
    source, target = formal[length], formal[length + 1]
    images = [native.q(row) for row in source]
    assert all(not native.q(row) for row in images)
    stable_rank, _, _ = exact_rank.formal_rank(images, workdir=work)
    if not stable_rank["completed"]:
        raise RuntimeError("Exact rational rank reached its coefficient bound; result remains unknown")
    if int(stable_rank["determinant"]) % PRIME == 0:
        raise RuntimeError("Unlucky base prime in selected exact minor; no modular rank is promoted")
    checkpoint("complete rational stable-image rank", rank=stable_rank["rank"],
               largest_intermediate_bits=stable_rank["maximum_intermediate_coefficient_bits"])
    lib = native.library(work, 2 * rank, PRIME)
    source_table = None
    for k in (length, length + 1):
        degree = k - weight[2]
        alphabet = sorted({letter for content in native.contents(weight, k) for letter in content})
        values, frames[k] = character_frame(formal[k], weight, k, degree, alphabet, rank,
            PRIME, lib, 2026120500 + 1009 * rank + 101 * k + 17 * sum(weight), native)
        assert frames[k]["dimension"] == sum(finite_dims[k].values())
        if k == length:
            source_table = values
        checkpoint("complete native finite frame", length=k, dimension=frames[k]["dimension"],
                   determinant=frames[k]["determinant"])
    relation_coefficients, identity_rows, identity_proof = relations(
        source, source_table, frames[length], rank, length, work)
    assert len(relation_coefficients) == len(source) - frames[length]["dimension"]
    identity_images = [native.q(row) for row in identity_rows]
    checkpoint("complete characteristic-zero identity kernel", dimension=len(identity_rows))
    selected = stable_rank["rows"]
    following = frames[length + 1]
    image_values = native.evaluate([images[i] for i in selected], following["degree"],
        following["alphabet"], following["samples"], rank, PRIME, lib)
    finite = native.rank_minor(image_values, PRIME)
    if finite["rank"] == len(selected):
        # The complete stable image specializes injectively. Its intersection
        # with the outgoing identity space is zero, hence there is no candidate
        # kernel to construct. Preserve the exact 0-by-r shape by not passing
        # it through the historical list-to-matrix relation helper.
        free = []
    else:
        finite, free, _ = existing.candidate_free_indices(
            [images[i] for i in selected], image_values, identity_images, PRIME)
    candidate_coefficients, candidates, representative_proof = representatives(
        source, images, selected, image_values, finite, free, following, rank, length, work)
    detectors, words, detector_proof = existing.exact_detectors(identity_images, candidates)
    upper = stable_rank["rank"] - finite["rank"] - detector_proof["identity_image_rank_over_Q"]
    assert upper == len(candidates) == len(detectors)
    checkpoint("complete relative-image quotient", stable_image_rank=stable_rank["rank"],
               finite_image_rank=finite["rank"], identity_image_rank=detector_proof["identity_image_rank_over_Q"],
               fortuitous_quotient_dimension=upper)
    certificate = {"passed": True, "group": "Sp", "rank": rank, "weight": weight,
        "source_length": length, "requested_output": "complete-classical-fortuitous-quotient",
        "fortuitous_quotient_dimension": upper,
        "formal_source_dimension": len(source), "formal_outgoing_dimension": len(target),
        "finite_source_dimension": frames[length]["dimension"],
        "finite_outgoing_dimension": following["dimension"],
        "complete_identity_dimension": len(identity_rows),
        "stable_image_rank_over_Q": stable_rank["rank"],
        "finite_image_rank_over_Q": finite["rank"],
        "finite_image_minor": finite,
        "identity_image_rank_over_Q": detector_proof["identity_image_rank_over_Q"],
        "exact_upper_bound": upper, "exact_dual_lower_bound": len(candidates),
        "stable_acyclicity_assumed": False, "predecessor_matrix_constructed": False,
        "ordinary_finite_cohomology_claim": None, "primitive_quotient_claim": None,
        "quantum_lift_claim": None, "novelty_claim": None, "score_claim": None}
    outputs = {}
    def save(name, value):
        outputs[name] = native.save_json(work / name, value)
    save("formal_complex.json.gz", {"weight": weight, "native_order_unchanged": True,
        "bases": {str(k): native.export_rows(rows) for k, rows in formal.items()},
        "outgoing": native.export_rows(images)})
    save("native_frames.json.gz", frames)
    save("quotient.json.gz", {
        "source_relation_coefficients": [[[i, str(c)] for i, c in sorted(row.items())] for row in relation_coefficients],
        "representative_coefficients": [[[i, str(c)] for i, c in sorted(row.items())] for row in candidate_coefficients],
        "representatives": native.export_rows(candidates),
        "detector_coordinate_words": [native.encoded(word) for word in words], "detectors": detectors})
    save("identity_proof.json", identity_proof)
    save("representative_proof.json", representative_proof)
    save("detector_proof.json", detector_proof)
    save("stable_image_rank.json", stable_rank)
    save("finite_certificate.json", certificate)
    own_sources = [HERE / "solve.py", ROOT / "algorithms/discovery_core_20261205/exact_rank.py",
                   ROOT / "algorithms/discovery_core_20261205/exact_schur.cpp"]
    receipt = {"passed": True, "group": "Sp", "rank": rank, "weight": weight,
        "source_length": length, "source_only_inputs": native.source_inputs() + [
            {"path": str(path.relative_to(ROOT)), "sha256": native.sha256(path),
             "bytes": path.stat().st_size} for path in own_sources],
        "finite_dimensions": finite_dims, "stable_dimensions": stable_dims,
        "formal_generation": counts, "output_sha256": outputs, "stages": stages,
        "wall_ns": time.monotonic_ns() - start,
        "parent_cpu_ns": time.process_time_ns() - cpu,
        "child_cpu_seconds": resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime + resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
        "peak_parent_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "no_archived_target_input": True, "independent_verification_pending": True,
        "scope": "Complete classical fortuitous quotient at the exact registered native charges."}
    native.save_json(work / "receipt.json", receipt)
    print(json.dumps(certificate), flush=True)
    return certificate


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, required=True)
    parser.add_argument("--weight", type=int, nargs=5, required=True)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    args = parser.parse_args()
    try:
        solve(args.rank, tuple(args.weight), args.length, args.workdir)
    except BaseException:
        args.workdir.mkdir(parents=True, exist_ok=True)
        native.save_json(args.workdir / "failure.json", {"passed": False, "traceback": traceback.format_exc(),
            "rank": args.rank, "weight": args.weight, "length": args.length, "status": "unknown"})
        raise
