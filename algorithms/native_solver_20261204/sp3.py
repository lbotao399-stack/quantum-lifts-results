#!/usr/bin/env python3
"""Generate a complete Sp fortuity quotient from group and native charges.

The known omega is an OUTPUT of elimination if the quotient is nonzero.
No archived representative, finite identity, frame, rank, or dual is read.
The same entry point handles the fixed unbounded-rank family N >= 3.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
import argparse
import gc
import json
import math
from pathlib import Path
import resource
import time
import traceback

import numpy as np
from flint import fmpq_mat, fmpz, fmpz_mat, nmod_mat

import sp3_native as native


BASE_PRIME = 1000003
SEEDS = {8: 2026120441, 9: 2026120451, 10: 2026120461}


def primes():
    prime = BASE_PRIME
    while True:
        if fmpz(prime).is_prime():
            yield prime
        prime += 2


def relation_residues(table, basis, prime, free=None, columns=None):
    """All row relations with the prescribed independent row minor."""
    if columns is None:
        columns = list(range(table.shape[1]))
    if free is None:
        free = sorted(set(range(len(table))) - set(basis))
    square = nmod_mat(table[np.ix_(basis, columns)].T.tolist(), prime)
    rhs = nmod_mat(table[np.ix_(free, columns)].T.tolist(), prime)
    solved = np.asarray(square.solve(rhs).tolist(), dtype=np.int64).T
    result = np.zeros((len(free), len(table)), dtype=np.int64)
    result[np.arange(len(free)), free] = 1
    result[:, basis] = -solved % prime
    assert not any((nmod_mat(result.tolist(), prime) * nmod_mat(table.tolist(), prime)).entries())
    return result, free


def crt_extend(old, modulus, new, prime):
    correction = ((new - old % prime) % prime * pow(modulus % prime, -1, prime)) % prime
    if modulus * prime < 2**63:
        return old + modulus * correction, modulus * prime
    return old.astype(object) + modulus * correction.astype(object), modulus * prime


def reconstruct_rows(residues, modulus):
    lookup = {int(value): native.rational_reconstruction(int(value), modulus)
              for value in np.unique(residues)}
    return [{int(index): lookup[int(row[index])] for index in np.flatnonzero(row)}
            for row in residues]


def certify_zero(rows, rank, length, degree, frame, workdir, *, label):
    """Exact zero on an injective complete frame, using a proved integer bound."""
    integral, denominators = native.clear_rows(rows)
    bound = native.polynomial_bound(integral, rank, length, degree)
    modulus, checks = 1, []
    if not any(integral):
        return {"passed": True, "label": label, "integer_absolute_bound": 0,
                "crt_modulus": 1, "checks": [], "rows": len(rows), "denominators": denominators}
    for prime in primes():
        lib = native.library(workdir, 2 * rank, prime)
        table = native.evaluate(integral, degree, frame["alphabet"], frame["samples"], rank, prime, lib,
                                controls=not checks)
        if np.any(table):
            return {"passed": False, "label": label, "failed_prime": prime,
                    "nonzero_residues": int(np.count_nonzero(table))}
        modulus *= prime
        checks.append({"prime": prime, "zero_coordinates": int(table.size)})
        if modulus > 2 * bound:
            return {"passed": True, "label": label, "integer_absolute_bound": bound,
                    "crt_modulus": modulus, "checks": checks, "rows": len(rows),
                    "denominators": denominators,
                    "complete_frame_dimension": frame["dimension"],
                    "complete_frame_minor": frame["determinant"],
                    "complete_frame_prime": frame["prime"]}
    raise AssertionError("unreachable")


def generated_relations(centre, evaluation, frame, rank, workdir):
    basis = frame["minor_rows"]
    if len(basis) == len(centre):
        return [], [], np.zeros((0, len(centre)), dtype=np.int64), {
            "passed": True, "label": "all finite source identities", "relation_dimension": 0,
            "formal_dimension": len(centre), "integer_absolute_bound": 0, "crt_modulus": 1,
            "complete_frame_dimension": frame["dimension"],
            "complete_frame_minor": frame["determinant"], "complete_frame_prime": frame["prime"],
            "independent_free_rows": [], "reconstruction_primes": [], "failed_reconstructions": []}
    residues, free = relation_residues(evaluation, basis, BASE_PRIME)
    accumulated, modulus, reconstruction_primes = residues, BASE_PRIME, [BASE_PRIME]
    failures = []
    for prime in primes():
        if prime != BASE_PRIME:
            lib = native.library(workdir, 2 * rank, prime)
            table = native.evaluate(centre, frame["degree"], frame["alphabet"], frame["samples"], rank, prime, lib)
            new, _ = relation_residues(table, basis, prime, free)
            accumulated, modulus = crt_extend(accumulated, modulus, new, prime)
            reconstruction_primes.append(prime)
        try:
            coefficients = reconstruct_rows(accumulated, modulus)
        except ValueError as error:
            failures.append({"modulus": modulus, "reason": str(error)})
            continue
        polynomials = [native.combine(centre, row) for row in coefficients]
        proof = certify_zero(polynomials, rank, 9, frame["degree"], frame, workdir,
                             label="all finite source identities")
        if not proof["passed"]:
            failures.append(proof)
            continue
        assert all(coefficients[i].get(free[j], 0) == int(i == j)
                   for i in range(len(free)) for j in range(len(free)))
        proof.update(reconstruction_primes=reconstruction_primes, failed_reconstructions=failures,
                     formal_dimension=len(centre), relation_dimension=len(free),
                     independent_free_rows=free)
        return coefficients, polynomials, residues, proof
    raise AssertionError("unreachable")


def candidate_free_indices(outgoing_images, outgoing_table, identity_images, prime):
    finite = native.rank_minor(outgoing_table, prime)
    relations, free = relation_residues(outgoing_table, finite["rows"], prime,
                                      columns=finite["columns"])
    # Every relation gives a potential finite cycle.  Eliminate the joint
    # complete finite-identity image, without supplying a candidate.
    qmatrix, words = native.sparse_matrix(outgoing_images)
    integral_identities, _ = native.clear_rows(identity_images)
    imatrix, _ = native.sparse_matrix(integral_identities, words)
    maximum_terms = int(np.max(np.diff(qmatrix.indptr), initial=0))
    maximum_coefficient = int(np.max(np.abs(qmatrix.data), initial=0))
    assert len(outgoing_images) * max(maximum_coefficient, 1) * (prime - 1) < 2**63
    defects = np.asarray(qmatrix.T @ relations.T).T % prime
    images = imatrix.toarray() % prime
    combined = np.vstack((images, defects))
    selected = native.pivots(nmod_mat(combined.T.tolist(), prime))
    fresh = [index - len(identity_images) for index in selected if index >= len(identity_images)]
    return finite, [free[index] for index in fresh], words


def generated_candidates(centre, qimages, selected, table, finite, free, following_frame, rank, workdir):
    if not free:
        return [], [], {"passed": True, "candidate_count": 0, "checks": []}
    residues, _ = relation_residues(table, finite["rows"], BASE_PRIME, free,
                                  columns=finite["columns"])
    accumulated, modulus = residues, BASE_PRIME
    reconstruction_primes, failures = [BASE_PRIME], []
    for prime in primes():
        if prime != BASE_PRIME:
            lib = native.library(workdir, 2 * rank, prime)
            table = native.evaluate([qimages[i] for i in selected], following_frame["degree"],
                following_frame["alphabet"], following_frame["samples"], rank, prime, lib)
            new, _ = relation_residues(table, finite["rows"], prime, free, columns=finite["columns"])
            accumulated, modulus = crt_extend(accumulated, modulus, new, prime)
            reconstruction_primes.append(prime)
        try:
            reduced_coefficients = reconstruct_rows(accumulated, modulus)
        except ValueError as error:
            failures.append({"modulus": modulus, "reason": str(error)})
            continue
        coefficients = [{selected[i]: value for i, value in row.items()} for row in reduced_coefficients]
        representatives = [native.combine(centre, row) for row in coefficients]
        defects = [native.q(row) for row in representatives]
        proof = certify_zero(defects, rank, 10, following_frame["degree"], following_frame, workdir,
                             label="all generated finite closed representatives")
        if not proof["passed"]:
            failures.append(proof)
            continue
        proof.update(reconstruction_primes=reconstruction_primes, failed_reconstructions=failures,
                     chosen_free_rows=free, candidate_count=len(representatives))
        return coefficients, representatives, proof
    raise AssertionError("unreachable")


def exact_detectors(identity_images, representatives):
    """Construct rational connecting-map duals, then check every identity."""
    defects = [native.q(row) for row in representatives]
    integer_identities, _ = native.clear_rows(identity_images)
    integer_defects, denominators = native.clear_rows(defects)
    matrix, words = native.sparse_matrix(integer_identities + integer_defects)
    array = matrix.toarray()
    identity_count = len(integer_identities)
    identities = array[:identity_count]
    identity_rank = int(fmpz_mat(identities.tolist()).rank()) if identity_count else 0
    info = native.rank_minor(identities, BASE_PRIME) if identity_count else {"rows": [], "rank": 0}
    assert identity_rank == info["rank"]
    if not representatives:
        return [], words, {"identity_image_rank_over_Q": identity_rank,
            "joint_identity_and_candidate_rank": identity_rank, "dual_columns": [],
            "all_exact_pairings_verified": True}
    selected = info["rows"] + list(range(identity_count, len(array)))
    reduced = array[selected]
    pivots = native.pivots(nmod_mat(reduced.tolist(), BASE_PRIME))
    assert len(pivots) == identity_rank + len(representatives)
    square = fmpq_mat(reduced[:, pivots].tolist())
    rhs = fmpq_mat(len(selected), len(representatives))
    for i, denominator in enumerate(denominators):
        rhs[identity_rank + i, i] = denominator
    solution = square.solve(rhs)
    detectors = []
    for j in range(len(representatives)):
        row = {pivots[i]: Fraction(str(solution[i, j])) for i in range(len(pivots)) if solution[i, j]}
        for values in identities:
            assert sum(coefficient * int(values[index]) for index, coefficient in row.items()) == 0
        pairings = [sum(coefficient * int(values[index]) for index, coefficient in row.items()) / denominator
                    for values, denominator in zip(array[identity_count:], denominators)]
        assert pairings == [Fraction(int(i == j)) for i in range(len(representatives))]
        detectors.append({"coefficients": [[index, str(coefficient)] for index, coefficient in sorted(row.items())],
                          "pairings": [str(value) for value in pairings],
                          "all_identity_pairings_zero": True})
    return detectors, words, {"identity_image_rank_over_Q": identity_rank,
        "joint_identity_and_candidate_rank": len(selected), "dual_columns": pivots,
        "all_exact_pairings_verified": True}


def solve(group, charges, requested_output, workdir, mode="optimized"):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    assert not any(workdir.iterdir()), "A complete run requires an empty task-specific workspace."
    assert group == "Sp" and mode in ("optimized", "baseline", "baseline-reduced")
    rank = int(charges["rank"])
    weight = tuple(charges["weight"])
    length = int(charges["length"])
    assert rank >= 3 and weight == (3, 3, 5, 0, 0) and length == 9
    assert requested_output == "complete-fortuity-quotient"
    stages, records = [], {}

    def checkpoint(name, **values):
        stages.append({"name": name, "wall_ns_from_start": time.monotonic_ns() - start_wall,
                       "cpu_ns_from_start": time.process_time_ns() - start_cpu, **values})
        native.save_json(workdir / "progress.json", {"stages": stages})
        print(json.dumps(stages[-1], sort_keys=True), flush=True)

    formal, counts, characters = {}, {}, {}
    native_rank = 5 if mode == "optimized" and rank >= 5 else rank
    stable_by_pieri = rank >= 5
    for degree_length in (8, 9, 10):
        rows, counts[degree_length] = native.highest_weights(weight, degree_length)
        assert len(rows) == 1
        degree, polynomials = next(iter(rows.items()))
        formal[degree_length] = polynomials
        characters[degree_length] = native.dimensions(weight, degree_length, native_rank)
        assert set(characters[degree_length]) == {degree}
        records[degree_length] = {"degree": degree, "dimension": characters[degree_length][degree]}
        if stable_by_pieri:
            assert 2 * native_rank >= degree_length
            assert len(polynomials) == characters[degree_length][degree]
        checkpoint("complete formal and character space", length=degree_length,
                   formal_dimension=len(polynomials), native_dimension=characters[degree_length][degree],
                   evaluated_rank=native_rank)
    parents, centre, following = formal[8], formal[9], formal[10]
    incoming, outgoing = [native.q(row) for row in parents], [native.q(row) for row in centre]
    assert all(not native.q(row) for row in incoming + outgoing)
    rank_mode = "optimized" if mode == "optimized" else "baseline"
    incoming_rank, incoming_sparse, incoming_words = native.formal_rank(incoming, BASE_PRIME, rank_mode)
    outgoing_rank, outgoing_sparse, outgoing_words = native.formal_rank(outgoing, BASE_PRIME, rank_mode)
    assert incoming_rank["rank"] + outgoing_rank["rank"] == len(centre), (
        "The exact-acyclic reduction is not applicable; no partial quotient may be reported.")
    # Nonzero modular minors give rational lower bounds.  Exact nilpotence
    # gives the opposite joint bound, proving both rational ranks and H_st=0.
    stable_certificate = {"dimension": len(centre), "incoming": incoming_rank,
        "outgoing": outgoing_rank, "exact_nilpotence_inputs": len(incoming) + len(outgoing),
        "stable_cohomology_dimension": 0, "prime": BASE_PRIME}
    checkpoint("complete formal acyclicity", incoming_rank=incoming_rank["rank"],
               outgoing_rank=outgoing_rank["rank"], dimension=len(centre))
    del incoming_sparse, outgoing_sparse
    gc.collect()

    lib = native.library(workdir, 2 * native_rank, BASE_PRIME)
    frames, evaluations = {}, {}
    for degree_length in (8, 9, 10):
        degree = records[degree_length]["degree"]
        alphabet = sorted({letter for content in native.contents(weight, degree_length) for letter in content})
        if mode == "optimized":
            from sp3_blocks import character_frame as block_character_frame
            table, frames[degree_length] = block_character_frame(formal[degree_length], weight,
                degree_length, degree, alphabet, native_rank, BASE_PRIME, lib, SEEDS[degree_length], native)
            assert frames[degree_length]["dimension"] == records[degree_length]["dimension"]
        else:
            table, frames[degree_length] = native.character_frame(formal[degree_length],
                records[degree_length]["dimension"], degree, alphabet, native_rank, BASE_PRIME, lib,
                SEEDS[degree_length])
        if degree_length == 9:
            evaluations[degree_length] = table
        checkpoint("complete native frame", length=degree_length, rank=native_rank,
                   dimension=frames[degree_length]["dimension"], determinant=frames[degree_length]["determinant"])

    finite_certificate, representatives, detectors, relation_coefficients = {}, [], [], []
    candidate_coefficients, detector_words = [], []
    identity_proof, candidate_proof, detector_proof = {}, {}, {}
    if stable_by_pieri:
        finite_certificate = {"cohomology_dimension": 0, "fortuitous_quotient_dimension": 0,
            "incoming_rank": incoming_rank["rank"], "outgoing_rank": outgoing_rank["rank"],
            "all_adjacent_identity_dimensions": {str(k): 0 for k in (8, 9, 10)},
            "complete_block_embedding": {"native_reference_rank": native_rank, "requested_rank": rank,
                "pieri_row_bound": 10, "requested_dimension_proof": "2N >= 10",
                "arbitrary_precision_rank_comparison": 2 * rank >= 10,
                "full_native_frames_regenerated": True},
            "universal_closed_image_equals_full_cohomology": True}
        checkpoint("complete stable-rank fortuity quotient", requested_rank=rank, quotient_dimension=0)
    else:
        relation_coefficients, relation_polynomials, _, identity_proof = generated_relations(
            centre, evaluations[9], frames[9], rank, workdir)
        identity_images = [native.q(row) for row in relation_polynomials]
        checkpoint("all rational finite identities", count=len(relation_coefficients),
                   exact_crt_modulus=identity_proof["crt_modulus"])
        selected = outgoing_rank["rows"]
        if mode == "baseline":
            all_outgoing = native.evaluate(outgoing, frames[10]["degree"], frames[10]["alphabet"],
                frames[10]["samples"], rank, BASE_PRIME, lib)
            outgoing_table = all_outgoing[selected]
            incoming_table = native.evaluate(incoming, frames[9]["degree"], frames[9]["alphabet"],
                frames[9]["samples"], rank, BASE_PRIME, lib)
            finite_certificate["direct_incoming_minor"] = native.rank_minor(incoming_table, BASE_PRIME)
        else:
            outgoing_table = native.evaluate([outgoing[i] for i in selected], frames[10]["degree"],
                frames[10]["alphabet"], frames[10]["samples"], rank, BASE_PRIME, lib)
            if mode == "baseline-reduced":
                incoming_table = native.evaluate([incoming[i] for i in incoming_rank["rows"]],
                    frames[9]["degree"], frames[9]["alphabet"], frames[9]["samples"], rank, BASE_PRIME, lib)
                finite_certificate["direct_incoming_minor"] = native.rank_minor(incoming_table, BASE_PRIME)
        finite, free, _ = candidate_free_indices([outgoing[i] for i in selected], outgoing_table,
                                               identity_images, BASE_PRIME)
        candidate_coefficients, representatives, candidate_proof = generated_candidates(
            centre, outgoing, selected, outgoing_table, finite, free, frames[10], rank, workdir)
        checkpoint("candidate-free exact representative construction", representatives=len(representatives),
                   finite_outgoing_rank_lower_bound=finite["rank"])
        detectors, detector_words, detector_proof = exact_detectors(identity_images, representatives)
        identity_rank = detector_proof["identity_image_rank_over_Q"]
        relation_dimension = len(relation_coefficients)
        finite_incoming_rank = incoming_rank["rank"] - (relation_dimension - identity_rank)
        upper = frames[9]["dimension"] - finite_incoming_rank - finite["rank"]
        assert upper == len(representatives)
        if mode.startswith("baseline"):
            assert finite_certificate["direct_incoming_minor"]["rank"] == finite_incoming_rank
        finite_certificate.update(cohomology_dimension=upper, fortuitous_quotient_dimension=upper,
            incoming_rank=finite_incoming_rank, outgoing_rank=finite["rank"],
            outgoing_minor=finite, finite_relation_dimension=relation_dimension,
            finite_identity_image_rank=identity_rank, universal_closed_image_dimension=0,
            exact_finite_upper_bound=upper, exact_dual_lower_bound=len(representatives),
            full_incoming_coverage="The complete formal predecessor image equals the formal kernel; quotient its full intersection with the certified finite-identity space.")
        checkpoint("complete rational fortuity quotient and detectors", quotient_dimension=upper,
                   identity_image_rank=identity_rank, incoming_rank=finite_incoming_rank)

    outputs = {}
    outputs["formal_complex.json.gz"] = native.save_json(workdir / "formal_complex.json.gz", {
        "weight": weight, "native_order_unchanged": True,
        "bases": {str(k): native.export_rows(value) for k, value in formal.items()},
        "incoming": native.export_rows(incoming), "outgoing": native.export_rows(outgoing)})
    outputs["native_frames.json.gz"] = native.save_json(workdir / "native_frames.json.gz", frames)
    outputs["quotient.json.gz"] = native.save_json(workdir / "quotient.json.gz", {
        "source_relation_coefficients": [[[i, str(c)] for i, c in sorted(row.items())] for row in relation_coefficients],
        "representative_coefficients": [[[i, str(c)] for i, c in sorted(row.items())] for row in candidate_coefficients],
        "representatives": native.export_rows(representatives),
        "detector_coordinate_words": [native.encoded(word) for word in detector_words], "detectors": detectors})
    outputs["stable_certificate.json"] = native.save_json(workdir / "stable_certificate.json", stable_certificate)
    outputs["identity_proof.json"] = native.save_json(workdir / "identity_proof.json", identity_proof)
    outputs["representative_proof.json"] = native.save_json(workdir / "representative_proof.json", candidate_proof)
    outputs["detector_proof.json"] = native.save_json(workdir / "detector_proof.json", detector_proof)
    outputs["finite_certificate.json"] = native.save_json(workdir / "finite_certificate.json", finite_certificate)
    checkpoint("complete certificate serialization", output_files=len(outputs))
    usage = resource.getrusage(resource.RUSAGE_SELF)
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {"passed": True, "group": group, "rank": rank, "weight": weight,
        "centre_length": length, "all_adjacent_lengths": [8, 9, 10], "level": 28,
        "requested_output": requested_output, "coefficient_field": "Q", "mode": mode,
        "native_evaluated_rank": native_rank, "source_only_inputs": native.source_inputs() + [
            {"path": str(path.resolve().relative_to(native.ROOT)), "sha256": native.sha256(path),
             "bytes": path.stat().st_size} for path in [Path(__file__), Path(__file__).with_name("sp3_verify.py"),
                                                       Path(__file__).with_name("sp3_blocks.py")]],
        "characters": characters, "formal_generation": counts,
        "finite_certificate": finite_certificate, "output_sha256": outputs,
        "stages": stages, "wall_ns": time.monotonic_ns() - start_wall,
        "parent_process_cpu_ns": time.process_time_ns() - start_cpu,
        "completed_child_cpu_seconds": children.ru_utime + children.ru_stime,
        "ru_maxrss_kib_not_aggregate": usage.ru_maxrss,
        "native_algebraic_scope": "Full Taylor-letter highest-weight block with every derivative distribution and finite-colour relation. Formal Q0 fortuity; no new state discovery, positive quantum differential or physical protection is claimed.",
        "no_archived_target_inputs": True}
    native.save_json(workdir / "receipt.json", receipt)
    print(json.dumps({"passed": True, "rank": rank, "quotient_dimension": finite_certificate["fortuitous_quotient_dimension"],
                      "wall_ns": receipt["wall_ns"], "receipt": str(workdir / "receipt.json")}), flush=True)
    return receipt


def run_complete(group, charges, requested_output, workdir, mode="optimized"):
    """One measured process includes generation and decisive verification."""
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    try:
        receipt = solve(group, charges, requested_output, workdir, mode)
        from sp3_verify import verify
        verification = verify(workdir)
        assert verification["passed"]
        children = resource.getrusage(resource.RUSAGE_CHILDREN)
        result = {"passed": True, "group": group, "charges": charges, "mode": mode,
            "requested_output": requested_output,
            "fortuitous_quotient_dimension": verification["quotient_dimension"],
            "wall_ns": time.monotonic_ns() - start_wall,
            "parent_process_cpu_ns": time.process_time_ns() - start_cpu,
            "completed_child_cpu_seconds": children.ru_utime + children.ru_stime,
            "generator_receipt_sha256": native.sha256(Path(workdir) / "receipt.json"),
            "verification_sha256": native.sha256(Path(workdir) / "verification.json"),
            "generation_and_decisive_verification_included": True}
        native.save_json(Path(workdir) / "complete_run.json", result)
        return result
    except Exception as error:
        path = Path(workdir)
        path.mkdir(parents=True, exist_ok=True)
        native.save_json(path / "failure.json", {"passed": False, "group": group, "charges": charges,
            "mode": mode, "error": repr(error), "traceback": traceback.format_exc(),
            "wall_ns": time.monotonic_ns() - start_wall,
            "parent_process_cpu_ns": time.process_time_ns() - start_cpu})
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, required=True)
    parser.add_argument("--weight", type=int, nargs=5, default=(3, 3, 5, 0, 0))
    parser.add_argument("--length", type=int, default=9)
    parser.add_argument("--output", choices=("complete-fortuity-quotient",), default="complete-fortuity-quotient")
    parser.add_argument("--mode", choices=("optimized", "baseline", "baseline-reduced"), default="optimized")
    parser.add_argument("--workdir", type=Path, required=True)
    args = parser.parse_args()
    run_complete("Sp", {"rank": args.rank, "weight": args.weight, "length": args.length},
                 args.output, args.workdir, args.mode)
