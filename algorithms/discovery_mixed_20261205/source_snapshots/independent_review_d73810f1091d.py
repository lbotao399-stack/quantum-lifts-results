#!/usr/bin/env python3
"""Independent complete review of coupled mixed-flavour fortuity packets.

The new producer and mixed frame implementation are never imported. The
checker reconstructs skeleton projections, all exterior-degree frame entries,
literal Q0 and raising equations, complete rim-strip characters and FLINT
rational ranks independently of the mixed producer.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import importlib.util
import json
import math
from pathlib import Path
import resource
import sys
import tarfile
import time

import numpy as np
from flint import fmpz, nmod_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD_REVIEW = ROOT / "algorithms/discovery_quotient_20261205/independent_review.py"
spec = importlib.util.spec_from_file_location("previous_complete_quotient_checker", OLD_REVIEW)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
native, literal = old.native, old.literal


def authenticate_sources(entries, snapshot):
    """Check the original executed bytes, including the new archive schema."""
    assert len({entry["path"] for entry in entries}) == len(entries)
    missing = []
    for entry in entries:
        relative = Path(entry["path"])
        assert not relative.is_absolute() and ".." not in relative.parts
        path = (ROOT / relative).resolve()
        assert path.is_relative_to(ROOT)
        if path.is_file() and old.sha(path) == entry["sha256"]:
            assert path.stat().st_size == entry["bytes"]
        else:
            missing.append(entry)
    result = {"live_source_matches": len(entries) - len(missing), "archived_source_matches": []}
    if not missing:
        return result
    assert snapshot is not None, "Changed executed sources require their authenticated archive"
    snapshot = Path(snapshot)
    manifest = old.load(snapshot)
    if "archive" in manifest:
        return old.authenticate_sources(entries, snapshot)
    assert manifest["schema"] == "mixed-initial-producer-snapshot-v1"
    archive_path = snapshot.with_suffix(".tar.gz")
    assert old.sha(archive_path) == manifest["archive_sha256"]
    with tarfile.open(archive_path, "r:gz") as archive:
        members = archive.getmembers()
        assert len({member.name for member in members}) == len(members)
        by_name = {member.name: member for member in members}
        for entry in missing:
            name = entry["path"]
            assert manifest["sources"][name] == entry["sha256"]
            member = by_name[name]
            assert member.isfile()
            contents = archive.extractfile(member).read()
            assert old.hashlib.sha256(contents).hexdigest() == entry["sha256"]
            assert len(contents) == entry["bytes"]
            result["archived_source_matches"].append({"path": name, "sha256": entry["sha256"]})
    result.update(manifest_sha256=old.sha(snapshot), archive_sha256=old.sha(archive_path))
    return result


def skeleton(word):
    return tuple(sorted((a + b, len(theta)) for trace in word for a, b, theta in trace))


def checked_frame(frame, formal, finite_dimensions, rank, length):
    """Authenticate the complete direct-sum coordinate construction."""
    assert "degree" not in frame, "A mixed frame must never carry a scalar exterior degree"
    assert frame["rank"] == rank and frame["prime"] == 1000003
    assert frame["dimension"] == sum(finite_dimensions.values())
    assert frame["formal_rows"] == len(formal)
    blocks = frame["samples"]["blocks"]
    keys, all_sources, all_basis, degree_dimensions = [], [], [], Counter()
    offset, determinant = 0, 1
    all_degrees = set()
    for block in blocks:
        key = tuple(tuple(pair) for pair in block["skeleton"])
        assert len(key) == length and tuple(sorted(key)) == key
        assert all(a >= 0 and 0 <= t <= 3 and a + t > 0 for a, t in key)
        keys.append(key)
        degree = sum((t + 1) % 2 for _, t in key)
        assert degree == block["degree"] and degree >= 0
        all_degrees.add(degree)
        sources = block["source_indices"]
        assert sources == sorted(set(sources))
        assert sources == [i for i, row in enumerate(formal)
                           if row and {skeleton(word) for word in row} == {key}]
        assert sources
        all_sources.extend(sources)
        dim = block["dimension"]
        assert 0 <= dim <= len(sources)
        assert not dim or degree <= 9
        degree_dimensions[degree] += dim
        assert block["rank"] == rank and block["prime"] == 1000003
        basis = block["minor_rows"]
        assert len(basis) == len(set(basis)) == dim
        assert all(0 <= i < len(sources) for i in basis)
        all_basis.extend(sources[i] for i in basis)
        determinant = determinant * block["determinant"] % 1000003
        if not dim:
            assert not block["samples"] and not basis and block["determinant"] == 1
            continue
        assert block["coordinate_offset"] == offset
        assert block["formal_rows"] == len(sources)
        letters = sorted({letter for i in sources for word in formal[i]
                          for trace in word for letter in trace})
        assert [(a, b, tuple(theta)) for a, b, theta in block["alphabet"]] == letters
        coordinate_count = 0
        for points, seed, columns in block["samples"]:
            assert isinstance(points, int) and points > 0 and isinstance(seed, int)
            assert len(columns) == len(set(columns))
            assert all(isinstance(c, int) and 0 <= c < points * (degree + 1) for c in columns)
            coordinate_count += len(columns)
        assert coordinate_count == dim
        offset += dim
    assert len(keys) == len(set(keys))
    assert sorted(all_sources) == list(range(len(formal)))
    assert all_basis == frame["minor_rows"]
    assert determinant == frame["determinant"] and determinant
    assert sorted(all_degrees) == frame["degrees"]
    assert {degree: dim for degree, dim in degree_dimensions.items() if dim} == finite_dimensions
    assert offset == frame["dimension"]
    return {"blocks": len(blocks), "degrees": sorted(all_degrees),
            "degree_dimensions": dict(sorted(degree_dimensions.items()))}


def evaluate(rows, frame, rank, prime, work):
    """Rebuild concatenated columns without importing the mixed evaluator."""
    blocks = frame["samples"]["blocks"]
    allowed = {tuple(tuple(pair) for pair in block["skeleton"]) for block in blocks}
    assert all(skeleton(word) in allowed for row in rows for word in row)
    values = np.zeros((len(rows), frame["dimension"]), dtype=np.int64)
    offset = 0
    lib = native.library(work, 2 * rank, prime)
    for block in blocks:
        key = tuple(tuple(pair) for pair in block["skeleton"])
        dim = block["dimension"]
        if not dim:
            continue
        degree = sum((t + 1) % 2 for _, t in key)
        assert degree == block["degree"]
        projected = [{word: coefficient for word, coefficient in row.items()
                      if skeleton(word) == key} for row in rows]
        assert all(native.nferm(word) == degree for row in projected for word in row)
        alphabet = [(a, b, tuple(theta)) for a, b, theta in block["alphabet"]]
        part = native.evaluate(projected, degree, alphabet, block["samples"],
                               rank, prime, lib, controls=True)
        assert part.shape == (len(rows), dim)
        values[:, offset:offset + dim] = part
        offset += dim
    assert offset == frame["dimension"]
    return values


def checked_zero(rows, proof, rank, length, frame, work):
    integral, denominators = native.clear_rows(rows)
    maximum_degree = max(frame["degrees"], default=0)
    bound = max((sum(abs(value) for value in row.values()) for row in integral), default=0)
    bound *= math.factorial(maximum_degree) * (4 * rank) ** length
    assert proof["passed"] and proof["integer_absolute_bound"] == bound
    assert proof["denominators"] == denominators
    assert proof["maximum_degree"] == maximum_degree and proof["degrees"] == frame["degrees"]
    primes = [check["prime"] for check in proof["checks"]]
    assert len(primes) == len(set(primes))
    modulus, coordinates = 1, 0
    for check in proof["checks"]:
        prime = check["prime"]
        assert fmpz(prime).is_prime()
        table = evaluate(integral, frame, rank, prime, work)
        assert not np.any(table)
        assert table.size == check["zero_coordinates"]
        modulus *= prime
        coordinates += int(table.size)
    assert modulus == proof["crt_modulus"] and modulus > 2 * bound
    return coordinates


def checked_modular_zero(work, certificate, images, rank_record, frames,
                         source_table, rank, length):
    """Global kernel solve, independent of the producer's blockwise solve."""
    proof = old.load(work / "modular_zero.json")
    prime = proof["prime"]
    assert prime == 1000003 and fmpz(prime).is_prime()
    assert proof["schema"] == "character-saturated-modular-zero-v1"
    assert proof["status"] == "proved-zero" and proof["fortuitous_dimension_claim"] == 0
    assert proof["positive_dimension_claim"] is False
    assert proof["rational_identities_reconstructed"] == 0
    source_frame = frames[length]
    basis = source_frame["minor_rows"]
    free = proof["identity_image_free_source_rows"]
    assert len(free) == len(set(free))
    assert set(free) == set(range(len(images))) - set(basis)
    assert len(free) == proof["complete_identity_dimension"] == certificate["complete_identity_dimension"]
    words = sorted({word for image in images for word in image})
    columns = proof["identity_image_literal_columns"]
    assert columns == rank_record["columns"]
    assert proof["stable_image_rank_over_Q"] == rank_record["rank"]
    assert int(rank_record["determinant"]) % prime
    if free:
        projected = [[int(image.get(words[j], 0)) % prime for j in columns] for image in images]
        selected = nmod_mat(len(basis), len(columns),
                            [projected[i][j] for i in basis for j in range(len(columns))], prime)
        remainder = nmod_mat(len(free), len(columns),
                             [projected[i][j] for i in free for j in range(len(columns))], prime)
        if basis:
            square = nmod_mat(source_table[basis].tolist(), prime)
            values = nmod_mat(source_table[free].tolist(), prime)
            solved = square.transpose().solve(values.transpose()).transpose()
            assert not any((solved * square - values).entries())
            identity_matrix = remainder - solved * selected
        else:
            assert source_table.shape[1] == 0
            identity_matrix = remainder
    else:
        identity_matrix = nmod_mat(0, len(columns), prime)
    recorded_blocks = proof["source_blocks"]
    assert len(recorded_blocks) == len(source_frame["samples"]["blocks"])
    expected_free = []
    for actual, block in zip(recorded_blocks, source_frame["samples"]["blocks"]):
        indices, local = block["source_indices"], block["minor_rows"]
        local_free = sorted(set(range(len(indices))) - set(local))
        expected_free.extend(indices[i] for i in local_free)
        assert actual == {"source_indices": indices, "basis_local_rows": local,
                          "free_local_rows": local_free, "dimension": block["dimension"],
                          "coordinate_offset": block["coordinate_offset"],
                          "determinant": block["determinant"]}
    assert free == expected_free

    def minor_check(matrix, minor):
        ii, jj = minor["rows"], minor["columns"]
        assert len(ii) == len(set(ii)) == len(jj) == len(set(jj)) == minor["rank"]
        assert all(0 <= i < matrix.nrows() for i in ii)
        assert all(0 <= j < matrix.ncols() for j in jj)
        square = nmod_mat(len(ii), len(jj), [matrix[i, j] for i in ii for j in jj], prime)
        determinant = int(square.det()) if ii else 1
        assert determinant and determinant == minor["determinant"]
        assert int(matrix.rref()[1]) == minor["rank"]
        return minor["rank"]

    identity_rank = minor_check(identity_matrix, proof["identity_image_minor"])
    values = evaluate([images[i] for i in rank_record["rows"]], frames[length + 1], rank, prime, work)
    finite_matrix = nmod_mat(values.shape[0], values.shape[1], values.ravel().tolist(), prime)
    finite_rank = minor_check(finite_matrix, proof["finite_image_minor"])
    assert proof["finite_image_minor"] == certificate["finite_image_minor"]
    assert finite_rank == proof["finite_image_rank_lower_bound"] == certificate["finite_image_rank_lower_bound"]
    assert identity_rank == proof["identity_image_rank_lower_bound"] == certificate["identity_image_rank_lower_bound"]
    assert rank_record["rank"] - finite_rank - identity_rank == 0
    assert proof["fortuitous_dimension_upper_bound"] == certificate["exact_upper_bound"] == 0
    assert certificate["exact_dual_lower_bound"] == certificate["fortuitous_quotient_dimension"] == 0
    assert certificate["rational_identities_reconstructed"] is False
    return {"finite_image_rank_over_Q": finite_rank, "identity_image_rank_over_Q": identity_rank,
            "ranks_saturated_by_zero_bound": True, "complete_modular_identity_rows": len(free),
            "modular_identity_image_coordinates": identity_matrix.nrows() * identity_matrix.ncols(),
            "modular_kernel_method": "One global complete source-frame kernel solve, not producer skeleton-local solves",
            "finite_image_native_coordinates": int(values.size)}


def review(work, output, source_snapshot=None):
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    work, output = Path(work), Path(output)
    certificate = old.load(work / "finite_certificate.json")
    assert certificate["passed"] and certificate["group"] == "Sp"
    rank, weight, length = certificate["rank"], tuple(certificate["weight"]), certificate["source_length"]
    assert rank >= 3 and len(weight) == 5 and min(weight) >= 0
    assert weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
    assert 0 <= length <= sum(weight)
    finite = {k: old.character_dimension(rank, weight, k) for k in (length, length + 1)}
    stable = {k: old.character_dimension(max(k, 1), weight, k) for k in (length, length + 1)}
    for k in finite:
        assert all(value <= stable[k].get(d, 0) for d, value in finite[k].items())
    pinned_paths = (Path(__file__), OLD_REVIEW, old.CHARACTER_CHECK, Path(literal.__file__),
                    Path(native.__file__), ROOT / "algorithms/symplectic_independent_20261204/characters.py")
    pins = {str(path.relative_to(ROOT)): old.sha(path) for path in pinned_paths}
    packet_hashes = {"finite_certificate.json": old.sha(work / "finite_certificate.json")}
    receipt = old.load(work / "receipt.json")
    assert receipt["passed"] and receipt["no_archived_target_input"]
    assert receipt["source_pins_checked_at_start_and_end"]
    assert (receipt["rank"], tuple(receipt["weight"]), receipt["source_length"]) == (rank, weight, length)
    assert receipt["finite_dimensions"] == {str(k): {str(d): n for d, n in v.items()} for k, v in finite.items()}
    assert receipt["stable_dimensions"] == {str(k): {str(d): n for d, n in v.items()} for k, v in stable.items()}
    for name, digest in receipt["output_sha256"].items():
        assert Path(name).name == name and old.sha(work / name) == digest
        packet_hashes[name] = digest
    assert receipt["output_sha256"]["finite_certificate.json"] == old.sha(work / "finite_certificate.json")
    packet_hashes["receipt.json"] = old.sha(work / "receipt.json")
    authentication = authenticate_sources(receipt["source_only_inputs"], source_snapshot)
    if not (work / "formal_complex.json.gz").exists():
        assert certificate["fortuitous_quotient_dimension"] == 0
        assert sum(finite[length].values()) == certificate["complete_source_dimension"]
        difference = sum(stable[length + 1].values()) - sum(finite[length + 1].values())
        assert difference == certificate["complete_outgoing_identity_dimension"]
        assert not sum(finite[length].values()) or not difference
        assert certificate["finite_dimensions"] == {str(k): {str(d): n for d, n in v.items()} for k, v in finite.items()}
        assert certificate["stable_dimensions"] == {str(k): {str(d): n for d, n in v.items()} for k, v in stable.items()}
        result = {"passed": True, "schema": "independent-mixed-quotient-review-v1",
                  "method": "Independent literal-rim-strip complete characters and exact connecting-map zero bound",
                  "rank": rank, "weight": list(weight), "source_length": length,
                  "fortuitous_quotient_dimension": 0, "ordinary_cohomology_claim": None,
                  "packet_sha256": packet_hashes, "checker_source_sha256": pins,
                  "executed_source_authentication": authentication,
                  "wall_ns": time.monotonic_ns() - start,
                  "parent_cpu_ns": time.process_time_ns() - cpu}
        output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        return result

    data = old.load(work / "formal_complex.json.gz")
    assert tuple(data["weight"]) == weight and data["native_order_unchanged"]
    formal = {int(k): literal.decode_rows(v) for k, v in data["bases"].items()}
    assert set(formal) == {length, length + 1}
    images = literal.decode_rows(data["outgoing"])
    assert len(images) == len(formal[length])
    word_checks, source_degrees = 0, {}
    for k, rows in formal.items():
        degree_counts, degrees = Counter(), []
        for row in rows:
            assert row and len({skeleton(word) for word in row}) == 1
            assert all(coefficient.denominator == 1 for coefficient in row.values())
            row_degrees = {native.nferm(word) for word in row}
            assert len(row_degrees) == 1
            degree = row_degrees.pop()
            degree_counts[degree] += 1
            degrees.append(degree)
            for word in row:
                assert literal.canonical_literal(word) == (1, word)
                assert sum(map(len, word)) == k
                actual = [0] * 5
                for trace in word:
                    for a, b, theta in trace:
                        assert a >= 0 and b >= 0 and a + b + len(theta) > 0
                        assert theta == tuple(sorted(set(theta))) and set(theta) <= {0, 1, 2}
                        actual[0] += a
                        actual[1] += b
                        for index in theta:
                            actual[2 + index] += 1
                assert actual == list(weight)
                word_checks += 1
            assert all(not literal.raising_literal(row, i) for i in (1, 2, 3))
        assert dict(degree_counts) == stable[k]
        assert degrees == data["basis_degrees"][str(k)]
        source_degrees[k] = degrees
        independence, _ = old.complete_exact_rank(rows)
        assert independence == len(rows) == sum(stable[k].values())
    literal_images = [literal.q_literal(row) for row in formal[length]]
    assert literal_images == images
    assert all(not literal.q_literal(row) for row in literal_images)
    couplings = Counter()
    for degree, image in zip(source_degrees[length], images):
        targets = {native.nferm(word) for word in image}
        assert targets <= {degree - 1, degree + 1}
        for target in targets:
            couplings[degree, target] += 1
    rank_record = old.load(work / "stable_image_rank.json")
    image_rank, rank_checks = old.complete_exact_rank(images, rank_record)
    assert image_rank == certificate["stable_image_rank_over_Q"]

    frames = {int(k): frame for k, frame in old.load(work / "native_frames.json.gz").items()}
    assert set(frames) == set(formal)
    coordinates, frame_checks = 0, {}
    source_table = None
    for k, frame in frames.items():
        frame_checks[k] = checked_frame(frame, formal[k], finite[k], rank, k)
        table = evaluate(formal[k], frame, rank, 1000003, work)
        selected = frame["minor_rows"]
        assert len(selected) == len(set(selected)) == frame["dimension"]
        determinant = int(nmod_mat(table[selected].tolist(), 1000003).det()) if selected else 1
        assert determinant and determinant == frame["determinant"]
        coordinates += int(table.size)
        if k == length:
            source_table = table

    if certificate.get("mode") == "modular-zero":
        checked = checked_modular_zero(work, certificate, images, rank_record, frames,
                                      source_table, rank, length)
        assert certificate["formal_source_dimension"] == len(formal[length])
        assert certificate["formal_outgoing_dimension"] == len(formal[length + 1])
        assert certificate["finite_source_dimension"] == sum(finite[length].values())
        assert certificate["finite_outgoing_dimension"] == sum(finite[length + 1].values())
        assert certificate["stable_acyclicity_assumed"] is False
        assert certificate["predecessor_matrix_constructed"] is False
        assert certificate["all_fermion_degrees_retained"] and certificate["differential_eliminated_jointly"]
        assert certificate["source_degrees"] == sorted(set(source_degrees[length]))
        assert certificate["outgoing_degrees"] == sorted(set(source_degrees[length + 1]))
        for key in ("ordinary_finite_cohomology_claim", "primitive_quotient_claim", "quantum_lift_claim", "novelty_claim", "score_claim"):
            assert certificate[key] is None
        for path, digest in pins.items():
            assert old.sha(ROOT / path) == digest
        result = {"passed": True, "schema": "independent-mixed-quotient-review-v1",
                  "mode": "modular-zero", "rank": rank, "weight": list(weight), "source_length": length,
                  "fortuitous_quotient_dimension": 0, "stable_image_rank_over_Q": image_rank, **checked,
                  "independent_literal_Q0_rows": len(images), "complete_weight_word_checks": word_checks,
                  "complete_native_frame_coordinates": coordinates,
                  "complete_bounded_CRT_zero_coordinates": 0,
                  "rational_identities_reconstructed": 0,
                  "exterior_degree_couplings": [{"source_degree": a, "target_degree": b, "nonzero_source_rows": n}
                                                 for (a, b), n in sorted(couplings.items())],
                  "complete_frame_checks": frame_checks,
                  "stable_image_exact_rank_components": rank_checks,
                  "ordinary_finite_cohomology_claim": None, "primitive_quotient_claim": None,
                  "quantum_lift_claim": None, "score_claim": None,
                  "packet_sha256": packet_hashes, "checker_source_sha256": pins,
                  "executed_source_authentication": authentication,
                  "independence": "Literal Q0/raising and rim-strip characters; independent skeleton assembly and exact FLINT ranks; one global modular identity kernel solve. Shared historical native evaluator with separate NumPy controls.",
                  "wall_ns": time.monotonic_ns() - start,
                  "parent_cpu_ns": time.process_time_ns() - cpu,
                  "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        return result

    quotient = old.load(work / "quotient.json.gz")
    coefficients = old.decoded_coefficients(quotient["source_relation_coefficients"], len(formal[length]))
    relations = [native.combine(formal[length], row) for row in coefficients]
    identity_proof = old.load(work / "identity_proof.json")
    free = identity_proof["independent_free_rows"]
    assert len(free) == len(set(free)) == len(relations) == len(formal[length]) - sum(finite[length].values())
    assert len(relations) == certificate["complete_identity_dimension"]
    assert all(0 <= index < len(formal[length]) for index in free)
    assert all(coefficients[i].get(free[j], 0) == int(i == j)
               for i in range(len(free)) for j in range(len(free)))
    crt_coordinates = checked_zero(relations, identity_proof, rank, length, frames[length], work) if relations else 0
    identity_images = [literal.q_literal(row) for row in relations]
    identity_rank, identity_checks = old.complete_exact_rank(identity_images)
    assert identity_rank == certificate["identity_image_rank_over_Q"]
    representative_coefficients = old.decoded_coefficients(quotient["representative_coefficients"], len(formal[length]))
    representatives = literal.decode_rows(quotient["representatives"])
    assert representatives == [native.combine(formal[length], row) for row in representative_coefficients]
    defects = [literal.q_literal(row) for row in representatives]
    if representatives:
        crt_coordinates += checked_zero(defects, old.load(work / "representative_proof.json"),
                                        rank, length + 1, frames[length + 1], work)
    words = [native.decoded(word) for word in quotient["detector_coordinate_words"]]
    assert len(words) == len(set(words))
    detectors = []
    for record in quotient["detectors"]:
        row = old.decoded_coefficients([record["coefficients"]], len(words))[0]
        detectors.append({words[i]: value for i, value in row.items()})
    assert len(detectors) == len(representatives)
    pairings = []
    for i, detector in enumerate(detectors):
        assert all(sum(detector.get(word, 0) * value for word, value in row.items()) == 0
                   for row in identity_images)
        pair = [sum(detector.get(word, 0) * value for word, value in defect.items()) for defect in defects]
        assert pair == [int(i == j) for j in range(len(defects))]
        pairings.append([str(value) for value in pair])

    values = evaluate([images[i] for i in rank_record["rows"]], frames[length + 1], rank, 1000003, work)
    minor = certificate["finite_image_minor"]
    assert len(minor["rows"]) == len(set(minor["rows"])) == minor["rank"]
    assert len(minor["columns"]) == len(set(minor["columns"])) == minor["rank"]
    assert all(0 <= i < values.shape[0] for i in minor["rows"])
    assert all(0 <= i < values.shape[1] for i in minor["columns"])
    determinant = int(nmod_mat(values[np.ix_(minor["rows"], minor["columns"])].tolist(), 1000003).det()) if minor["rank"] else 1
    assert determinant and determinant == minor["determinant"]
    assert minor["rank"] == certificate["finite_image_rank_over_Q"]
    assert certificate["formal_source_dimension"] == len(formal[length])
    assert certificate["formal_outgoing_dimension"] == len(formal[length + 1])
    assert certificate["finite_source_dimension"] == sum(finite[length].values())
    assert certificate["finite_outgoing_dimension"] == sum(finite[length + 1].values())
    upper = image_rank - minor["rank"] - identity_rank
    assert upper == len(representatives) == certificate["fortuitous_quotient_dimension"]
    assert upper == certificate["exact_upper_bound"] == certificate["exact_dual_lower_bound"]
    assert certificate["stable_acyclicity_assumed"] is False
    assert certificate["predecessor_matrix_constructed"] is False
    for key in ("ordinary_finite_cohomology_claim", "primitive_quotient_claim", "quantum_lift_claim", "novelty_claim", "score_claim"):
        assert certificate[key] is None
    for path, digest in pins.items():
        assert old.sha(ROOT / path) == digest
    result = {"passed": True, "schema": "independent-mixed-quotient-review-v1",
              "rank": rank, "weight": list(weight), "source_length": length,
              "fortuitous_quotient_dimension": upper,
              "stable_image_rank_over_Q": image_rank, "finite_image_rank_over_Q": minor["rank"],
              "identity_image_rank_over_Q": identity_rank,
              "independent_literal_Q0_rows": len(images), "complete_weight_word_checks": word_checks,
              "complete_native_frame_coordinates": coordinates,
              "complete_bounded_CRT_zero_coordinates": crt_coordinates,
              "exterior_degree_couplings": [{"source_degree": a, "target_degree": b, "nonzero_source_rows": n}
                                             for (a, b), n in sorted(couplings.items())],
              "complete_frame_checks": frame_checks,
              "stable_image_exact_rank_components": rank_checks,
              "identity_image_exact_rank_components": identity_checks,
              "complete_detector_pairings": pairings,
              "ordinary_finite_cohomology_claim": None, "primitive_quotient_claim": None,
              "quantum_lift_claim": None, "score_claim": None,
              "packet_sha256": packet_hashes, "checker_source_sha256": pins,
              "executed_source_authentication": authentication,
              "independence": "No mixed producer imported. Literal Q0 and raising; literal rim-strip characters; independent skeleton assembly and complete FLINT rational ranks/original minors. Historical native evaluator shared, with separate NumPy word controls.",
              "wall_ns": time.monotonic_ns() - start,
              "parent_cpu_ns": time.process_time_ns() - cpu,
              "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--source-snapshot", type=Path)
    args = parser.parse_args()
    result = review(args.workdir, args.output or args.workdir / "verification.json", args.source_snapshot)
    omit = {"packet_sha256", "checker_source_sha256", "stable_image_exact_rank_components", "identity_image_exact_rank_components"}
    print(json.dumps({key: value for key, value in result.items() if key not in omit}, sort_keys=True))
