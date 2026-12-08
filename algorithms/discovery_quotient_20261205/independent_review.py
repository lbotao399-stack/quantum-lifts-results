#!/usr/bin/env python3
"""Independent complete native review of the generic relative-image quotient.

The producer is not imported. Native Q0 and raising are reconstructed with the
existing independent literal implementation. Exact ranks and original minors
are recomputed with dense FLINT on every independently found support component,
not by replaying the producer's primitive integral sparse eliminator.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import sys
import tarfile
import time

import numpy as np
from flint import fmpz, fmpz_mat, nmod_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
import sp3_verify as literal

CHARACTER_CHECK = ROOT / "algorithms/discovery_character_20261205/independent_check.py"
spec = importlib.util.spec_from_file_location("quotient_literal_character_review", CHARACTER_CHECK)
independent_characters = importlib.util.module_from_spec(spec)
spec.loader.exec_module(independent_characters)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    data = Path(path).read_bytes()
    if Path(path).suffix == ".gz":
        data = gzip.decompress(data)
    return json.loads(data)


def character_dimension(rank, weight, length):
    return {int(key): value for key, value in
            independent_characters.highest_dimension(rank, tuple(weight), length).items()}


def independent_support_components(rows):
    """Bipartite depth-first traversal, separately implemented from union-find."""
    sources = defaultdict(set)
    for i, row in enumerate(rows):
        for word, value in row.items():
            if value:
                sources[word].add(i)
    unseen = {i for i, row in enumerate(rows) if any(row.values())}
    answer = []
    while unseen:
        start = min(unseen)
        pending = [start]
        selected, target = set(), set()
        while pending:
            i = pending.pop()
            if i in selected:
                continue
            selected.add(i)
            unseen.discard(i)
            for word, value in rows[i].items():
                if value and word not in target:
                    target.add(word)
                    pending.extend(sources[word] - selected)
        answer.append((sorted(selected), sorted(target)))
    return answer


def complete_exact_rank(rows, selected_minor=None):
    """Exact rank of every component, plus literal original-minor determinant."""
    integral, _ = native.clear_rows(rows)
    words = sorted({word for row in integral for word, value in row.items() if value})
    rank = 0
    determinant = fmpz(1)
    component_receipts = []
    if selected_minor is not None:
        assert all(Fraction(value).denominator == 1 for row in rows for value in row.values())
        selected_rows, selected_columns = selected_minor["rows"], selected_minor["columns"]
        assert len(selected_rows) == len(set(selected_rows))
        assert len(selected_columns) == len(set(selected_columns))
        assert len(selected_rows) == len(selected_columns)
        assert all(0 <= i < len(rows) for i in selected_rows)
        assert all(0 <= i < len(words) for i in selected_columns)
    for source_indices, target_words in independent_support_components(integral):
        matrix = fmpz_mat([[integral[i].get(word, 0) for word in target_words]
                           for i in source_indices])
        current_rank = int(matrix.rank())
        rank += current_rank
        entry = {"rows": len(source_indices), "columns": len(target_words), "exact_rank": current_rank}
        if selected_minor is not None:
            source_set, target_set = set(source_indices), set(target_words)
            positions = [i for i, r in enumerate(selected_rows) if r in source_set]
            assert all(words[selected_columns[i]] in target_set for i in positions)
            chosen_rows = [selected_rows[i] for i in positions]
            chosen_words = [words[selected_columns[i]] for i in positions]
            assert len(chosen_rows) == current_rank
            minor = fmpz_mat([[integral[i].get(word, 0) for word in chosen_words]
                              for i in chosen_rows])
            value = minor.det() if chosen_rows else fmpz(1)
            assert value
            determinant *= value
            entry["original_minor_determinant"] = str(value)
        component_receipts.append(entry)
    if selected_minor is not None:
        assert selected_minor["completed"]
        assert rank == selected_minor["rank"] == len(selected_minor["rows"])
        assert determinant == fmpz(selected_minor["determinant"])
    return rank, component_receipts


def decoded_coefficients(rows, dimension):
    answer = []
    for row in rows:
        assert len({int(i) for i, _ in row}) == len(row)
        assert all(0 <= int(i) < dimension for i, _ in row)
        answer.append({int(i): Fraction(value) for i, value in row})
    return answer


def authenticate_sources(entries, snapshot_manifest):
    """Authenticate executed bytes; never substitute new bytes for old pins."""
    assert len({entry["path"] for entry in entries}) == len(entries)
    missing = []
    for entry in entries:
        relative = Path(entry["path"])
        assert not relative.is_absolute() and ".." not in relative.parts
        path = (ROOT / relative).resolve()
        assert path.is_relative_to(ROOT)
        if path.is_file() and sha(path) == entry["sha256"]:
            continue
        missing.append(entry)
    result = {"live_source_matches": len(entries)-len(missing), "archived_source_matches": []}
    if not missing:
        return result
    snapshot_manifest = Path(snapshot_manifest)
    manifest = load(snapshot_manifest)
    archive_name = manifest["archive"]
    assert Path(archive_name).name == archive_name
    archive_path = snapshot_manifest.parent / archive_name
    assert sha(archive_path) == manifest["archive_sha256"]
    with tarfile.open(archive_path, "r:gz") as archive:
        members = archive.getmembers()
        assert len({member.name for member in members}) == len(members)
        by_name = {member.name: member for member in members}
        for entry in missing:
            name, expected = entry["path"], entry["sha256"]
            assert manifest["file_sha256"][name] == expected
            member = by_name[name]
            assert member.isfile()
            contents = archive.extractfile(member).read()
            assert hashlib.sha256(contents).hexdigest() == expected
            assert len(contents) == entry["bytes"]
            result["archived_source_matches"].append({"path": name, "sha256": expected})
    result.update(manifest_sha256=sha(snapshot_manifest), archive_sha256=sha(archive_path))
    return result


def checked_bounded_zero(rows, proof, rank, length, degree, frame, work):
    primes = [entry["prime"] for entry in proof["checks"]]
    assert len(primes) == len(set(primes)), "CRT factors must be distinct primes"
    return literal.check_bounded_zero(rows, proof, rank, length, degree, frame, work)


def review(work, output, source_snapshot):
    start = time.monotonic_ns()
    work, output = Path(work), Path(output)
    certificate = load(work / "finite_certificate.json")
    assert certificate["passed"] and certificate["group"] == "Sp"
    rank, weight, length = certificate["rank"], tuple(certificate["weight"]), certificate["source_length"]
    assert rank >= 3 and len(weight) == 5 and min(weight) >= 0
    assert weight[0] >= weight[1] and weight[3:] == (0, 0)
    assert 0 <= length <= sum(weight)
    finite = {k: character_dimension(rank, weight, k) for k in (length, length+1)}
    stable = {k: character_dimension(max(k, 1), weight, k) for k in (length, length+1)}
    for k in finite:
        assert all(value <= stable[k].get(degree, 0) for degree, value in finite[k].items())
    checker_pins = {str(path.relative_to(ROOT)): sha(path) for path in
                    (Path(__file__), CHARACTER_CHECK, Path(literal.__file__),
                     ROOT / "algorithms/symplectic_independent_20261204/characters.py")}
    packet_hashes = {"finite_certificate.json": sha(work / "finite_certificate.json")}
    if not (work / "formal_complex.json.gz").exists():
        assert certificate["fortuitous_quotient_dimension"] == 0
        assert sum(finite[length].values()) == certificate["complete_source_dimension"]
        difference = sum(stable[length+1].values()) - sum(finite[length+1].values())
        assert difference == certificate["complete_outgoing_identity_dimension"]
        assert not sum(finite[length].values()) or not difference
        assert certificate["finite_dimensions"] == {str(k): {str(d): n for d, n in v.items()} for k, v in finite.items()}
        assert certificate["stable_dimensions"] == {str(k): {str(d): n for d, n in v.items()} for k, v in stable.items()}
        result = {"passed": True, "schema": "independent-relative-image-quotient-review-v1",
                  "method": "Independent literal-rim-strip complete characters and exact connecting-map zero bound",
                  "rank": rank, "weight": list(weight), "source_length": length,
                  "fortuitous_quotient_dimension": 0, "ordinary_cohomology_claim": None,
                  "packet_sha256": packet_hashes, "checker_source_sha256": checker_pins,
                  "wall_ns": time.monotonic_ns() - start}
        output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        return result

    receipt = load(work / "receipt.json")
    assert receipt["passed"] and receipt["no_archived_target_input"]
    assert (receipt["rank"], tuple(receipt["weight"]), receipt["source_length"]) == (rank, weight, length)
    for name, digest in receipt["output_sha256"].items():
        assert Path(name).name == name and sha(work/name) == digest
        packet_hashes[name] = digest
    packet_hashes["receipt.json"] = sha(work / "receipt.json")
    source_authentication = authenticate_sources(receipt["source_only_inputs"], source_snapshot)
    data = load(work / "formal_complex.json.gz")
    assert tuple(data["weight"]) == weight and data["native_order_unchanged"]
    formal = {int(k): literal.decode_rows(v) for k, v in data["bases"].items()}
    assert set(formal) == {length, length+1}
    images = literal.decode_rows(data["outgoing"])
    assert len(images) == len(formal[length])
    checked_words = 0
    for k, rows in formal.items():
        assert len(rows) == sum(stable[k].values())
        assert set(stable[k]) == {k-weight[2]}
        for row in rows:
            assert row
            for word in row:
                assert literal.canonical_literal(word) == (1, word)
                assert sum(map(len, word)) == k and native.nferm(word) == k-weight[2]
                actual = [0] * 5
                for trace in word:
                    for a, b, theta in trace:
                        assert a >= 0 and b >= 0 and a+b+len(theta) > 0
                        actual[0] += a
                        actual[1] += b
                        for index in theta:
                            actual[2+index] += 1
                assert actual == list(weight)
                checked_words += 1
            assert all(not literal.raising_literal(row, i) for i in (1, 2, 3))
        independent_rank, _ = complete_exact_rank(rows)
        assert independent_rank == len(rows)
    literal_images = [literal.q_literal(row) for row in formal[length]]
    assert literal_images == images
    assert all(not literal.q_literal(row) for row in literal_images)
    rank_record = load(work / "stable_image_rank.json")
    image_rank, exact_rank_checks = complete_exact_rank(images, rank_record)
    assert image_rank == certificate["stable_image_rank_over_Q"]

    frames = {int(k): literal.frame_value(v) for k, v in load(work / "native_frames.json.gz").items()}
    assert set(frames) == set(formal)
    lib = native.library(work, 2*rank, 1000003)
    evaluated_coordinates = 0
    for k, frame in frames.items():
        assert frame["degree"] == k-weight[2]
        assert frame["dimension"] == sum(finite[k].values())
        values = native.evaluate(formal[k], frame["degree"], frame["alphabet"], frame["samples"],
                                 rank, 1000003, lib, controls=True)
        selected = frame["minor_rows"]
        assert len(selected) == len(set(selected)) == frame["dimension"]
        determinant = int(nmod_mat(values[selected].tolist(), 1000003).det())
        assert determinant and determinant == frame["determinant"]
        evaluated_coordinates += int(values.size)

    quotient = load(work / "quotient.json.gz")
    coefficients = decoded_coefficients(quotient["source_relation_coefficients"], len(formal[length]))
    relations = [native.combine(formal[length], row) for row in coefficients]
    identity_proof = load(work / "identity_proof.json")
    free = identity_proof["independent_free_rows"]
    assert len(free) == len(set(free)) == len(relations) == len(formal[length])-sum(finite[length].values())
    assert len(relations) == certificate["complete_identity_dimension"]
    assert all(coefficients[i].get(free[j], 0) == int(i == j)
               for i in range(len(free)) for j in range(len(free)))
    crt_coordinates = 0
    if relations:
        crt_coordinates += checked_bounded_zero(relations, identity_proof, rank, length,
            frames[length]["degree"], frames[length], work)
    identity_images = [literal.q_literal(row) for row in relations]
    identity_rank, identity_rank_checks = complete_exact_rank(identity_images)
    assert identity_rank == certificate["identity_image_rank_over_Q"]
    representative_coefficients = decoded_coefficients(quotient["representative_coefficients"], len(formal[length]))
    representatives = literal.decode_rows(quotient["representatives"])
    assert representatives == [native.combine(formal[length], row) for row in representative_coefficients]
    defects = [literal.q_literal(row) for row in representatives]
    if representatives:
        crt_coordinates += checked_bounded_zero(defects, load(work / "representative_proof.json"),
            rank, length+1, frames[length+1]["degree"], frames[length+1], work)

    detector_words = [native.decoded(word) for word in quotient["detector_coordinate_words"]]
    assert len(detector_words) == len(set(detector_words))
    detectors = []
    for record in quotient["detectors"]:
        coefficients = decoded_coefficients([record["coefficients"]], len(detector_words))[0]
        detectors.append({detector_words[i]: value for i, value in coefficients.items()})
    assert len(detectors) == len(representatives)
    pairings = []
    for i, detector in enumerate(detectors):
        assert all(sum(detector.get(word, 0)*value for word, value in row.items()) == 0
                   for row in identity_images)
        row = [sum(detector.get(word, 0)*value for word, value in defect.items()) for defect in defects]
        assert row == [int(i == j) for j in range(len(defects))]
        pairings.append([str(value) for value in row])

    following = frames[length+1]
    selected_images = [images[i] for i in rank_record["rows"]]
    values = native.evaluate(selected_images, following["degree"], following["alphabet"],
                             following["samples"], rank, 1000003, lib, controls=True)
    minor = certificate["finite_image_minor"]
    determinant = int(nmod_mat(values[np.ix_(minor["rows"], minor["columns"])].tolist(), 1000003).det())
    assert determinant and determinant == minor["determinant"]
    assert len(minor["rows"]) == len(minor["columns"]) == minor["rank"]
    assert minor["rank"] == certificate["finite_image_rank_over_Q"]
    assert certificate["formal_source_dimension"] == len(formal[length])
    assert certificate["formal_outgoing_dimension"] == len(formal[length+1])
    assert certificate["finite_source_dimension"] == sum(finite[length].values())
    assert certificate["finite_outgoing_dimension"] == sum(finite[length+1].values())
    upper = image_rank - minor["rank"] - identity_rank
    assert upper == len(representatives) == certificate["fortuitous_quotient_dimension"]
    assert upper == certificate["exact_upper_bound"] == certificate["exact_dual_lower_bound"]
    assert certificate["stable_acyclicity_assumed"] is False
    assert certificate["predecessor_matrix_constructed"] is False
    assert certificate["ordinary_finite_cohomology_claim"] is None
    assert certificate["primitive_quotient_claim"] is None
    assert certificate["quantum_lift_claim"] is None
    assert certificate["novelty_claim"] is None and certificate["score_claim"] is None
    for path, value in checker_pins.items():
        assert sha(ROOT/path) == value
    result = {"passed": True, "schema": "independent-relative-image-quotient-review-v1",
              "rank": rank, "weight": list(weight), "source_length": length,
              "fortuitous_quotient_dimension": upper, "stable_image_rank_over_Q": image_rank,
              "identity_image_rank_over_Q": identity_rank, "finite_image_rank_over_Q": minor["rank"],
              "independent_literal_Q0_rows": len(images), "complete_weight_word_checks": checked_words,
              "complete_native_frame_coordinates": evaluated_coordinates,
              "complete_bounded_CRT_zero_coordinates": crt_coordinates,
              "stable_image_exact_rank_components": exact_rank_checks,
              "identity_image_exact_rank_components": identity_rank_checks,
              "complete_detector_pairings": pairings,
              "ordinary_finite_cohomology_claim": None, "primitive_quotient_claim": None,
              "quantum_lift_claim": None, "score_claim": None,
              "packet_sha256": packet_hashes, "checker_source_sha256": checker_pins,
              "executed_source_authentication": source_authentication,
              "independence": "Literal native Q0 and raising; literal rim-strip characters; independent support traversal and full FLINT rational ranks/original integer minors; fresh historical modular native matrix/exterior evaluation",
              "wall_ns": time.monotonic_ns()-start,
              "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--source-snapshot", type=Path,
                        default=HERE/"source_snapshots/executed_initial_sources.json")
    args = parser.parse_args()
    result = review(args.workdir, args.output or args.workdir/"verification.json", args.source_snapshot)
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ("packet_sha256", "checker_source_sha256", "stable_image_exact_rank_components", "identity_image_exact_rank_components")}, sort_keys=True))
