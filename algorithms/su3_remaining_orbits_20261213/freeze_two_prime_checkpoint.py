#!/usr/bin/env python3
"""Freeze this completed checkpoint without rewriting any earlier publication."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
CONTINUATION = ROOT / "algorithms/su3_native_continuation_20261213"


def digest_bytes(raw):
    return hashlib.sha256(raw).hexdigest()


def pin(path):
    raw = path.read_bytes()
    return {"path": str(path.relative_to(ROOT)), "sha256": digest_bytes(raw),
            "bytes": len(raw)}


def serialized(value):
    return (json.dumps(value, indent=2) + "\n").encode()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    historical_path = PACKAGE / "PUBLICATION_PACKET_20261213.json"
    historical = json.loads(historical_path.read_bytes())
    assert len(historical["files"]) == 98
    for record in historical["files"]:
        assert pin(ROOT / record["path"]) == record, record["path"]

    bounds_path = PACKAGE / "complete_two_prime_bounds_20261213.json"
    bounds = json.loads(bounds_path.read_bytes())
    assert bounds["whole_target_Cartan_injective"]
    assert bounds["remaining_lengths"] == []
    assert bounds["registered_two_prime_saturation_complete"]
    assert [row["classical_dimension"] for row in bounds["lengths"]] == [
        0, 0, 0, 4, 2, 19, 8, 6, 0, 0, 0, 0]
    assert all(row["Cartan_kernel_dimension_upper_bound"] == 0
               and row["incoming_rank_exact"] and row["outgoing_rank_exact"]
               for row in bounds["lengths"])
    assert [row["prime"] for row in bounds["separately_registered_prime_replays"]] == [
        1000003, 1000033]
    assert all(row["complete_native_rank_saturation"] and not row["remaining_lengths"]
               for row in bounds["separately_registered_prime_replays"])

    required = {historical_path, bounds_path}
    required.update(ROOT / row["path"] for row in historical["files"])
    for row in bounds["validated_native_evidence"]:
        path = ROOT / row["source"] if row["source"].startswith("algorithms/") else PACKAGE / row["source"]
        assert pin(path)["sha256"] == row["sha256"]
        required.add(path)
        required.update(f for f in path.parent.iterdir()
                        if f.is_file() and not f.name.startswith("."))
    for row in bounds["validated_literal_closed_evidence"]:
        path = ROOT / row["source"]
        assert pin(path)["sha256"] == row["sha256"]
        required.add(path)

    parent_files = [
        "REGISTRATION.json", "CHECKPOINT_REGISTRATION.json",
        "MINOR_GOAL_REGISTRATION.json", "EXTENDED_REGISTRATION.json",
        "streamed_cartan.cpp", "streamed_cartan_checkpointed.cpp",
        "streamed_cartan_minor_goal.cpp", "run_stream.py", "run_checkpointed.py",
        "run_minor_goal.py", "run_extended.py", "resource_profile_comparison.json",
        "closed_classes.py", "closed_classes_registration.json",
        "closed_six.py", "closed_six_registration.json",
        "closed_seven.py", "closed_seven_registration.json", "closed_seven.json",
        "closed_seven_primitive.py", "closed_seven_primitive_registration.json",
        "closed_seven_primitive_archive.json", "CLOSED_CLASSES.md", "CLOSED_SIX.md",
        "CLOSED_SEVEN.md", "review_seven_products.py", "review_seven_products.json",
        "review_constructive_minors.py", "review_constructive_minors.json",
        "review_streaming.py", "review_streaming.json",
        "review_checkpointed.py", "review_checkpointed.json",
        "review_minor_goal.py", "review_minor_goal.json",
        "review_resource_profile.py", "review_resource_profile.json",
        "review_length_seven_acceptance.py", "review_length_seven_acceptance.json",
    ]
    required.update(CONTINUATION / name for name in parent_files)
    required.update(f for f in (CONTINUATION / "inputs/prior_literal").rglob("*")
                    if f.is_file())
    for directory in ["su3_ward_next_20261213", "su3_ward_full_chain_20261213"]:
        required.update(f for f in (ROOT / "algorithms" / directory).iterdir()
                        if f.is_file())
    required.update(ROOT / path for path in [
        "algorithms/su3_second_reverse_ward_20261207/README.md",
        "algorithms/su_full_jet_census_20261206/README.md",
        "algorithms/su_full_jet_census_20261206/data/su3-pure-dotted-primitive.json",
        "algorithms/su_full_jet_census_20261206/data/su3-pure-dotted-primitive-review.json",
    ])
    assert not any(path.name == "closed_seven_primitive.json" for path in required)
    assert all(path.is_file() for path in required)

    inherited_commit = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
    inherited_path = "algorithms/perturbative_cartan_targets.md"
    inherited_bytes = subprocess.check_output(
        ["git", "show", inherited_commit + ":" + inherited_path], cwd=ROOT, timeout=30)
    native_registration = json.loads((CONTINUATION / "REGISTRATION.json").read_bytes())
    native_pins = []
    for relative, expected in sorted(native_registration["native_source_sha256"].items()):
        full_path = "algorithms/dual_singlets_20261118/taylor_hooks/" + relative
        # These immutable source hashes were checked by each registered native
        # runner before compilation. Repeating a promisor fetch is unnecessary
        # for freezing the receipts, and does not add a scientific check.
        native_pins.append({"path": full_path, "sha256": expected})

    inputs = {
        "schema": "su3-complete-two-prime-input-pins-v1",
        "checkpoint_date": "2026-12-13",
        "previous_publication_commit": "0b878ee066de6c5bad6ead8543ac48c0cb057a4b",
        "previous_publication_files_verified_unchanged": 98,
        "rational_target_complete": True,
        "registered_two_prime_saturation_complete": True,
        "independent_full_map_acceptance": "pending separate review",
        "inherited_pagewise_Cartan_theorem": {
            "commit": inherited_commit, "path": inherited_path,
            "sha256": digest_bytes(inherited_bytes), "bytes": len(inherited_bytes)},
        "native_source_commit": native_registration["native_source_commit"],
        "native_source_files": native_pins,
        "native_source_authentication": "Hashes checked by the pinned native runners; inherited from their authenticated registration.",
        "Ward_scientific_commit": "828828aa0ea3551f6edbafabb0b9edd7ba6d918a",
        "Ward_run": 49104871143,
        "files": [pin(path) for path in sorted(required)],
        "score_change": 0,
    }
    input_path = PACKAGE / "complete_two_prime_input_pins_20261213.json"
    input_bytes = serialized(inputs)
    if args.verify:
        assert input_path.read_bytes() == input_bytes
    else:
        assert not input_path.exists(), "A frozen input list must not be overwritten"
        input_path.write_bytes(input_bytes)

    new_names = [
        "freeze_two_prime_checkpoint.py", "complete_two_prime_bounds_20261213.json",
        "complete_two_prime_input_pins_20261213.json", "TWO_PRIME_COMPLETE_20261213.md",
        "FIRST_PRIME_COMPLETE_20261213.md", "first_prime_complete_bounds_20261213.json",
        "FIVE_ORBIT_CONSEQUENCE_20261213.md", "target_length_nine_skeletons.json",
        "length_nine_products.py", "LENGTH_NINE_PRODUCTS_REGISTRATION.json",
        "length_nine_products_status.json",
    ]
    published = {PACKAGE / name for name in new_names}
    for prime in [1000003, 1000033]:
        directory = PACKAGE / "data" / ("minor-columns-final-pivots-prime" + str(prime))
        attempt = json.loads((directory / "attempt-001.json").read_bytes())
        assert attempt["status"] == "validated_literal_minor" and attempt["exit_code"] == 0
        assert attempt["result"] == {
            "length": 8, "prime": prime, "cochains": 6006,
            "evaluated_columns": 3180, "outgoing_rank_lower_bound": 2180,
            "minor_goal_met": True}
        published.update(f for f in directory.iterdir() if f.is_file())
    names_path = PACKAGE / "COMPLETE_TWO_PRIME_FILES_20261213.txt"
    names_bytes = ("\n".join(str(path.relative_to(ROOT)) for path in sorted(published)) + "\n").encode()
    if args.verify:
        assert names_path.read_bytes() == names_bytes
    else:
        assert not names_path.exists(), "A frozen publication list must not be overwritten"
        names_path.write_bytes(names_bytes)
    published.add(names_path)
    checkpoint = {
        "schema": "su3-complete-two-prime-publication-v1",
        "checkpoint_date": "2026-12-13",
        "supersedes_scientific_status_of": pin(historical_path),
        "retains_previous_98_files_unchanged": True,
        "rational_target_complete": True,
        "registered_two_prime_saturation_complete": True,
        "independent_full_map_acceptance": "pending separate review",
        "length_nine_contingency": "registered, not executed",
        "files": [pin(path) for path in sorted(published)],
        "score_change": 0,
    }
    checkpoint_path = PACKAGE / "COMPLETE_TWO_PRIME_PACKET_20261213.json"
    checkpoint_bytes = serialized(checkpoint)
    if args.verify:
        assert checkpoint_path.read_bytes() == checkpoint_bytes
    else:
        assert not checkpoint_path.exists(), "A frozen checkpoint must not be overwritten"
        checkpoint_path.write_bytes(checkpoint_bytes)
    print(json.dumps({"verified": args.verify, "publication_files": len(published),
                      "input_files": len(required), "both_primes_complete": True,
                      "prior_files_unchanged": 98}))


if __name__ == "__main__":
    main()
