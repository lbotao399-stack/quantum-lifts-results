#!/usr/bin/env python3
"""Independently certify the new 116th full identity-image direction.

The 115 previously independently reconstructed columns are reused only after
authenticating their published archive and proving exact equality of all
recipes and all 44,160 functionals. The new column is rebuilt in ordinary
native tuples over integers and independently modulo the good prime.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import verify_exact_identity_action as independent

ROOT = independent.ROOT
sys.path.insert(0, str(ROOT / "algorithms/sp4_incoming_20261204"))
from verify_packed_ranks import project


def native_json(row):
    return [[str(coefficient), word] for word, coefficient in sorted(row.items())]


def main(old_work, packet_path, output):
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    archive_directory = ROOT / "algorithms/sp4_incoming_20261204"
    manifest_path = archive_directory / "FROZEN_INPUTS_ARCHIVE.json"
    manifest = json.loads(manifest_path.read_text())
    combined = hashlib.sha256()
    total = 0
    for part in manifest["parts"]:
        path = archive_directory / part["path"]
        raw = path.read_bytes()
        assert len(raw) == part["bytes"] and hashlib.sha256(raw).hexdigest() == part["sha256"]
        combined.update(raw); total += len(raw)
    assert combined.hexdigest() == manifest["sha256"] and total == manifest["bytes"]
    members = {entry["path"]: entry for entry in manifest["members"]}
    for name in ("packed-rank-Y11.json", "independent-packed-Y11.json"):
        path = old_work / name
        assert path.stat().st_size == members[name]["bytes"]
        assert independent.sha(path) == members[name]["sha256"]
    old = json.loads((old_work / "packed-rank-Y11.json").read_text())
    old_review = json.loads((old_work / "independent-packed-Y11.json").read_text())
    assert old_review["passed"] and old_review["certified_rank_lower_bound"] == 115
    assert old_review["source_sha256"] == independent.sha(old_work / "packed-rank-Y11.json")
    assert old_review["verifier_sha256"] == independent.sha(archive_directory / "verify_packed_ranks.py")
    assert len(old_review["rows"]) == len(old["rows"]) == 115
    assert old_review["original_source_pins"] == old["original_source_pins"]
    for path, value in old["original_source_pins"].items():
        assert independent.sha(ROOT / path) == value

    packet = json.loads(packet_path.read_text())
    assert packet["prime"] == independent.P and tuple(packet["weight"]) == independent.WEIGHT
    assert packet["length"] == 11 and packet["rank_lower_bound"] == 116
    assert packet["inherited_archive_sha256"] == manifest["sha256"]
    assert len(packet["rows"]) == len(packet["selected_recipes"]) == 116
    assert all(len(row) == 384 for row in packet["rows"])
    assert packet["native_pins"] == old["original_source_pins"]
    assert packet["rows"][:115] == old["rows"]
    for current, previous in zip(packet["selected_recipes"][:115], old["selected_recipes"]):
        assert current["letters"] == previous["letters"] and current["pattern"] == previous["pattern"]
    old_columns = old["minor"]["columns"]
    old_determinant = independent.determinant([[row[j] for j in old_columns] for row in old["rows"]])
    assert old_determinant == old["minor"]["determinant"] == old_review["minor"]["determinant"]
    assert old_determinant

    recipe = packet["selected_recipes"][-1]
    letters = tuple(independent.LETTERS[code] for code in recipe["letters"])
    assert len(letters) == 11
    assert tuple(sum(k in theta for _, _, theta in letters) for k in range(3)) == (8, 3, 3)
    raw = independent.relation(letters, 4, recipe["pattern"], independent.canonical_literal)
    source = independent.highest(raw, independent.WEIGHT)
    image = independent.q_literal(source)
    assert not independent.q_literal(image)
    source_mod = project({word: coefficient % independent.P for word, coefficient in raw.items()
                          if coefficient % independent.P})
    image_mod = {word: coefficient % independent.P for word, coefficient in independent.q_literal(source_mod).items()
                 if coefficient % independent.P}
    values = independent.features(image_mod, independent.IMAGE_DOMAIN, 384)
    assert [x % independent.P for x in values] == packet["rows"][-1]
    exact_reduced = {word: coefficient % independent.P for word, coefficient in source.items()
                     if coefficient % independent.P}
    assert exact_reduced and set(exact_reduced) == set(source_mod)
    first_word = min(source_mod)
    scale = exact_reduced[first_word] * pow(source_mod[first_word], -1, independent.P) % independent.P
    assert exact_reduced == {word: coefficient * scale % independent.P for word, coefficient in source_mod.items()}
    assert {word: coefficient % independent.P for word, coefficient in image.items() if coefficient % independent.P} == {
        word: coefficient * scale % independent.P for word, coefficient in image_mod.items()}
    exact_values = independent.features(image, independent.IMAGE_DOMAIN, 384)
    assert [x % independent.P for x in exact_values] == [x * scale % independent.P for x in packet["rows"][-1]]

    columns = packet["minor"]["columns"]
    assert len(columns) == len(set(columns)) == 116
    actual = independent.determinant([[row[j] for j in columns] for row in packet["rows"]])
    assert actual == packet["minor"]["determinant"] and actual
    exact_output = output.parent / "new-boundary-independent-exact.json.gz"
    exported = {"weight": independent.WEIGHT, "source": native_json(source), "image": native_json(image),
                "source_digest": independent.polynomial_digest(source), "image_digest": independent.polynomial_digest(image),
                "integer_modular_scale": scale}
    exact_output.write_bytes(gzip.compress((json.dumps(exported, separators=(",", ":")) + "\n").encode(), mtime=0))
    result = {
        "schema": "independent-complete-Sp4-identity-image-extension-v1", "passed": True,
        "source_packet_sha256": independent.sha(packet_path), "verifier_sha256": independent.sha(__file__),
        "independent_helper_sha256": independent.sha(Path(independent.__file__)),
        "archive_manifest_sha256": independent.sha(manifest_path), "archive_sha256": manifest["sha256"],
        "inherited_independent_receipt_sha256": independent.sha(old_work / "independent-packed-Y11.json"),
        "inherited_rank115_input_sha256": independent.sha(old_work / "packed-rank-Y11.json"),
        "native_pins": old["original_source_pins"],
        "inherited_columns_reused": 115, "inherited_full_image_coordinates": old_review["full_image_coordinates"],
        "all_inherited_mathematical_recipes_matched": True, "all_inherited_functionals_matched": 115 * 384,
        "new_column_recipe": recipe, "new_exact_source_terms": len(source), "new_exact_image_terms": len(image),
        "new_source_digest": independent.polynomial_digest(source), "new_image_digest": independent.polynomial_digest(image),
        "new_source_exact_highest_equations": True, "new_full_exact_differential_reconstructed": True,
        "new_exact_nilpotence": True, "new_modular_functionals_matched": 384,
        "integer_modular_scale": scale, "integer_modular_source_and_image_full_coefficient_match": True,
        "new_exact_packet_sha256": independent.sha(exact_output),
        "old_minor": {"order": 115, "prime": independent.P, "determinant": old_determinant},
        "minor": {"order": 116, "prime": independent.P, "determinant": actual,
                  "method": "independent standard-library Gaussian elimination"},
        "rational_rank_lower_bound": 116,
        "rationality_basis": "Literal rank-four Pfaffian identities and exact highest projector; all projector denominators invertible at the stated prime.",
        "imports_packed_arithmetic": False,
        "source_basis_complete_claim": False, "parent_survival_claim_without_augmented_rank": False,
        "cpu_ns": time.process_time_ns() - cpu, "wall_ns": time.monotonic_ns() - wall,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    independent.write(output, result)
    print(json.dumps({"passed": True, "rank_lower_bound": 116, "determinant": actual,
                      "new_source_terms": len(source), "new_image_terms": len(image),
                      "cpu_ns": result["cpu_ns"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old-work", type=Path, required=True)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    main(args.old_work, args.packet, args.output)
