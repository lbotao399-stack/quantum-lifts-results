"""Authenticate the two disjoint native replays and verify their common dual."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import process_time

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def authenticate(path):
    value = json.loads(path.read_text())
    assert value["checkpoint_sha256"] == digest({k: v for k, v in value.items() if k != "checkpoint_sha256"})
    return value


def raw_block(directory, record):
    compressed = (directory / record["file"]).read_bytes()
    assert sha256(compressed).hexdigest() == record["file_sha256"]
    raw = gzip.decompress(compressed)
    assert sha256(raw).hexdigest() == record["raw_sha256"]
    return raw


def main():
    started = process_time()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (30, 30))
    import numpy as np

    registration_bytes = (HERE / "registration.json").read_bytes()
    for name, expected in json.loads(registration_bytes)["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    plan_bytes = (HERE / "plan.json").read_bytes()
    plan = json.loads(plan_bytes)
    result = authenticate(args.receipt)
    original = authenticate(HERE.parent / "receipt.json")
    primary = authenticate(args.results / "primary/receipt.json")
    old_check = json.loads((HERE.parent / "verification.json").read_text())
    assert old_check["passed"] and old_check["receipt_sha256"] == original["checkpoint_sha256"]
    assert old_check["charged_validation_CPU_seconds_plus_reserve"] <= 1200
    assert original["checkpoint_sha256"] == plan["original_replay_checkpoint_sha256"]
    assert primary["checkpoint_sha256"] == plan["primary_checkpoint_sha256"]
    assert result["registration_sha256"] == sha256(registration_bytes).hexdigest()
    assert result["plan_sha256"] == sha256(plan_bytes).hexdigest()
    assert result["original_replay_checkpoint_sha256"] == original["checkpoint_sha256"]
    assert result["primary_checkpoint_sha256"] == primary["checkpoint_sha256"]
    assert result["scientific_sha256"] == digest({k: result[k] for k in (
        "registration_sha256", "plan_sha256", "original_replay_checkpoint_sha256",
        "primary_checkpoint_sha256", "schedule", "checks", "prime", "point_seeds", "unverified_suffix_ids")})
    assert result["prime"] == original["prime"] == primary["prime"] == 1009
    assert result["point_seeds"] == original["point_seeds"] == plan["point_seeds"]
    assert result["schedule"] == original["unverified_candidate_ids"] == plan["schedule"]
    assert [row["candidate_id"] for row in result["checks"]] == result["schedule"][:len(result["checks"])]
    assert result["unverified_suffix_ids"] == result["schedule"][len(result["checks"]):]
    assert result["complete_suffix_replay"] == (not result["unverified_suffix_ids"])
    combined = original["checks"] + result["checks"]
    count = len(combined)
    certificate = primary["certificate"]
    assert [row["candidate_id"] for row in combined] == certificate["candidate_ids"][:count]
    selected = {row["candidate_id"]: (index, row) for index, row in enumerate(combined)}
    assert len(selected) == count
    vectors = np.zeros((count, 1040), dtype=np.uint16)
    found = set()
    for batch in primary["batches"]:
        raw = raw_block(args.results / "primary", batch)
        assert len(raw) == 2080 * len(batch["candidate_ids"])
        for within_batch, candidate in enumerate(batch["candidate_ids"]):
            if candidate not in selected:
                continue
            index, check = selected[candidate]
            data = raw[2080 * within_batch:2080 * (within_batch + 1)]
            assert sha256(data).hexdigest() == check["native_vector_sha256"]
            assert check["all_coordinates_equal"] and check["complete_native_coordinates"] == 1040
            assert check["scalar_checks"] == 5
            assert check["primary_position"] == certificate["candidate_positions"][index]
            assert check["scalar_values"] == batch["scalar_values"][within_batch]
            vectors[index] = np.frombuffer(data, dtype="<u2")
            found.add(candidate)
    assert found == set(selected)
    rank = certificate["rank"]
    minor = np.frombuffer(raw_block(args.results / "primary", certificate["minor"]), dtype="<u2").reshape(rank, rank)
    inverse = np.frombuffer(raw_block(args.results / "primary", certificate["inverse"]), dtype="<u2").reshape(rank, rank)
    assert np.all(minor < 1009) and np.all(inverse < 1009)
    assert np.array_equal(vectors[:, certificate["functional_positions"]], minor[:count])
    product = minor[:count].astype(np.int64) @ inverse[:, :count].astype(np.int64) % 1009
    assert np.array_equal(product, np.eye(count, dtype=np.int64))
    checker_cpu = process_time() - started
    additional_cpu = result["CPU_seconds"] + checker_cpu
    assert additional_cpu <= 180
    assert result["peak_resident_memory_bytes"] < 2147483648
    assert result["original_1200_trial_completed_all_selected_replays"] is False
    assert result["points_claimed"] == 0 and result["complete_C04"] is False
    if result["status"] == "complete":
        assert not result["unverified_suffix_ids"]
    report = {
        "schema": "f4-native-prefix-plus-suffix-duality-verification-v1", "passed": True,
        "primary_checkpoint_sha256": primary["checkpoint_sha256"],
        "original_replay_checkpoint_sha256": original["checkpoint_sha256"],
        "suffix_replay_checkpoint_sha256": result["checkpoint_sha256"],
        "original_replayed_recipes": len(original["checks"]),
        "separately_registered_suffix_replayed_recipes": len(result["checks"]),
        "native_independent_lower_bound": count, "sampled_primary_rank": rank,
        "complete_selected_543_separate_native_replay": count == rank == 543,
        "native_coordinates_authenticated": count * 1040, "scalar_values_authenticated": count * 5,
        "duality_product_entries_checked": count * count,
        "remaining_selected_recipe_ids": certificate["candidate_ids"][count:],
        "original_1200_trial_completed_all_selected_replays": False,
        "original_charged_validation_CPU_seconds_plus_reserve": old_check["charged_validation_CPU_seconds_plus_reserve"],
        "additional_verification_CPU_seconds": additional_cpu,
        "additional_verification_CPU_cap_seconds": 180,
        "combined_conservative_validation_CPU_seconds": old_check["charged_validation_CPU_seconds_plus_reserve"] + additional_cpu,
        "combined_conservative_validation_CPU_cap_seconds": 1380,
        "checker_CPU_seconds": checker_cpu,
        "checker_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
        "new_candidates_discovered": 0, "elimination_calls": 0,
        "complete_terminal_basis": False, "complete_C04": False, "points_claimed": 0,
        "scope": "The original stopped trial is unchanged. Disjoint original and separately registered suffix comparisons reconstruct a native prefix; its saved minor rows times saved inverse columns give an exact dual and hence characteristic-zero independence. No complete704 terminal or C04 claim follows.",
    }
    args.out.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
