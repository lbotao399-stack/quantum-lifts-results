"""Stdlib authentication of the separate implementation's full-coordinate replay."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def authenticate(path):
    value = json.loads(path.read_text())
    assert value["checkpoint_sha256"] == digest({k: v for k, v in value.items() if k != "checkpoint_sha256"})
    return value


def left_associated(values):
    total = 0.0
    for value in values:
        total = total + value
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    registration_bytes = (HERE / "registration.json").read_bytes()
    registration = json.loads(registration_bytes)
    for name, expected in registration["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    result = authenticate(args.receipt)
    primary = authenticate(args.results / "primary/receipt.json")
    secondary = authenticate(args.results / "validation/receipt.json")
    assert result["inputs"] == {"primary_checkpoint_sha256": primary["checkpoint_sha256"],
        "secondary_checkpoint_sha256": secondary["checkpoint_sha256"],
        "registration_sha256": sha256(registration_bytes).hexdigest()}
    assert result["schedule"] == primary["certificate"]["candidate_ids"] == secondary["schedule"]
    assert result["prime"] == primary["prime"] == 1009 and secondary["prime"] == 1013
    assert result["scientific_sha256"] == digest({key: result[key] for key in
        ("inputs", "schedule", "prime", "point_seeds", "checks", "unverified_candidate_ids")})
    vectors, scalars = {}, {}
    for batch in primary["batches"]:
        compressed = (args.results / "primary" / batch["file"]).read_bytes()
        assert sha256(compressed).hexdigest() == batch["file_sha256"]
        raw = gzip.decompress(compressed)
        assert sha256(raw).hexdigest() == batch["raw_sha256"]
        assert len(raw) == len(batch["candidate_ids"]) * 2080
        for index, candidate_id in enumerate(batch["candidate_ids"]):
            vectors[candidate_id] = sha256(raw[index * 2080:(index + 1) * 2080]).hexdigest()
            scalars[candidate_id] = batch["scalar_values"][index]
    assert [row["candidate_id"] for row in result["checks"]] == result["schedule"][:len(result["checks"])]
    for index, row in enumerate(result["checks"]):
        candidate = row["candidate_id"]
        assert row["primary_position"] == primary["certificate"]["candidate_positions"][index]
        assert row["native_vector_sha256"] == vectors[candidate]
        assert row["scalar_values"] == scalars[candidate]
        assert row["complete_native_coordinates"] == 1040 and row["scalar_checks"] == 5
        assert row["all_coordinates_equal"] is True
    remaining = result["schedule"][len(result["checks"]):]
    assert result["unverified_candidate_ids"] == remaining
    assert result["complete_separate_implementation_replay"] == (not remaining)
    assert result["complete_native_coordinates_replayed"] == 1040 * len(result["checks"])
    assert result["planned_1013_CPU_seconds"] == secondary["total_cpu_seconds"]
    costs = result["charged_checker_CPU_seconds"]
    checker_total = left_associated(costs[key] for key in sorted(costs))
    available = 1200.0
    available = available - result["planned_1013_CPU_seconds"]
    available = available - checker_total
    available = available - float(result["reserved_CPU_seconds"])
    assert result["available_replay_cpu_seconds"] == available
    charged = result["planned_1013_CPU_seconds"] + checker_total
    assert result["total_cpu_seconds"] <= result["available_replay_cpu_seconds"]
    assert result["total_cpu_seconds"] == left_associated(stage["cpu_seconds"] for stage in result["stages"])
    assert result["resume_count"] == len(result["stages"]) - 1
    assert result["peak_resident_memory_bytes"] < 2147483648
    if result["status"] == "complete":
        assert not remaining
    assert result["points_claimed"] == 0 and result["complete_C04"] is False
    report = {"schema": "f4-independent-terminal-replay-authentication-v1", "passed": True,
              "receipt_sha256": result["checkpoint_sha256"], "scientific_sha256": result["scientific_sha256"],
              "selected_recipes": len(result["schedule"]), "verified_recipes": len(result["checks"]),
              "complete_native_coordinates_replayed": result["complete_native_coordinates_replayed"],
              "scalar_values_replayed": 5 * len(result["checks"]), "unverified_recipe_ids": remaining,
              "complete_separate_implementation_replay": not remaining,
              "charged_validation_CPU_seconds_plus_reserve": charged + result["total_cpu_seconds"] + result["reserved_CPU_seconds"],
              "points_claimed": 0, "complete_C04": False,
              "scope": "Authenticates every complete separately recomputed native vector against the original full frame; this receipt checker does not itself repeat coefficient evaluation."}
    args.out.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
