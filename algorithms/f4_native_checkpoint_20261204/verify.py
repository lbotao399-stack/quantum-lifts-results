"""Independent stdlib audit of a complete native third-jet receipt."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def verify(path):
    result = json.loads(Path(path).read_text())
    recorded = result.pop("checkpoint_sha256")
    assert recorded == digest(result), "checkpoint checksum"
    registration_path = HERE / "registration.json"
    registration = json.loads(registration_path.read_text())
    assert result["registration_sha256"] == sha256(registration_path.read_bytes()).hexdigest()
    for name, expected in registration["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    plan = json.loads((HERE / "plan.json").read_text())
    assert result["status"] == "complete"
    assert result["complete_C04"] is False and result["points_claimed"] == 0
    cases = [(p, s, i) for p in (1009, 1013) for s in (202612042, 202612043) for i in (0, 1)]
    expected_units = [["opened", k, None] for k in range(8)]
    expected_units += [["source", 0, c] for c in range(208)]
    expected_units += [["action", 0, c] for c in range(312)]
    for k in range(1, 8):
        expected_units += [["source", k, (53 * c + 17) % 208] for c in range(8)]
        expected_units += [["action", k, (97 * c + 29) % 312] for c in range(8)]
    assert result["completed_units"] == expected_units
    assert set(result["opened"]) == {str(k) for k in range(8)}
    for k, (prime, seed, index) in enumerate(cases):
        row = result["opened"][str(k)]
        assert (row["prime"], row["seed"], row["recipe_index"]) == (prime, seed, index)
        for name, length in (("third_jet_coordinates", 4), ("Q0_second_jet_coordinates", 6)):
            assert len(row[name]) == length and all(len(r) == 52 for r in row[name])
            assert all(type(x) is int and 0 <= x < prime for r in row[name] for x in r)
        assert row["source_coordinate_count"] == 208 and row["action_coordinate_count"] == 312
        assert row["Q0_squared"] == 0
        assert row["scalar_control"] == {"source": row["source"], "Q0": row["Q0"]}
    assert len(result["coordinate_checks"]) == 632
    for recorded_row, (kind, case, coordinate) in zip(result["coordinate_checks"], expected_units[8:]):
        assert (recorded_row["kind"], recorded_row["case"], recorded_row["coordinate"]) == (kind, case, coordinate)
        key = "third_jet_coordinates" if kind == "source" else "Q0_second_jet_coordinates"
        assert recorded_row["value"] == result["opened"][str(case)][key][coordinate // 52][coordinate % 52]
    science = {"opened": {key: {name: row[name] for name in
        ("prime", "seed", "recipe_index", "third_jet_coordinates", "Q0_second_jet_coordinates", "source", "Q0", "Q0_squared")}
        for key, row in result["opened"].items()},
        "coordinate_checks": [{name: row[name] for name in ("kind", "case", "coordinate", "value")}
            for row in result["coordinate_checks"]]}
    assert digest(science) == result["scientific_sha256"]
    assert result["complete_native_coefficients"] == plan["complete_native_coefficients"] == 4160
    assert result["scalar_coordinate_checks"] == plan["complete_scalar_coordinate_checks"] == 632
    assert result["total_process_cpu_seconds"] <= 600
    assert result["peak_resident_memory_bytes"] <= 2147483648
    assert result["resume_count"] == len(result["stages"]) - 1
    assert result["stages"][0]["first_unit"] == 0
    assert result["stages"][-1]["last_completed_unit"] == 640
    for before, after in zip(result["stages"], result["stages"][1:]):
        assert before["last_completed_unit"] == after["first_unit"]
    return {"passed": True, "receipt_sha256": sha256(Path(path).read_bytes()).hexdigest(),
            "scientific_sha256": result["scientific_sha256"], "native_coefficients": 4160,
            "scalar_coordinate_checks": 632, "generic_scalar_checks": 16,
            "nilpotence_evaluation_checks": 8, "completed_units": 640,
            "resume_count": result["resume_count"], "points_claimed": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    answer = verify(args.receipt)
    if args.out:
        args.out.write_text(json.dumps(answer, indent=2, sort_keys=True) + "\n")
    print(json.dumps(answer, sort_keys=True))
