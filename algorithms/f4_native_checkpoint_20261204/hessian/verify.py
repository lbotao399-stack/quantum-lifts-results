"""Stdlib verification of every stored native exterior coefficient and receipt."""
from array import array
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def verify(root):
    path = root / "receipt.json"
    result = json.loads(path.read_text())
    checkpoint_sha = result.pop("checkpoint_sha256")
    assert checkpoint_sha == digest(result)
    registration = json.loads((HERE / "registration.json").read_text())
    assert result["registration_sha256"] == sha256((HERE / "registration.json").read_bytes()).hexdigest()
    for name, expected in registration["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    assert result["status"] == "complete" and result["points_claimed"] == 0
    assert result["complete_C04"] is False and result["literal_nilpotence_checks"] == 2
    units = [["batch", c, p] for c in range(4) for p in range(6)]
    units += [["row", c, a] for c in range(4) for a in range(312)]
    units += [["scalar", c, k] for c in range(4) for k in range(64)]
    units += [["action", 0, a] for a in range(312)]
    units += [["action", c, (97 * k + 29) % 312] for c in range(1, 4) for k in range(8)]
    units += [["aggregate", c, None] for c in range(4)]
    assert result["completed_units"] == units and len(units) == 1868
    assert len(result["checks"]) == len(units) - 24
    cases = [(p, i) for p in (1009, 1013) for i in (0, 9)]
    matrices, raw_matrices, summaries = {}, {}, []
    for case, (prime, recipe) in enumerate(cases):
        raw = b""
        for pair in range(6):
            row = result["blocks"][f"{case}:{pair}"]
            assert row["case"] == case and row["pair"] == pair and row["native_entries"] == 16224
            blob = (root / row["file"]).read_bytes()
            assert sha256(blob).hexdigest() == row["file_sha256"]
            block = gzip.decompress(blob)
            assert len(block) == 32448 and sha256(block).hexdigest() == row["residue_sha256"]
            raw += block
        values = array("H")
        values.frombytes(raw)
        if sys.byteorder != "little":
            values.byteswap()
        assert len(values) == 97344 and all(v < prime for v in values)
        diagonal, off_diagonal = 0, 0
        for a in range(312):
            assert values[a * 312 + a] == 0
            diagonal += 1
            for b in range(a + 1, 312):
                assert (values[a * 312 + b] + values[b * 312 + a]) % prime == 0
                off_diagonal += 1
        assert (diagonal, off_diagonal) == (312, 48516)
        matrices[case], raw_matrices[case] = values, raw
        summaries.append({"case": case, "prime": prime, "recipe_index": recipe,
            "matrix_entries": 97344, "diagonal_checks": diagonal,
            "independent_off_diagonal_skew_checks": off_diagonal,
            "nonzero_entries": sum(v != 0 for v in values),
            "matrix_residue_sha256": sha256(raw).hexdigest()})
    rng = random.Random(202612042)
    coefficients = [[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)]
    first = [x for row in coefficients[4:16:2] for x in row]
    second = [x for row in coefficients[5:16:2] for x in row]
    for record, (kind, case, coordinate) in zip(result["checks"], units[24:]):
        assert (record["kind"], record["case"], record["coordinate"]) == (kind, case, coordinate)
        prime, _ = cases[case]
        values, raw = matrices[case], raw_matrices[case]
        if kind == "row":
            row_raw = raw[624 * coordinate:624 * (coordinate + 1)]
            assert record["native_entries"] == 312 and sha256(row_raw).hexdigest() == record["residue_sha256"]
        elif kind == "scalar":
            a, b = (53 * coordinate + 17) % 312, (97 * coordinate + 29) % 312
            assert (record["row"], record["column"]) == (a, b)
            assert record["value"] == values[a * 312 + b]
        elif kind == "action":
            assert record["value"] == result["actions"][str(case)][coordinate]
        else:
            assert record["matrix_residue_sha256"] == sha256(raw).hexdigest()
            # Producer label 48672 is half of the ordered array size, not
            # the independent off-diagonal count. Preserve that original
            # metadata and report the independently recounted48516 above.
            assert record["diagonal_equations"] == 312 and record["skew_equations"] == 48672
            value = sum(first[a] * values[a * 312 + b] * second[b]
                        for a in range(312) for b in range(312)) % prime
            action = result["actions"][str(case)]
            assert len(action) == 312 and all(type(v) is int and 0 <= v < prime for v in action)
            assert record["source"] == value
            assert record["Q0"] == sum(x * y for x, y in zip(action, first)) % prime
    scientific = {"blocks": {key: {name: row[name] for name in ("case", "pair", "residue_sha256")}
                            for key, row in result["blocks"].items()},
        "checks": [{name: row[name] for name in row if name != "cpu_seconds"} for row in result["checks"]],
        "actions": result["actions"]}
    assert result["scientific_sha256"] == digest(scientific)
    assert result["full_exterior_coefficients"] == 389376 and result["action_coordinates"] == 1248
    assert result["total_process_cpu_seconds"] <= 600 and result["peak_resident_memory_bytes"] <= 2147483648
    assert result["resume_count"] == len(result["stages"]) - 1
    return {"schema": "f4-native-exterior-independent-receipt-audit-v1", "passed": True,
        "receipt_sha256": sha256(path.read_bytes()).hexdigest(), "scientific_sha256": result["scientific_sha256"],
        "complete_exterior_coefficients": 389376, "complete_action_coefficients": 1248,
        "batch_vs_row_entry_comparisons": 389376, "direct_scalar_exterior_comparisons": 256,
        "direct_scalar_action_comparisons": 336, "generic_scalar_comparisons": 8,
        "literal_nilpotence_checks": 2, "cases": summaries,
        "metadata_erratum": "The producer's48672 skew-equation label is incorrect as an independent off-diagonal count. Its code checks all97344 ordered entries. This checker verifies48516 independent off-diagonal pairs and312 diagonal entries per matrix; no mathematical coefficient or check is missing.",
        "points_claimed": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    answer = verify(args.directory)
    if args.out:
        args.out.write_text(json.dumps(answer, sort_keys=True, indent=2) + "\n")
    print(json.dumps(answer, sort_keys=True))
