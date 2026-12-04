"""Check complete frozen work, payload integrity and every saved comparison.

This stdlib checker is separate from the numerical generator.  It does not
replace a fresh numerical replay or claim polynomial completeness.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def verify(path, root):
    result = json.loads(path.read_text())
    checksum = result.pop("checkpoint_sha256")
    if checksum != digest(result):
        raise ValueError("checkpoint checksum mismatch")
    if result["registration_sha256"] != sha256((root / "registration.json").read_bytes()).hexdigest():
        raise ValueError("wrong source registration")
    if result["status"] != "complete" or result["complete_C04"] or result["points_claimed"] != 0:
        raise ValueError("incorrect completion or scientific scope")
    cases = [(p, s, i) for p in (1009, 1013) for s in (202612042, 202612043) for i in (0, 1)]
    units = [["gradient", case, None] for case in range(8)]
    units += [["coordinate", 0, coordinate] for coordinate in range(312)]
    units += [["coordinate", case, (53 * k + 17) % 312] for case in range(1, 8) for k in range(8)]
    if result["completed_units"] != units or len(result["coordinate_checks"]) != 368:
        raise ValueError("missing, reordered or duplicate frozen work")
    scientific = {"gradients": {}, "coordinate_checks": []}
    for case, (prime, seed, index) in enumerate(cases):
        row = result["gradients"][str(case)]
        if (row["prime"], row["seed"], row["recipe_index"]) != (prime, seed, index):
            raise ValueError("wrong native input")
        coordinates = row["coordinates"]
        if len(coordinates) != 6 or any(len(x) != 52 for x in coordinates):
            raise ValueError("missing native colour coordinate")
        if any(type(x) is not int or not 0 <= x < prime for line in coordinates for x in line):
            raise ValueError("invalid exact field coefficient")
        if not row["passed"] or any(row[key] != row["generic_scalar_control"][key] for key in ("source", "Q0")):
            raise ValueError("source or classical-action mismatch")
        scientific["gradients"][str(case)] = {key: row[key] for key in
            ("prime", "seed", "recipe_index", "coordinates", "source", "Q0")}
    for unit, row in zip(units[8:], result["coordinate_checks"]):
        _, case, coordinate = unit
        pair, colour = divmod(coordinate, 52)
        if (row["case"], row["coordinate"]) != (case, coordinate) or not row["passed"]:
            raise ValueError("missing scalar comparison")
        if row["value"] != result["gradients"][str(case)]["coordinates"][pair][colour]:
            raise ValueError("native coefficient differs from independent scalar contraction")
        scientific["coordinate_checks"].append({key: row[key] for key in ("case", "coordinate", "value", "passed")})
    if digest(scientific) != result["scientific_sha256"]:
        raise ValueError("scientific checksum mismatch")
    return {"passed": True, "complete_gradients": 8, "native_coefficients": 2496,
            "scalar_coordinate_checks": 368, "source_and_action_checks": 16,
            "scientific_sha256": result["scientific_sha256"], "points_claimed": 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = verify(args.receipt, Path(__file__).resolve().parent)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
