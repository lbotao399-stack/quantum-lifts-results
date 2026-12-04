"""Bounded, resumable, full-coordinate validation of terminal native opening."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def checksum(value, excluded=()):
    return sha256(canonical({k: v for k, v in value.items() if k not in excluded})).hexdigest()


def atomic_write(path, value):
    value["receipt_sha256"] = checksum(value, ("receipt_sha256",))
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=HERE / "receipt.json")
    parser.add_argument("--max-units", type=int)
    parser.add_argument("--cpu-budget", type=float, default=450)
    args = parser.parse_args()
    if args.cpu_budget <= 0 or args.cpu_budget > 450:
        raise ValueError("each stage has a positive soft CPU budget at most450 seconds")
    resource.setrlimit(resource.RLIMIT_CPU, (600, 600))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    started = time.process_time()
    wall_started = time.monotonic()
    registration = json.loads((HERE / "registration.json").read_text())
    plan_bytes = (HERE / "plan.json").read_bytes()
    plan_digest = sha256(plan_bytes).hexdigest()
    if plan_digest != registration["plan_sha256"]:
        raise ValueError("registered plan hash mismatch")
    for name, digest in registration["source_sha256"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError("registered source hash mismatch: " + name)
    plan = json.loads(plan_bytes)
    units = []
    for case in range(len(plan["cases"])):
        units.append(["opening", case, -1])
        units.extend(["coordinate", case, coordinate] for coordinate in range(208))
        units.append(["scalar", case, -1])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        result = json.loads(args.output.read_text())
        if result.get("receipt_sha256") != checksum(result, ("receipt_sha256",)):
            raise ValueError("checkpoint checksum mismatch")
        if result.get("status") == "complete":
            raise ValueError("completed receipt is immutable; use another output")
        if result.get("plan_sha256") != plan_digest or result.get("source_sha256") != registration["source_sha256"]:
            raise ValueError("checkpoint source or plan differs from registration")
        result["resume_count"] += 1
    else:
        result = {"schema": "f4-native-terminal-opening-v1", "plan_sha256": plan_digest,
                  "source_sha256": registration["source_sha256"], "status": "running",
                  "resume_count": 0, "completed_units": [], "opened": {},
                  "coordinate_checks": [], "scalar_checks": [], "stages": [],
                  "complete_C04": False, "points_claimed": 0}
    count = len(result["completed_units"])
    if result["completed_units"] != units[:count]:
        raise ValueError("checkpoint does not have the exact registered schedule prefix")
    if sorted(int(k) for k in result["opened"]) != [u[1] for u in units[:count] if u[0] == "opening"]:
        raise ValueError("checkpoint opening units disagree with stored coefficients")
    expected_coordinates = [[u[1], u[2]] for u in units[:count] if u[0] == "coordinate"]
    if [[row["case"], row["coordinate"]] for row in result["coordinate_checks"]] != expected_coordinates:
        raise ValueError("checkpoint coordinate schedule disagrees")
    if [row["case"] for row in result["scalar_checks"]] != [u[1] for u in units[:count] if u[0] == "scalar"]:
        raise ValueError("checkpoint scalar schedule disagrees")

    # Scientific imports happen only after all inexpensive resume guards pass.
    from opened_terminal import OpenedTerminal, scalar_derivative_coordinate, scalar_source
    raw_recipes = json.loads((HERE.parents[1] / "f4_complete_action_20261204/pilot-receipt.json").read_text())["recipes"]
    recipes = {row["index"]: row["traces"] for row in raw_recipes if row["jet_content"] == "first_only"}
    first_unit = count
    stage = {"first_unit": first_unit}
    result["stages"].append(stage)

    def checkpoint(status):
        stage.update({"last_completed_unit": len(result["completed_units"]),
                      "cpu_seconds": time.process_time() - started,
                      "wall_seconds": time.monotonic() - wall_started,
                      "peak_resident_memory_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
                      "status": status})
        result["status"] = status
        result["cpu_seconds"] = sum(x["cpu_seconds"] for x in result["stages"])
        result["peak_resident_memory_bytes"] = max(x["peak_resident_memory_bytes"] for x in result["stages"])
        result["scientific_sha256"] = checksum({k: result[k] for k in
            ("plan_sha256", "source_sha256", "completed_units", "opened", "coordinate_checks", "scalar_checks")})
        atomic_write(args.output, result)

    for kind, case, coordinate in units[first_unit:]:
        spec = plan["cases"][case]
        recipe = recipes[spec["recipe_index"]]
        if kind == "opening":
            evaluator = OpenedTerminal(spec["seed"], spec["prime"])
            result["opened"][str(case)] = evaluator.evaluate(recipe)
            evaluator.clear()
        elif kind == "coordinate":
            value = scalar_derivative_coordinate(spec["seed"], spec["prime"], recipe, coordinate)
            expected = result["opened"][str(case)]["first_jet_coordinates"][coordinate // 52][coordinate % 52]
            if value != expected:
                raise ArithmeticError("literal coordinate mismatch")
            result["coordinate_checks"].append({"case": case, "coordinate": coordinate, "value": value})
        else:
            value = scalar_source(spec["seed"], spec["prime"], recipe)
            if value != result["opened"][str(case)]["source"]:
                raise ArithmeticError("literal source mismatch")
            result["scalar_checks"].append({"case": case, "value": value})
        result["completed_units"].append([kind, case, coordinate])
        checkpoint("running")
        if (args.max_units is not None and len(result["completed_units"]) - first_unit >= args.max_units
                or time.process_time() - started >= args.cpu_budget):
            checkpoint("checkpointed")
            break
    else:
        result["complete_native_coefficients"] = len(plan["cases"]) * 208
        result["literal_coordinate_checks"] = len(result["coordinate_checks"])
        result["literal_source_checks"] = len(result["scalar_checks"])
        result["gauge_tangent_checks"] = len(plan["cases"]) * 52
        result["flavour_identity_checks"] = len(plan["cases"]) * 13
        result["Euler_checks"] = len(plan["cases"])
        checkpoint("complete")
    print(json.dumps({k: result[k] for k in ("status", "resume_count", "cpu_seconds",
          "peak_resident_memory_bytes", "scientific_sha256", "receipt_sha256")}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
