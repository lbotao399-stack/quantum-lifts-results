"""Bounded, atomic complete-coordinate verification of the native third jet."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
from time import perf_counter, process_time

from third_jet import HERE, OpenedThirdJet, literal_trace, scalar_source_coordinate, scalar_action_coordinate


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def schedule(plan):
    cases = [(p, s, i) for p in plan["primes"] for s in plan["first_jet_seeds"]
             for i in plan["recipe_indices"]]
    units = [("opened", k, None) for k in range(len(cases))]
    units.extend(("source", 0, c) for c in range(208))
    units.extend(("action", 0, c) for c in range(312))
    for k in range(1, len(cases)):
        units.extend(("source", k, (53 * c + 17) % 208) for c in range(8))
        units.extend(("action", k, (97 * c + 29) % 312) for c in range(8))
    return cases, units


def scientific(result):
    return {"opened": {key: {name: row[name] for name in
        ("prime", "seed", "recipe_index", "third_jet_coordinates", "Q0_second_jet_coordinates",
         "source", "Q0", "Q0_squared")} for key, row in result["opened"].items()},
        "coordinate_checks": [{name: row[name] for name in
        ("kind", "case", "coordinate", "value")} for row in result["coordinate_checks"]]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-units", type=int)
    args = parser.parse_args()
    started_wall = perf_counter()
    registration_path = HERE / "registration.json"
    registration = json.loads(registration_path.read_text())
    for path, expected in registration["files"].items():
        if sha256((HERE / path).read_bytes()).hexdigest() != expected:
            raise ValueError("registered source/input changed: " + path)
    registration_sha = sha256(registration_path.read_bytes()).hexdigest()
    plan = json.loads((HERE / "plan.json").read_text())
    records = json.loads((HERE.parent / "f4_complete_action_20261204/pilot-receipt.json").read_text())["recipes"]
    recipes = {r["index"]: tuple(tuple(tuple(token) for token in word) for word in r["traces"])
               for r in records if r["jet_content"] == "one_third"}
    cases, units = schedule(plan)
    if args.output.is_file():
        result = json.loads(args.output.read_text())
        checksum = result.pop("checkpoint_sha256", None)
        if checksum != digest(result):
            raise ValueError("checkpoint payload failed its integrity checksum")
        if result["registration_sha256"] != registration_sha:
            raise ValueError("cannot resume a differently registered run")
        if result["status"] == "complete":
            raise ValueError("completed receipt is immutable; use another output path")
        prior_cpu = result["total_process_cpu_seconds"]
        result["resume_count"] += 1
    else:
        prior_cpu = 0
        result = {"schema": "f4-native-third-jet-control-receipt-v1", "status": "running",
            "registration_sha256": registration_sha, "resume_count": 0,
            "completed_units": [], "opened": {}, "coordinate_checks": [], "stages": [],
            "complete_C04": False, "points_claimed": 0}
    if result["completed_units"] != [list(u) for u in units[:len(result["completed_units"])]]:
        raise ValueError("checkpoint does not contain the exact frozen prefix")
    remaining = plan["limits"]["maximum_total_process_cpu_seconds"] - prior_cpu
    if remaining < 15:
        raise ValueError("no remaining registered CPU allowance")
    resource.setrlimit(resource.RLIMIT_AS, (plan["limits"]["maximum_resident_memory_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (int(process_time() + remaining + 1),) * 2)
    stage = {"first_unit": len(result["completed_units"])}
    result["stages"].append(stage)

    def checkpoint():
        result["total_process_cpu_seconds"] = prior_cpu + process_time()
        result["peak_resident_memory_bytes"] = max(result.get("peak_resident_memory_bytes", 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
        stage.update({"last_completed_unit": len(result["completed_units"]),
            "process_cpu_seconds": process_time(), "wall_seconds": perf_counter() - started_wall,
            "status": result["status"]})
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = args.output.with_suffix(args.output.suffix + ".tmp")
        temporary.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        temporary.replace(args.output)

    def stop(signum, frame):
        raise TimeoutError("registered total process CPU allowance")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, remaining - 10))
    stage_completed = 0
    result["status"] = "running"
    checkpoint()
    try:
        for kind, case, coordinate in units[len(result["completed_units"]):]:
            result["attempted_unit"] = [kind, case, coordinate]
            checkpoint()
            prime, seed, recipe_index = cases[case]
            traces = recipes[recipe_index]
            unit_start = process_time()
            if kind == "opened":
                evaluator = OpenedThirdJet(seed, prime)
                value = evaluator.evaluate(traces)
                evaluator.clear()
                reference = literal_trace.LiteralTrace(seed, prime, with_derivation=True)
                scalar = reference.source_and_action(traces)
                reference.clear()
                if value["source"] != scalar["source"] or value["Q0"] != scalar["Q0"] or value["Q0_squared"]:
                    raise ArithmeticError((kind, case, scalar, value["source"], value["Q0"], value["Q0_squared"]))
                result["opened"][str(case)] = {"prime": prime, "seed": seed,
                    "recipe_index": recipe_index, **value, "scalar_control": scalar,
                    "unit_cpu_seconds": process_time() - unit_start}
            else:
                function = scalar_source_coordinate if kind == "source" else scalar_action_coordinate
                field = "third_jet_coordinates" if kind == "source" else "Q0_second_jet_coordinates"
                value = function(seed, prime, traces, coordinate)
                expected = result["opened"][str(case)][field][coordinate // 52][coordinate % 52]
                if value != expected:
                    raise ArithmeticError((kind, case, coordinate, value, expected))
                result["coordinate_checks"].append({"kind": kind, "case": case,
                    "coordinate": coordinate, "value": value,
                    "unit_cpu_seconds": process_time() - unit_start})
            result["completed_units"].append([kind, case, coordinate])
            stage_completed += 1
            checkpoint()
            if args.max_units is not None and stage_completed >= args.max_units:
                result["status"] = "deliberately_interrupted"
                break
        else:
            result["status"] = "complete"
            result["complete_native_coefficients"] = 520 * len(result["opened"])
            result["scalar_coordinate_checks"] = len(result["coordinate_checks"])
            result["scientific_sha256"] = digest(scientific(result))
    except TimeoutError as error:
        result["status"] = "stopped_at_registered_resource_cap"
        result["error"] = str(error)
    except BaseException as error:
        result["status"] = "failed_preserved_for_review"
        result["error"] = repr(error)
        checkpoint()
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        checkpoint()
    print(json.dumps({key: result.get(key) for key in ("status", "total_process_cpu_seconds",
        "peak_resident_memory_bytes", "resume_count", "complete_native_coefficients",
        "scalar_coordinate_checks", "scientific_sha256")}))


if __name__ == "__main__":
    main()
