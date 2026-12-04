"""Execute or atomically resume the complete registered native-colour control."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
from time import perf_counter, process_time

from opened_gradient import HERE, OpenedGradient, literal_trace, native_representation, scalar_coordinate


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-units", type=int)
    args = parser.parse_args()
    # Include this process's imports and startup in the restarted CPU total.
    started_cpu, started_wall = 0.0, perf_counter()
    registration = json.loads((HERE / "registration.json").read_text())
    for name, expected in registration["source_sha256"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered source changed: " + name)
    plan = json.loads((HERE / "plan.json").read_text())
    upstream = HERE.parent / "f4_complete_action_20261204"
    for name, expected in registration["upstream_sha256"].items():
        if sha256((upstream / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered upstream changed: " + name)
    pilot = json.loads((upstream / "pilot-receipt.json").read_text())
    recipes = {r["index"]: r["traces"] for r in pilot["recipes"]
               if r["jet_content"] == "one_second" and r["index"] in plan["recipe_indices"]}
    native_representation()
    cases = [(p, s, i) for p in plan["primes"] for s in plan["first_jet_seeds"]
             for i in plan["recipe_indices"]]
    units = [("gradient", case, None) for case in range(len(cases))]
    units += [("coordinate", 0, coordinate) for coordinate in range(312)]
    units += [("coordinate", case, (53 * k + 17) % 312)
              for case in range(1, len(cases)) for k in range(8)]
    registration_sha = sha256((HERE / "registration.json").read_bytes()).hexdigest()
    if args.output.is_file():
        result = json.loads(args.output.read_text())
        checksum = result.pop("checkpoint_sha256", None)
        if checksum != digest(result):
            raise ValueError("checkpoint payload failed its integrity checksum")
        if result["registration_sha256"] != registration_sha:
            raise ValueError("cannot resume a differently registered run")
        if result["status"] == "complete":
            raise ValueError("the completed receipt is immutable; use a new output path")
        prior_cpu = result["total_cpu_seconds"]
        result["resume_count"] += 1
    else:
        prior_cpu = 0
        result = {"schema": "f4-opened-colour-recovery-receipt-v1", "status": "running",
                  "registration_sha256": registration_sha, "resume_count": 0,
                  "completed_units": [], "gradients": {}, "coordinate_checks": [],
                  "stages": [], "points_claimed": 0, "complete_C04": False}
    if len(result["completed_units"]) > len(units):
        raise ValueError("corrupt unit count")
    for n, unit in enumerate(result["completed_units"]):
        if unit != list(units[n]):
            raise ValueError("checkpoint order is not the registered complete order")
    remaining = plan["limits"]["maximum_total_process_cpu_seconds"] - prior_cpu
    if remaining <= 10:
        raise ValueError("no remaining registered CPU budget")
    resource.setrlimit(resource.RLIMIT_AS, (plan["limits"]["maximum_resident_memory_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (int(process_time() + remaining + 2),) * 2)
    stage_index = len(result["stages"])
    result["stages"].append({"first_unit": len(result["completed_units"]), "status": "running"})

    def checkpoint():
        result["total_cpu_seconds"] = prior_cpu + process_time() - started_cpu
        result["peak_resident_memory_bytes"] = max(result.get("peak_resident_memory_bytes", 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
        result["stages"][stage_index].update({"last_completed_unit": len(result["completed_units"]),
            "cpu_seconds": process_time() - started_cpu,
            "wall_seconds": perf_counter() - started_wall, "status": result["status"]})
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = args.output.with_suffix(args.output.suffix + ".tmp")
        temporary.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        temporary.replace(args.output)

    def stop(signum, frame):
        raise TimeoutError("registered process CPU cap")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, remaining - 8))
    completed_this_stage = 0
    checkpoint()
    try:
        for unit in units[len(result["completed_units"]):]:
            kind, case, coordinate = unit
            prime, seed, recipe_index = cases[case]
            traces = recipes[recipe_index]
            result["attempted_unit"] = list(unit)
            checkpoint()
            unit_cpu = process_time()
            if kind == "gradient":
                evaluator = OpenedGradient(seed, prime)
                gradient = evaluator.evaluate(traces)
                gradient_cpu = process_time() - unit_cpu
                reference = literal_trace.LiteralTrace(seed, prime, with_derivation=True)
                scalar = reference.source_and_action(traces)
                reference.clear()
                if scalar["source"] != gradient["source"] or scalar["Q0"] != gradient["Q0"]:
                    raise ArithmeticError((unit, scalar, gradient["source"], gradient["Q0"]))
                result["gradients"][str(case)] = {"prime": prime, "seed": seed,
                    "recipe_index": recipe_index, **gradient,
                    "gradient_cpu_seconds": gradient_cpu,
                    "generic_scalar_control": scalar, "passed": True}
                evaluator.clear()
            else:
                value = scalar_coordinate(seed, prime, traces, coordinate)
                pair, colour = divmod(coordinate, 52)
                expected = result["gradients"][str(case)]["coordinates"][pair][colour]
                if value != expected:
                    raise ArithmeticError((unit, value, expected))
                result["coordinate_checks"].append({"case": case, "coordinate": coordinate,
                    "value": value, "passed": True, "cpu_seconds": process_time() - unit_cpu})
            result["completed_units"].append(list(unit))
            completed_this_stage += 1
            checkpoint()
            if args.max_units is not None and completed_this_stage >= args.max_units:
                result["status"] = "deliberately_interrupted"
                break
        else:
            result["status"] = "complete"
            scientific = {"gradients": {key: {field: row[field] for field in
                ("prime", "seed", "recipe_index", "coordinates", "source", "Q0")}
                for key, row in result["gradients"].items()},
                "coordinate_checks": [{key: row[key] for key in ("case", "coordinate", "value", "passed")}
                    for row in result["coordinate_checks"]]}
            result["scientific_sha256"] = digest(scientific)
            result["native_gradient_coefficients"] = 312 * len(result["gradients"])
            result["independent_scalar_coordinate_checks"] = len(result["coordinate_checks"])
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
    print(json.dumps({key: result.get(key) for key in ("status", "total_cpu_seconds",
        "peak_resident_memory_bytes", "resume_count", "native_gradient_coefficients",
        "independent_scalar_coordinate_checks", "scientific_sha256")}))


if __name__ == "__main__":
    main()
