"""Run or resume the complete four-matrix native exterior control."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
from time import perf_counter, process_time

import numpy as np

from opened_hessian import (HERE, OpenedHessian, OpenedHessianBatch, PAIRS,
    action_coordinates, literal_trace, scalar_action_coordinate, scalar_coordinate)
from native_jets import q0_traces


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def schedule():
    cases = [(p, i) for p in (1009, 1013) for i in (0, 9)]
    units = [["batch", case, pair] for case in range(4) for pair in range(6)]
    units += [["row", case, coordinate] for case in range(4) for coordinate in range(312)]
    units += [["scalar", case, k] for case in range(4) for k in range(64)]
    units += [["action", 0, coordinate] for coordinate in range(312)]
    units += [["action", case, (97 * k + 29) % 312] for case in range(1, 4) for k in range(8)]
    units += [["aggregate", case, None] for case in range(4)]
    return cases, units


def science(result):
    return {"blocks": {key: {name: row[name] for name in ("case", "pair", "residue_sha256")}
                         for key, row in result["blocks"].items()},
            "checks": [{name: row[name] for name in row if name != "cpu_seconds"}
                       for row in result["checks"]], "actions": result["actions"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-units", type=int)
    args = parser.parse_args()
    started_wall = perf_counter()
    registration_path = HERE / "registration.json"
    registration = json.loads(registration_path.read_text())
    for name, expected in registration["files"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered source/input changed: " + name)
    registration_sha = sha256(registration_path.read_bytes()).hexdigest()
    cases, units = schedule()
    seed = 202612042
    records = json.loads((HERE.parents[1] / "f4_complete_action_20261204/pilot-receipt.json").read_text())["recipes"]
    recipes = {r["index"]: tuple(tuple(tuple(x) for x in word) for word in r["traces"])
               for r in records if r["jet_content"] == "two_second"}
    for index in (0, 9):
        assert not q0_traces(q0_traces({recipes[index]: 1})), "literal Q0^2"
    path = args.output / "receipt.json"
    args.output.mkdir(parents=True, exist_ok=True)
    if path.is_file():
        result = json.loads(path.read_text())
        previous_checksum = result.pop("checkpoint_sha256", None)
        if previous_checksum != digest(result):
            raise ValueError("checkpoint payload failed its integrity checksum")
        if result["registration_sha256"] != registration_sha:
            raise ValueError("cannot resume a differently registered run")
        if result["status"] == "complete":
            raise ValueError("completed receipt is immutable; choose another output directory")
        if result["completed_units"] != units[:len(result["completed_units"])]:
            raise ValueError("checkpoint is not the complete frozen prefix")
        for row in result["blocks"].values():
            if sha256((args.output / row["file"]).read_bytes()).hexdigest() != row["file_sha256"]:
                raise ValueError("saved native block failed its integrity checksum")
        prior_cpu = result["total_process_cpu_seconds"]
        result["resume_count"] += 1
    else:
        prior_cpu = 0
        result = {"schema": "f4-native-exterior-matrix-control-v1", "status": "running",
            "registration_sha256": registration_sha, "resume_count": 0, "completed_units": [],
            "blocks": {}, "checks": [], "actions": {}, "stages": [],
            "literal_nilpotence_checks": 2, "points_claimed": 0, "complete_C04": False}
    remaining = 600 - prior_cpu
    if remaining <= 15:
        raise ValueError("no remaining registered process CPU allowance")
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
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
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        temporary.replace(path)

    def block(case, pair):
        record = result["blocks"][f"{case}:{pair}"]
        raw = gzip.decompress((args.output / record["file"]).read_bytes())
        if sha256(raw).hexdigest() != record["residue_sha256"] or len(raw) != 32448:
            raise ValueError("uncompressed native block differs from its receipt")
        return np.frombuffer(raw, dtype="<u2").astype(np.int64).reshape(52, 312)

    def action(case):
        key = str(case)
        if key not in result["actions"]:
            prime, index = cases[case]
            result["actions"][key] = action_coordinates(seed, prime, recipes[index]).astype(int).tolist()
        return result["actions"][key]

    def stop(signum, frame):
        raise TimeoutError("registered total process CPU allowance")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, remaining - 10))
    evaluator, active_key = None, None
    stage_count = 0
    result["status"] = "running"
    checkpoint()
    try:
        for kind, case, coordinate in units[len(result["completed_units"]):]:
            result["attempted_unit"] = [kind, case, coordinate]
            checkpoint()
            prime, index = cases[case]
            traces = recipes[index]
            unit_start = process_time()
            if kind in ("batch", "row"):
                if active_key != (kind, case):
                    if evaluator:
                        evaluator.clear()
                    evaluator = (OpenedHessianBatch if kind == "batch" else OpenedHessian)(seed, prime)
                    active_key = kind, case
                if kind == "batch":
                    values = evaluator.rows(traces, coordinate)
                    raw = values.astype("<u2").tobytes()
                    compressed = gzip.compress(raw, mtime=0)
                    relative = f"case-{case}-pair-{coordinate}.u16.gz"
                    output = args.output / relative
                    temporary = output.with_suffix(output.suffix + ".tmp")
                    temporary.write_bytes(compressed)
                    temporary.replace(output)
                    result["blocks"][f"{case}:{coordinate}"] = {"case": case, "pair": coordinate,
                        "file": relative, "file_sha256": sha256(compressed).hexdigest(),
                        "residue_sha256": sha256(raw).hexdigest(), "native_entries": 16224,
                        "cpu_seconds": process_time() - unit_start}
                else:
                    values = evaluator.row(traces, coordinate)
                    expected = block(case, coordinate // 52)[coordinate % 52]
                    if not np.array_equal(values, expected):
                        raise ArithmeticError((kind, case, coordinate))
                    result["checks"].append({"kind": kind, "case": case, "coordinate": coordinate,
                        "native_entries": 312, "residue_sha256": sha256(values.astype("<u2").tobytes()).hexdigest(),
                        "cpu_seconds": process_time() - unit_start})
            elif kind == "scalar":
                a, b = (53 * coordinate + 17) % 312, (97 * coordinate + 29) % 312
                value = scalar_coordinate(seed, prime, traces, a, b)
                expected = block(case, a // 52)[a % 52, b]
                if value != expected:
                    raise ArithmeticError((kind, case, a, b, value, int(expected)))
                result["checks"].append({"kind": kind, "case": case, "coordinate": coordinate,
                    "row": a, "column": b, "value": value, "cpu_seconds": process_time() - unit_start})
            elif kind == "action":
                value = scalar_action_coordinate(seed, prime, traces, coordinate)
                if value != action(case)[coordinate]:
                    raise ArithmeticError((kind, case, coordinate, value, action(case)[coordinate]))
                result["checks"].append({"kind": kind, "case": case, "coordinate": coordinate,
                    "value": value, "cpu_seconds": process_time() - unit_start})
            else:
                matrix = np.concatenate([block(case, pair) for pair in range(6)], axis=0)
                if np.any(np.diag(matrix)) or np.any((matrix + matrix.T) % prime):
                    raise ArithmeticError(("exterior skew identity", case))
                common = OpenedGradient(seed, prime)
                first = common.coefficients[4:16:2].reshape(312)
                second = common.coefficients[5:16:2].reshape(312)
                source_value = int(first @ matrix @ second % prime)
                action_value = int(np.asarray(action(case), dtype=np.int64) @ first % prime)
                common.clear()
                reference = literal_trace.LiteralTrace(seed, prime, with_derivation=True)
                expected = reference.source_and_action(traces)
                reference.clear()
                if expected != {"source": source_value, "Q0": action_value}:
                    raise ArithmeticError(("generic source/action", case, expected, source_value, action_value))
                result["checks"].append({"kind": kind, "case": case, "coordinate": None,
                    "diagonal_equations": 312, "skew_equations": 48672,
                    "source": source_value, "Q0": action_value,
                    "matrix_residue_sha256": sha256(matrix.astype("<u2").tobytes()).hexdigest(),
                    "cpu_seconds": process_time() - unit_start})
            result["completed_units"].append([kind, case, coordinate])
            stage_count += 1
            checkpoint()
            if args.max_units is not None and stage_count >= args.max_units:
                result["status"] = "deliberately_interrupted"
                break
        else:
            result["status"] = "complete"
            result["full_exterior_coefficients"] = 389376
            result["action_coordinates"] = 1248
            result["scientific_sha256"] = digest(science(result))
    except TimeoutError as error:
        result["status"] = "stopped_at_registered_resource_cap"
        result["error"] = str(error)
    except BaseException as error:
        result["status"] = "failed_preserved_for_review"
        result["error"] = repr(error)
        checkpoint()
        raise
    finally:
        if evaluator:
            evaluator.clear()
        signal.setitimer(signal.ITIMER_PROF, 0)
        checkpoint()
    print(json.dumps({key: result.get(key) for key in ("status", "total_process_cpu_seconds",
        "peak_resident_memory_bytes", "resume_count", "full_exterior_coefficients",
        "action_coordinates", "scientific_sha256")}))


if __name__ == "__main__":
    # The aggregate control reuses only the public first-jet assignment.
    from opened_gradient import OpenedGradient
    main()
