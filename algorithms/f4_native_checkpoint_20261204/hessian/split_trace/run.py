"""Bounded complete-matrix validation of the separate-trace contraction."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
from time import perf_counter, process_time

import numpy as np

from contraction import HERE, SplitTraceHessian, literal_trace
from opened_hessian import OpenedHessian, scalar_coordinate


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def science(result):
    return [{key: row[key] for key in row if not key.endswith("cpu_seconds")}
            for row in result["cases"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-cases", type=int)
    args = parser.parse_args()
    started_wall = perf_counter()
    registration_path = HERE / "registration.json"
    registration = json.loads(registration_path.read_text())
    for name, expected in registration["files"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered input/source changed: " + name)
    registration_sha = sha256(registration_path.read_bytes()).hexdigest()
    records = json.loads((HERE.parents[2] / "f4_complete_action_20261204/pilot-receipt.json").read_text())["recipes"]
    recipes = {r["index"]: tuple(tuple(tuple(v) for v in word) for word in r["traces"])
               for r in records if r["jet_content"] == "two_second"}
    old = recipes[9]
    spectator_recipe = ((old[0][1], old[0][3], old[0][4]), old[1], (old[0][0], old[0][2]))
    cases = [(1009, 202612042, "pilot9", recipes[9], 1),
             (1013, 202612042, "pilot9", recipes[9], 3),
             (1009, 202612043, "pilot13", recipes[13], None),
             (1013, 202612043, "pilot9_even_spectator", spectator_recipe, None)]
    args.output.mkdir(parents=True, exist_ok=True)
    path = args.output / "receipt.json"
    if path.exists():
        result = json.loads(path.read_text())
        checksum = result.pop("checkpoint_sha256", None)
        if checksum != digest(result) or result["registration_sha256"] != registration_sha:
            raise ValueError("checkpoint identity or checksum mismatch")
        if result["status"] == "complete":
            raise ValueError("completed receipt is immutable")
        if [row["case"] for row in result["cases"]] != list(range(len(result["cases"]))):
            raise ValueError("checkpoint is not the fixed case prefix")
        for row in result["cases"]:
            if sha256((args.output / row["file"]).read_bytes()).hexdigest() != row["file_sha256"]:
                raise ValueError("saved native matrix checksum mismatch")
        prior_cpu = result["total_process_cpu_seconds"]
        result["resume_count"] += 1
    else:
        prior_cpu = 0
        result = {"schema": "f4-separated-odd-traces-control-receipt-v1", "status": "running",
            "registration_sha256": registration_sha, "cases": [], "stages": [], "resume_count": 0,
            "points_claimed": 0, "complete_C04": False}
    remaining = 600 - prior_cpu
    if remaining <= 15:
        raise ValueError("no remaining registered process CPU allowance")
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (int(process_time() + remaining + 1),) * 2)
    stage = {"first_case": len(result["cases"])}
    result["stages"].append(stage)

    def checkpoint():
        result["total_process_cpu_seconds"] = prior_cpu + process_time()
        result["peak_resident_memory_bytes"] = max(result.get("peak_resident_memory_bytes", 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
        stage.update({"completed_cases": len(result["cases"]), "process_cpu_seconds": process_time(),
            "wall_seconds": perf_counter() - started_wall, "status": result["status"]})
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        temporary.replace(path)

    def stop(signum, frame):
        raise TimeoutError("registered total process CPU allowance")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, remaining - 10))
    result["status"] = "running"
    checkpoint()
    stage_cases = 0
    try:
        for case in range(len(result["cases"]), 4):
            prime, seed, recipe_name, traces, prior_case = cases[case]
            result["attempted_case"] = case
            checkpoint()
            started = process_time()
            evaluator = SplitTraceHessian(seed, prime)
            matrix, metadata = evaluator.evaluate(traces)
            left = evaluator.coefficients[4:16:2].reshape(312)
            right = evaluator.coefficients[5:16:2].reshape(312)
            source = int(left @ matrix @ right % prime)
            evaluator.clear()
            contraction_cpu = process_time() - started
            if np.any(np.diag(matrix)) or np.any((matrix + matrix.T) % prime):
                raise ArithmeticError("exterior skew identity")
            started = process_time()
            if prior_case is not None:
                reference = np.concatenate([np.frombuffer(gzip.decompress(
                    (HERE.parent / f"results/case-{prior_case}-pair-{pair}.u16.gz").read_bytes()),
                    dtype="<u2").reshape(52, 312) for pair in range(6)], axis=0)
                if not np.array_equal(matrix, reference):
                    raise ArithmeticError((case, "prior complete matrix"))
            else:
                reference = OpenedHessian(seed, prime)
                for coordinate in range(312):
                    if not np.array_equal(matrix[coordinate], reference.row(traces, coordinate)):
                        raise ArithmeticError((case, "fresh complete row", coordinate))
                reference.clear()
            reference_cpu = process_time() - started
            started = process_time()
            checks = []
            for k in range(64):
                a, b = (53 * k + 17) % 312, (97 * k + 29) % 312
                value = scalar_coordinate(seed, prime, traces, a, b)
                if value != matrix[a, b]:
                    raise ArithmeticError((case, "original scalar", a, b))
                checks.append({"row": a, "column": b, "value": value})
            literal = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
            scalar_source = literal.evaluate(traces).get(3, 0)
            literal.clear()
            if source != scalar_source:
                raise ArithmeticError((case, "full generic source", source, scalar_source))
            scalar_cpu = process_time() - started
            raw = matrix.astype("<u2").tobytes()
            compressed = gzip.compress(raw, mtime=0)
            relative = f"case-{case}.u16.gz"
            temporary = (args.output / relative).with_suffix(".tmp")
            temporary.write_bytes(compressed)
            temporary.replace(args.output / relative)
            result["cases"].append({"case": case, "prime": prime, "first_jet_seed": seed,
                "recipe": recipe_name, "traces": traces, "prior_case": prior_case,
                "complete_entry_comparisons": 97344, "scalar_checks": checks, "generic_source": source,
                "nonzero_entries": int(np.count_nonzero(matrix)),
                "independent_off_diagonal_skew_checks": 48516, "diagonal_checks": 312,
                "native_metadata": metadata, "file": relative, "file_sha256": sha256(compressed).hexdigest(),
                "matrix_residue_sha256": sha256(raw).hexdigest(), "contraction_cpu_seconds": contraction_cpu,
                "reference_cpu_seconds": reference_cpu, "scalar_cpu_seconds": scalar_cpu})
            checkpoint()
            stage_cases += 1
            if args.max_cases is not None and stage_cases >= args.max_cases:
                result["status"] = "deliberately_interrupted"
                break
        else:
            result["status"] = "complete"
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
        signal.setitimer(signal.ITIMER_PROF, 0)
        checkpoint()
    print(json.dumps({key: result.get(key) for key in ("status", "total_process_cpu_seconds",
        "peak_resident_memory_bytes", "resume_count", "scientific_sha256")}))


if __name__ == "__main__":
    main()
