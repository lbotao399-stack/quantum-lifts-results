"""Reconstruct every selected primary native vector with the separate backend."""
import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
from time import process_time, perf_counter
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def cpu():
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return process_time() + child.ru_utime + child.ru_stime


def left_associated(values):
    total = 0.0
    for value in values:
        total = total + value
    return total


def authenticated_json(path):
    value = json.loads(path.read_text())
    if value["checkpoint_sha256"] != digest({k: v for k, v in value.items() if k != "checkpoint_sha256"}):
        raise ValueError("input receipt checksum differs: " + str(path))
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--build-directory", type=Path, required=True)
    parser.add_argument("--max-candidates", type=int)
    args = parser.parse_args()
    started_wall = perf_counter()
    registration_bytes = (HERE / "registration.json").read_bytes()
    registration = json.loads(registration_bytes)
    for name, expected in registration["files"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered independent source changed: " + name)
    primary = authenticated_json(args.results / "primary/receipt.json")
    secondary = authenticated_json(args.results / "validation/receipt.json")
    if (primary["prime"] != 1009 or secondary["prime"] != 1013
            or primary["registration_sha256"] != sha256((HERE.parent / "registration.json").read_bytes()).hexdigest()
            or secondary["registration_sha256"] != primary["registration_sha256"]):
        raise ValueError("the selected trials differ from the frozen native registration")
    if primary["status"] not in ("saturated", "finite_bank_exhausted", "registered_resource_cap"):
        raise ValueError("the frozen primary trial has not finished")
    if secondary["status"] != "validation_complete" or secondary["primary_checkpoint_sha256"] != primary["checkpoint_sha256"]:
        raise ValueError("the planned independent-prime replay has not completed")
    basis_plan = json.loads((HERE.parent / "plan.json").read_text())
    bank = json.loads((HERE.parent / "candidates.json").read_text())
    schedule = primary["certificate"]["candidate_ids"]
    if secondary["schedule"] != schedule:
        raise ValueError("the secondary trial used a different selected basis")
    inputs = {"primary_checkpoint_sha256": primary["checkpoint_sha256"],
              "secondary_checkpoint_sha256": secondary["checkpoint_sha256"],
              "registration_sha256": sha256(registration_bytes).hexdigest()}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        result = authenticated_json(args.output)
        if result["inputs"] != inputs or result["schedule"] != schedule:
            raise ValueError("replay checkpoint inputs differ")
        if result["status"] in ("complete", "registered_resource_cap"):
            raise ValueError("finished independent replay is immutable")
        if [row["candidate_id"] for row in result["checks"]] != schedule[:len(result["checks"])]:
            raise ValueError("replay is not the fixed selected-recipe prefix")
        prior_cpu = result["total_cpu_seconds"]
        result["resume_count"] += 1
    else:
        checker_cpu = {}
        paths = list((HERE.parent / "checkpoints").glob("*/verification.json"))
        paths += [HERE.parent / "initial-checkpoint/verification.json",
                  args.results / "primary/verification.json", args.results / "validation/verification.json"]
        for path in paths:
            if path.is_file():
                receipt = json.loads(path.read_text())
                if not receipt.get("passed"):
                    raise ValueError("a prior independent verifier failed")
                checker_cpu[receipt["checkpoint_sha256"]] = receipt["independent_checker_CPU_seconds"]
        initial = json.loads((HERE.parent / "initial-independent-controls.json").read_text())
        checker_cpu["complete_initial_independent_coefficients"] = initial["cpu_seconds"]
        failed_check = json.loads((HERE.parent / "accounting-failure.json").read_text())
        checker_cpu["uncaptured_original_checker_attempt_hard_CPU_bound"] = failed_check["conservative_validation_CPU_charge_seconds"]
        checker_total = left_associated(checker_cpu[key] for key in sorted(checker_cpu))
        budget = float(basis_plan["resources"]["cumulative_validation_CPU_seconds"])
        budget = budget - secondary["total_cpu_seconds"]
        budget = budget - checker_total
        budget = budget - 30.0
        prior_cpu = 0
        result = {"schema": "f4-terminal-full-independent-selected-replay-v1", "inputs": inputs,
                  "schedule": schedule, "checks": [], "stages": [], "status": "running", "resume_count": 0,
                  "prime": 1009, "point_seeds": basis_plan["point_seeds"], "points_claimed": 0, "complete_C04": False,
                  "available_replay_cpu_seconds": budget, "planned_1013_CPU_seconds": secondary["total_cpu_seconds"],
                  "charged_checker_CPU_seconds": checker_cpu, "reserved_CPU_seconds": 30}
    remaining = result["available_replay_cpu_seconds"] - prior_cpu
    if remaining <= 20:
        raise ValueError("insufficient unchanged validation allowance")
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (min(600, int(remaining)),) * 2)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    stage = {"first_candidate": len(result["checks"])}
    result["stages"].append(stage)
    limit = min(500, remaining - 15)

    def checkpoint(status=None):
        if status is not None:
            result["status"] = status
        measured = cpu()
        stage.update({"completed_candidates": len(result["checks"]), "cpu_seconds": measured,
                      "wall_seconds": perf_counter() - started_wall, "status": result["status"]})
        result["total_cpu_seconds"] = prior_cpu + measured
        result["peak_resident_memory_bytes"] = max(result.get("peak_resident_memory_bytes", 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024)
        result["unverified_candidate_ids"] = schedule[len(result["checks"]):]
        result["complete_native_coordinates_replayed"] = 1040 * len(result["checks"])
        result["complete_separate_implementation_replay"] = len(result["checks"]) == len(schedule)
        result["scientific_sha256"] = digest({key: result[key] for key in
            ("inputs", "schedule", "prime", "point_seeds", "checks", "unverified_candidate_ids")})
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        temporary.replace(args.output)

    def stop(signum, frame):
        raise TimeoutError("independent replay stage safeguard")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, min(585, remaining - 5)))
    engine = None
    checkpoint("running")
    try:
        import numpy as np
        snapshot = HERE / "external_snapshot/algorithms"
        sys.path.insert(0, str(snapshot / "f4_terminal_basis_20261205"))
        from batched_terminal import BatchedTerminal
        sys.path.insert(0, str(HERE.parent))
        from arithmetic import gram_dual_coordinate, determinant
        source = snapshot / "f4_complete_source_20261205/native_words.cpp"
        source_sha = sha256(source.read_bytes()).hexdigest()
        args.build_directory.mkdir(parents=True, exist_ok=True)
        library = args.build_directory / ("independent-words-" + source_sha + ".so")
        command = ["g++", "-O3", "-std=c++17", "-march=native", "-shared", "-fPIC", str(source), "-o", str(library)]
        if not library.exists():
            subprocess.run(command, check=True, capture_output=True, text=True, timeout=60)
        build = {"source_sha256": source_sha, "binary_sha256": sha256(library.read_bytes()).hexdigest(),
                 "compiler": subprocess.check_output(["g++", "--version"], text=True).splitlines()[0], "flags": command[1:6]}
        if result.get("build", build) != build:
            raise ValueError("independent replay binary changed")
        result["build"] = build
        full = np.zeros((primary["completed_candidates"], 1040), dtype=np.uint16)
        scalar_values = np.zeros((primary["completed_candidates"], 5), dtype=np.uint16)
        for batch in primary["batches"]:
            compressed = (args.results / "primary" / batch["file"]).read_bytes()
            if sha256(compressed).hexdigest() != batch["file_sha256"]:
                raise ValueError("original primary vector block changed")
            raw = gzip.decompress(compressed)
            if sha256(raw).hexdigest() != batch["raw_sha256"]:
                raise ValueError("primary raw vector hash differs")
            first, last = batch["first_position"], batch["last_position"]
            full[first:last] = np.frombuffer(raw, dtype="<u2").reshape(last - first, 1040)
            scalar_values[first:last] = batch["scalar_values"]
        positions = primary["certificate"]["candidate_positions"]
        engine = BatchedTerminal(basis_plan["point_seeds"], 1009, library, cache_size=6000)
        for index in range(len(result["checks"]), len(schedule)):
            candidate_id = schedule[index]
            candidate = bank["candidates"][candidate_id]
            result["attempted_candidate_id"] = candidate_id
            if candidate["kind"] == "trace":
                coordinates, scalars = engine.evaluate(candidate["traces"])
            else:
                if candidate["kind"] != "gram_determinant_product":
                    raise ValueError("unsupported selected native invariant")
                coordinates = np.zeros((5, 4, 52), dtype=np.uint16)
                scalars = np.zeros(5, dtype=np.uint16)
                for point in range(5):
                    native = SimpleNamespace(prime=1009, generators=engine.generators,
                                             first=engine.first[point].astype(np.uint16))
                    for coordinate in range(208):
                        coordinates[point, coordinate // 52, coordinate % 52] = gram_dual_coordinate(native, coordinate)
                    first = native.first.astype(np.int64)
                    gram = np.einsum("aij,bji->ab", first, first, optimize=False) % 1009
                    scalars[point] = determinant(gram[:3, :3], 1009) * determinant(gram, 1009) % 1009
            original = full[positions[index]].reshape(5, 4, 52)
            if not np.array_equal(coordinates, original) or not np.array_equal(scalars, scalar_values[positions[index]]):
                raise ArithmeticError((candidate_id, "independent complete native vector/scalar mismatch"))
            result["checks"].append({"candidate_id": candidate_id, "primary_position": positions[index],
                "kind": candidate["kind"], "complete_native_coordinates": 1040, "scalar_checks": 5,
                "native_vector_sha256": sha256(coordinates.astype("<u2").tobytes()).hexdigest(),
                "scalar_values": list(map(int, scalars)), "all_coordinates_equal": True})
            checkpoint()
            if len(result["checks"]) == len(schedule):
                checkpoint("complete")
                break
            if args.max_candidates is not None and len(result["checks"]) - stage["first_candidate"] >= args.max_candidates:
                checkpoint("deliberately_interrupted")
                break
            if cpu() >= limit:
                checkpoint("registered_resource_cap" if remaining < 515 else "checkpointed")
                break
        else:
            checkpoint("complete")
    except TimeoutError as error:
        result["error"] = str(error)
        checkpoint("stopped_by_stage_safeguard")
    except BaseException as error:
        result["error"] = repr(error)
        checkpoint("failed_preserved_for_review")
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        if engine is not None:
            engine.close()
        checkpoint()
    print(json.dumps({key: result[key] for key in ("status", "complete_native_coordinates_replayed",
        "complete_separate_implementation_replay", "total_cpu_seconds", "peak_resident_memory_bytes",
        "available_replay_cpu_seconds", "scientific_sha256")}
        | {"matched_candidates": len(result["checks"]), "unverified_candidates": len(result["unverified_candidate_ids"])}), flush=True)


if __name__ == "__main__":
    main()
