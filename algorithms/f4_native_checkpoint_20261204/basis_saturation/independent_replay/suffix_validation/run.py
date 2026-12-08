"""Separate bounded verification of exactly the original unverified suffix."""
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

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def authenticate(path):
    value = json.loads(path.read_text())
    assert value["checkpoint_sha256"] == digest({k: v for k, v in value.items() if k != "checkpoint_sha256"})
    return value


def cpu():
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return process_time() + child.ru_utime + child.ru_stime


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--build-directory", type=Path, required=True)
    args = parser.parse_args()
    started_wall = perf_counter()
    registration_bytes = (HERE / "registration.json").read_bytes()
    for name, expected in json.loads(registration_bytes)["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    plan_bytes = (HERE / "plan.json").read_bytes()
    plan = json.loads(plan_bytes)
    original = authenticate(HERE.parent / "receipt.json")
    primary = authenticate(args.results / "primary/receipt.json")
    assert original["status"] == "registered_resource_cap"
    assert original["checkpoint_sha256"] == plan["original_replay_checkpoint_sha256"]
    assert primary["checkpoint_sha256"] == plan["primary_checkpoint_sha256"]
    assert original["schedule"] == primary["certificate"]["candidate_ids"]
    assert plan["schedule"] == original["unverified_candidate_ids"]
    assert plan["point_seeds"] == original["point_seeds"]
    assert plan["verified_prefix_length"] == len(original["checks"])
    if args.output.exists():
        raise ValueError("This distinct single-stage suffix verification already has a preserved receipt")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (180, 180))
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    result = {
        "schema": "f4-separate-registered-suffix-replay-v1", "status": "running",
        "registration_sha256": sha256(registration_bytes).hexdigest(),
        "plan_sha256": sha256(plan_bytes).hexdigest(),
        "original_replay_checkpoint_sha256": original["checkpoint_sha256"],
        "primary_checkpoint_sha256": primary["checkpoint_sha256"],
        "schedule": plan["schedule"], "checks": [], "prime": 1009,
        "point_seeds": plan["point_seeds"], "verified_prefix_length": len(original["checks"]),
        "additional_validation_CPU_cap_seconds": 180, "producer_soft_CPU_seconds": 165,
        "original_validation_allowance_CPU_seconds": 1200,
        "combined_conservative_validation_cap_CPU_seconds": 1380,
        "original_1200_trial_completed_all_selected_replays": False,
        "new_candidate_discovery": False, "points_claimed": 0, "complete_C04": False,
    }

    def checkpoint(status=None):
        if status is not None:
            result["status"] = status
        result["CPU_seconds"] = cpu()
        result["wall_seconds"] = perf_counter() - started_wall
        result["peak_resident_memory_bytes"] = max(
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) * 1024
        result["unverified_suffix_ids"] = plan["schedule"][len(result["checks"]):]
        result["complete_native_coordinates_replayed"] = 1040 * len(result["checks"])
        result["complete_suffix_replay"] = not result["unverified_suffix_ids"]
        result["scientific_sha256"] = digest({k: result[k] for k in (
            "registration_sha256", "plan_sha256", "original_replay_checkpoint_sha256",
            "primary_checkpoint_sha256", "schedule", "checks", "prime", "point_seeds", "unverified_suffix_ids")})
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        temporary.replace(args.output)

    def stop(signum, frame):
        raise TimeoutError("Separate suffix verification safeguard")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, 175)
    engine = None
    checkpoint()
    try:
        import numpy as np
        snapshot = HERE.parent / "external_snapshot/algorithms"
        sys.path.insert(0, str(snapshot / "f4_terminal_basis_20261205"))
        from batched_terminal import BatchedTerminal
        source = snapshot / "f4_complete_source_20261205/native_words.cpp"
        source_sha = sha256(source.read_bytes()).hexdigest()
        assert source_sha == original["build"]["source_sha256"]
        args.build_directory.mkdir(parents=True, exist_ok=True)
        library = args.build_directory / ("independent-words-" + source_sha + ".so")
        command = ["g++", "-O3", "-std=c++17", "-march=native", "-shared", "-fPIC", str(source), "-o", str(library)]
        if not library.exists():
            subprocess.run(command, check=True, capture_output=True, text=True, timeout=60)
        assert sha256(library.read_bytes()).hexdigest() == original["build"]["binary_sha256"]
        result["build"] = original["build"]
        bank = json.loads((HERE.parent.parent / "candidates.json").read_text())
        assert all(bank["candidates"][candidate]["kind"] == "trace" for candidate in plan["schedule"])
        full = np.zeros((primary["completed_candidates"], 1040), dtype=np.uint16)
        scalars = np.zeros((primary["completed_candidates"], 5), dtype=np.uint16)
        for batch in primary["batches"]:
            compressed = (args.results / "primary" / batch["file"]).read_bytes()
            assert sha256(compressed).hexdigest() == batch["file_sha256"]
            raw = gzip.decompress(compressed)
            assert sha256(raw).hexdigest() == batch["raw_sha256"]
            first, last = batch["first_position"], batch["last_position"]
            full[first:last] = np.frombuffer(raw, dtype="<u2").reshape(last - first, 1040)
            scalars[first:last] = batch["scalar_values"]
        engine = BatchedTerminal(plan["point_seeds"], 1009, library, cache_size=6000)
        for suffix_index, candidate in enumerate(plan["schedule"]):
            index = plan["verified_prefix_length"] + suffix_index
            position = primary["certificate"]["candidate_positions"][index]
            result["attempted_candidate_id"] = candidate
            coordinates, scalar_values = engine.evaluate(bank["candidates"][candidate]["traces"])
            assert np.array_equal(coordinates, full[position].reshape(5, 4, 52)), candidate
            assert np.array_equal(scalar_values, scalars[position]), candidate
            result["checks"].append({
                "candidate_id": candidate, "primary_position": position,
                "selected_basis_position": index, "kind": "trace",
                "complete_native_coordinates": 1040, "scalar_checks": 5,
                "native_vector_sha256": sha256(coordinates.astype("<u2").tobytes()).hexdigest(),
                "scalar_values": list(map(int, scalar_values)), "all_coordinates_equal": True,
            })
            checkpoint()
            if len(result["checks"]) == len(plan["schedule"]):
                checkpoint("complete")
                break
            if cpu() >= 165:
                checkpoint("additional_resource_cap")
                break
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
    print(json.dumps({key: result[key] for key in (
        "status", "complete_suffix_replay", "complete_native_coordinates_replayed",
        "CPU_seconds", "peak_resident_memory_bytes", "scientific_sha256")}
        | {"verified_suffix_recipes": len(result["checks"]),
           "unverified_suffix_recipes": len(result["unverified_suffix_ids"])}), flush=True)


if __name__ == "__main__":
    main()
