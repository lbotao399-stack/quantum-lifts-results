"""Fresh production of two already published complete classical controls."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import signal
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(registration_path, output):
    registration = json.loads(Path(registration_path).read_text())
    for relative, expected in registration["source_sha256"].items():
        if digest(ROOT / relative) != expected:
            raise ValueError("Frozen full-pipeline source changed: " + relative)
    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("Preserve every earlier attempt; choose an empty output directory.")
    output.mkdir(parents=True, exist_ok=True)
    limits = registration["resource_limits"]
    resource.setrlimit(resource.RLIMIT_AS, (limits["address_space_bytes"], limits["address_space_bytes"]))
    resource.setrlimit(resource.RLIMIT_CPU, (limits["CPU_seconds"], limits["CPU_seconds"]))
    allowed = sorted(os.sched_getaffinity(0))[:limits["cores"]]
    os.sched_setaffinity(0, allowed)

    def deadline(signum, frame):
        raise TimeoutError("The registered old-control wall limit was reached.")

    signal.signal(signal.SIGALRM, deadline)
    signal.setitimer(signal.ITIMER_REAL, limits["wall_seconds"])
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    result = {"schema": "complete-full-identity-known-production-controls-v1",
              "passed": False, "registration_sha256": digest(registration_path),
              "cases": [], "new_unknown_window_disclosed": False,
              "independent_full_replay_required": True, "Pro_budget_trial_claim": False, "score_claim": 0}
    try:
        import full_fortuity_pipeline
        for task in registration["controls"]:
            path = HERE / task["input"]
            if digest(path) != task["input_sha256"]:
                raise ValueError("The prospectively fixed old input changed.")
            receipt = full_fortuity_pipeline.run(path, output / task["name"])
            for key, expected in task["published_comparison"].items():
                if receipt[key] != expected:
                    raise ArithmeticError({"control": task["name"], "key": key,
                                           "computed": receipt[key], "published": expected})
            result["cases"].append({"name": task["name"], "receipt": receipt,
                                    "all_published_comparisons_equal": True})
        result["passed"] = True
    except Exception as error:
        result.update(error_type=type(error).__name__, error=str(error))
        raise
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        result.update(wall_ns=time.monotonic_ns() - started, CPU_ns=time.process_time_ns() - cpu,
                      process_peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
                      resource_limits=limits, affinity=allowed)
        (output / "control-receipt.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.registration, args.output)
    print(json.dumps({"passed": result["passed"], "cases": len(result["cases"]), "wall_ns": result["wall_ns"]}))
