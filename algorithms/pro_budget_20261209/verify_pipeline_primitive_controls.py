"""Run only the prospectively frozen old complete primitive controls.

The independent verifier receives the full artifacts, never an expected rank
or a saved primitive coefficient as an answer to omit from its own checks.
All comparison values are checked only after independent verification.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import resource
import signal
import sys
import time
import traceback


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
THREAD_VARIABLES = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                    "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, data):
    path = Path(path)
    if path.exists():
        raise FileExistsError("Preserve the earlier control artifact: " + str(path))
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def authenticated_path(name):
    path = (ROOT / name).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError("A registered path leaves the public repository.")
    return path


def timeout(signum, frame):
    raise TimeoutError("The registered old-control resource limit was exceeded.")


def run(registration, output):
    registration, output = Path(registration), Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("The control output must be empty; preserve previous attempts.")
    output.mkdir(parents=True, exist_ok=True)
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    frozen = json.loads(registration.read_text())
    if frozen["schema"] != "complete-native-primitive-review-known-controls-v1":
        raise ValueError("Wrong control registration.")
    if frozen["new_unknown_window_disclosed"] is not False or frozen["score_claim"] != 0:
        raise ValueError("These are old implementation controls only.")
    registration_hash = digest(registration)
    record = {"registration_sha256": registration_hash,
              "command": [sys.executable, *sys.argv], "python": sys.version,
              "platform": platform.platform(), "thread_limits": frozen["thread_limits"],
              "resource_limits": frozen["resource_limits"],
              "source_sha256": frozen["source_sha256"], "input_sha256": frozen["input_sha256"],
              "scope": "Known old full-production zero and positive controls only.", "score_claim": 0}
    save(output / "START.json", record)
    stage, results = "input-authentication", []
    try:
        if set(frozen["thread_limits"]) != set(THREAD_VARIABLES) or any(
                value != "1" for value in frozen["thread_limits"].values()):
            raise ValueError("Every registered numerical-library thread limit must be one.")
        for name, value in frozen["thread_limits"].items():
            os.environ[name] = value
        os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
        for group in ("source_sha256", "input_sha256"):
            for name, expected in frozen[group].items():
                if digest(authenticated_path(name)) != expected:
                    raise ValueError("A frozen " + group + " file differs: " + name)
        limits = frozen["resource_limits"]
        resource.setrlimit(resource.RLIMIT_CPU, (limits["CPU_seconds"], limits["CPU_seconds"] + 1))
        resource.setrlimit(resource.RLIMIT_AS, (limits["address_space_bytes"], limits["address_space_bytes"]))
        signal.signal(signal.SIGALRM, timeout)
        signal.signal(signal.SIGXCPU, timeout)
        signal.alarm(limits["wall_seconds"])
        import verify_pipeline_primitives as independent
        versions = {name: importlib.metadata.version(name) for name in ("python-flint", "numpy", "scipy")}
        for control in frozen["controls"]:
            stage = control["name"]
            if Path(stage).name != stage:
                raise ValueError("Invalid control artifact name.")
            print(json.dumps({"stage": stage, "action": "begin complete independent primitive review"}), flush=True)
            result = independent.verify(authenticated_path(control["directory"]),
                authenticated_path(control["quotient_review"]), frozen["prime"])
            expected = control["published_comparison"]
            if (result["fortuitous_dimension"] != expected["fortuitous_dimension"]
                    or result["checks"].get("literal_primitives", 0) != expected["literal_primitives"]):
                raise ValueError("The independently recomputed old outcome differs.")
            if "homogeneous_dimension" in expected and result["checks"].get("homogeneous_polynomials") != expected["homogeneous_dimension"]:
                raise ValueError("The independently recomputed complete homogeneous dimension differs.")
            result["registration_sha256"] = registration_hash
            save(output / (stage + ".json"), result)
            results.append({"name": stage, "passed": result["passed"],
                "receipt_sha256": digest(output / (stage + ".json")),
                "fortuitous_dimension": result["fortuitous_dimension"], "checks": result["checks"]})
        for group in ("source_sha256", "input_sha256"):
            for name, expected in frozen[group].items():
                if digest(authenticated_path(name)) != expected:
                    raise ValueError("A frozen input changed during the old controls: " + name)
        result = {"schema": "complete-native-primitive-review-known-controls-receipt-v1",
            "passed": True, "registration_sha256": registration_hash, "controls": results,
            "versions": versions, "thread_limits": frozen["thread_limits"],
            "source_and_input_hashes_unchanged": True,
            "wall_ns": time.monotonic_ns() - wall, "CPU_ns": time.process_time_ns() - cpu,
            "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "new_unknown_window_disclosed": False, "Pro_budget_trial_claim": False,
            "novelty_claim": False, "quantum_lift_claim": False, "score_claim": 0}
        save(output / "control-receipt.json", result)
        print(json.dumps({"passed": True, "controls": results, "wall_ns": result["wall_ns"]}), flush=True)
        return result
    except Exception as error:
        save(output / "incomplete.json", {"passed": False, "stage": stage,
            "error_type": type(error).__name__, "error": str(error),
            "traceback": traceback.format_exc(), "registration_sha256": registration_hash,
            "completed_controls": results, "wall_ns": time.monotonic_ns() - wall,
            "CPU_ns": time.process_time_ns() - cpu, "score_claim": 0})
        raise
    finally:
        signal.alarm(0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.registration, args.output)
