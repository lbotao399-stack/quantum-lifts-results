"""Registered complete direct-parent development control at an old rank.

This is not a new discovery trial. No unseen degree is accepted. The complete
parent quotient and every homogeneous primitive direction remain present.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import signal
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(registration_path, output):
    registration_path, output = Path(registration_path), Path(output)
    registration = json.loads(registration_path.read_text())
    if registration.get("schema") != "complete-old-direct-parent-control-registration-v1":
        raise ValueError("An exact old direct-parent registration is required.")
    for category in ("source_sha256", "historical_input_sha256"):
        for path, expected in registration[category].items():
            if digest(ROOT / path) != expected:
                raise ValueError("A registered old-control input changed: " + path)
    if output.exists():
        raise FileExistsError("Preserve the previous old direct-parent attempt.")
    output.mkdir(parents=True)
    limits = registration["resource_limits"]
    resource.setrlimit(resource.RLIMIT_AS, (limits["address_space_bytes"], limits["address_space_bytes"]))
    resource.setrlimit(resource.RLIMIT_CPU, (limits["CPU_seconds"], limits["CPU_seconds"] + 1))
    os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:limits["cores"]])

    def deadline(signum, frame):
        raise TimeoutError("The registered old-parent control resource limit was reached.")

    signal.signal(signal.SIGALRM, deadline)
    signal.signal(signal.SIGXCPU, deadline)
    signal.setitimer(signal.ITIMER_REAL, limits["wall_seconds"])
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    result = {"schema": "complete-old-direct-parent-control-v1", "passed": False,
        "registration_sha256": digest(registration_path), "stages": [],
        "historical_control_only": True, "new_unknown_window_disclosed": False,
        "quantum_channels_computed": False, "novelty_claim": False,
        "Pro_budget_trial_claim": False, "score_claim": 0}
    try:
        import complete_trial_stage as driver
        import complete_trial_composition as composition
        old = registration["old_parent_degree"]
        workspace = output / "scientific-work"
        plan = driver.prepare(old["rank"], old["weight"], old["source_length"], workspace,
                              HERE / "COMPLETE_ENGINE_CONFIG.json")
        (workspace / "stage-results").mkdir()
        composition.write(workspace / "stage-results" / "prepare.json", {"passed": True, "result": plan})
        for name in ("parent-production", "parent-review"):
            before, before_cpu = time.monotonic_ns(), time.process_time_ns()
            value = driver.run(name, workspace, HERE / "COMPLETE_PROOF_INPUTS.json")
            stage = {"operation": name, "passed": True, "wall_ns": time.monotonic_ns() - before,
                "CPU_ns": time.process_time_ns() - before_cpu, "result": value}
            composition.write(workspace / ("stage-results/" + name + ".json"), stage)
            result["stages"].append({"operation": name, "wall_ns": stage["wall_ns"],
                                     "CPU_ns": stage["CPU_ns"]})
            print(json.dumps({"completed_old_control_stage": name, "wall_ns": stage["wall_ns"]}), flush=True)
        produced = composition.load(workspace / "parent/pipeline-receipt.json")
        primitive = composition.load(workspace / "reviews/parent-primitives.json")
        modules = composition.load(workspace / "reviews/parent-modules.json")
        desired = modules["desired_lowest_energy_parent_multiplicity"]
        if desired != registration["known_desired_parent_multiplicity"]:
            raise ArithmeticError("The registered known parent multiplicity was not reconstructed.")
        result.update(passed=True, complete_parent_fortuitous_dimension=produced["fortuitous_dimension"],
            known_desired_parent_multiplicity=desired,
            all_possible_modules=[{key: entry[key] for key in
                ("coordinate_diagram", "native_Casimir", "complete_multiplicity")}
                for entry in modules["all_possible_modules"]],
            complete_independent_primitive_checks=primitive["checks"],
            complete_formal_kernel_dimension_independently_recomputed=
                primitive["complete_formal_kernel_dimension_independently_recomputed"],
            full_source_identity_dimension=produced["source_identity_dimension"],
            full_target_identity_dimension=produced["target_identity_dimension"])
    except BaseException as error:
        result.update(error_type=type(error).__name__, error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        result.update(CPU_ns=time.process_time_ns() - cpu, wall_ns=time.monotonic_ns() - started,
            peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            source_and_historical_input_hashes_unchanged=all(
                digest(ROOT / path) == expected
                for category in ("source_sha256", "historical_input_sha256")
                for path, expected in registration[category].items()))
        (output / "control-receipt.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.registration, args.output)
    print(json.dumps({"passed": result["passed"], "wall_ns": result["wall_ns"],
        "complete_parent_fortuitous_dimension": result["complete_parent_fortuitous_dimension"]}))
