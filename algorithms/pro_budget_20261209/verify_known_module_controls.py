"""Prospectively fixed complete module checks on old public inputs only."""
from itertools import combinations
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


def vertical_two(base):
    """Literal exhaustive Pieri enumeration; no producer inventory imported."""
    diagrams = set()
    rows = tuple(base) + (0, 0)
    for first, second in combinations(range(len(rows)), 2):
        changed = tuple(value + int(index in (first, second))
                        for index, value in enumerate(rows))
        if any(changed[index] < changed[index + 1] for index in range(len(changed) - 1)):
            continue
        diagrams.add(tuple(value for value in changed if value))
    return diagrams


def run(registration_path, output):
    registration_path, output = Path(registration_path), Path(output)
    if output.exists():
        raise FileExistsError("Preserve every prior module-control attempt.")
    registration = json.loads(registration_path.read_text())
    for key in ("source_sha256", "input_sha256"):
        for relative, expected in registration[key].items():
            if digest(ROOT / relative) != expected:
                raise ValueError("A frozen module-control input changed: " + relative)
    limits = registration["resource_limits"]
    resource.setrlimit(resource.RLIMIT_AS, (limits["address_space_bytes"], limits["address_space_bytes"]))
    resource.setrlimit(resource.RLIMIT_CPU, (limits["CPU_seconds"], limits["CPU_seconds"]))
    affinity = sorted(os.sched_getaffinity(0))[:limits["cores"]]
    os.sched_setaffinity(0, affinity)

    def deadline(signum, frame):
        raise TimeoutError("The old module-control wall limit was reached.")

    signal.signal(signal.SIGALRM, deadline)
    signal.setitimer(signal.ITIMER_REAL, limits["wall_seconds"])
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    result = {"schema": "complete-native-known-module-controls-v1", "passed": False,
              "registration_sha256": digest(registration_path), "branching_controls": [],
              "new_unknown_window_disclosed": False, "Pro_budget_trial_claim": False,
              "novelty_claim": False, "quantum_lift_claim": False, "score_claim": 0}
    try:
        import complete_native_modules as modules
        for rank in registration["combinatorial_old_ranks"]:
            flavour = 2 * rank - 1
            _, _, diagrams, values = modules.possible_modules(rank, "parent")
            independently_generated = vertical_two((3, 3) + (1,) * (flavour - 2))
            if set(diagrams) != independently_generated or len(diagrams) != 6:
                raise ArithmeticError("The literal complete Pieri list differs.")
            literal_values = [-sum(diagram) + 2 * sum(column - row
                for row, width in enumerate(diagram, start=1)
                for column in range(1, width + 1)) for diagram in diagrams]
            if literal_values != values or len(set(values)) != 6:
                raise ArithmeticError("The independently summed content eigenvalues differ.")
            result["branching_controls"].append({"rank": rank,
                "all_six_diagrams": diagrams, "all_six_Casimirs": values,
                "exhaustive_literal_vertical_strip_enumeration_equal": True})
        task = registration["known_complete_companion"]
        companion = modules.run(ROOT / task["quotient"], ROOT / task["independent_review"], "companion")
        if companion["rank"] != task["rank"] or companion["complete_classical_dimension"] != task["complete_dimension"]:
            raise ArithmeticError("The registered old complete quotient scope differs.")
        if companion["desired_lowest_energy_parent_multiplicity"] != task["predicted_desired_multiplicity"]:
            raise ArithmeticError("The registered old-module prediction failed.")
        result["complete_companion_control"] = companion
        result["passed"] = True
    except Exception as error:
        result.update(error_type=type(error).__name__, error=str(error))
        raise
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        result.update(wall_ns=time.monotonic_ns() - started, CPU_ns=time.process_time_ns() - cpu,
            peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            resource_limits=limits, affinity=affinity)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.registration, args.out)
    print(json.dumps({"passed": result["passed"], "wall_ns": result["wall_ns"],
        "old_complete_dimension": result["complete_companion_control"]["complete_classical_dimension"]}))
