#!/usr/bin/env python3
"""Run the frozen generic finite-Cartan constructor on a registered task.

Unlike the known-control CLI, this adapter requires no expected numerical
rank or character. Its passed flag means a successfully constructed
finite-Cartan lower-bound certificate, not complete finite faithfulness.
The latter is decided only by the separate quantum-survival assembly.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

import finite_cartan
from trial_limits import apply_limits


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(registration, output):
    registration, output = Path(registration).resolve(), Path(output)
    task = json.loads(registration.read_text())
    if task.get("schema") != "registered-native-finite-Cartan-task-v1":
        raise ValueError("Expected a prospective generic finite-Cartan task registration.")
    if output.exists():
        raise FileExistsError("Preserve the existing finite-Cartan task result: " + str(output))
    target, cap = task["target"], task["resources"]
    if target["rank"] < 3 or len(target["weight"]) != 5 or min(target["weight"]) < 0:
        raise ValueError("Invalid declared generic symplectic domain.")
    if cap["workers"] != 1 or cap["maximum_product_recipes"] < 1:
        raise ValueError("This adapter uses one worker and a positive frozen recipe cap.")
    source = task.get("source_sha256", {})
    if not source or source.get(str(Path(finite_cartan.__file__).resolve().relative_to(ROOT))) != digest(finite_cartan.__file__):
        raise ValueError("The registration must pin the exact generic constructor.")
    for path, checksum in source.items():
        if digest(ROOT / path) != checksum:
            raise ValueError("A registered source changed: " + path)
    limits = apply_limits(cap["CPU_seconds"], cap["address_space_bytes"])
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    result = finite_cartan.construct(target["rank"], target["weight"], target["length"],
                                    task["prime"], cap["maximum_product_recipes"])
    result["registration_sha256"] = digest(registration)
    result["passed"] = True
    result["acceptance_scope"] = "Constructed exact finite Cartan lower bound only; no finite-cohomology dimension or survival inference is made by this flag."
    paths = {Path(__file__).resolve(), Path(finite_cartan.__file__).resolve(), registration,
             HERE / "quantum_inventory.py", HERE / "universal_cartan.py", HERE / "trial_limits.py",
             ROOT / "algorithms/sp4_discovery_20261204/translation_controls.py"}
    paths.update(ROOT / path for path in source)
    result["source_files"] = [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in sorted(paths)]
    result["resource_envelope"] = limits
    result["resources"] = {"wall_ns": time.monotonic_ns() - wall,
                           "CPU_ns": time.process_time_ns() - cpu,
                           "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rank": result["rank"], "finite_Cartan_rank": result["finite_Cartan_rank"],
                      "stable_highest_dimension": result["stable_highest_dimension"], "resources": result["resources"]}))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.registration, args.out)
