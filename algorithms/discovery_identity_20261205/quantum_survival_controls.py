#!/usr/bin/env python3
"""Run the prospectively registered accepted Sp4 assembly and fail-closed checks."""
import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import resource
import time

import quantum_survival as producer
import verify_quantum_survival as independent


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    registration = json.loads(args.registration.read_text())
    assert registration["schema"] == "quantum-survival-assembly-control-v1"
    for path, digest in registration["source_sha256"].items():
        assert sha256(ROOT / path) == digest
    cap = registration["resource_policy"]
    resource.setrlimit(resource.RLIMIT_CPU, (cap["CPU_seconds"], cap["CPU_seconds"] + 1))
    resource.setrlimit(resource.RLIMIT_AS, (cap["address_space_bytes"], cap["address_space_bytes"]))
    manifest_path = ROOT / registration["manifest"]["path"]
    assert sha256(manifest_path) == registration["manifest"]["sha256"]
    manifest = json.loads(manifest_path.read_text())
    assert manifest["rank"] == registration["existing_control_rank"] == 4
    args.outdir.mkdir(parents=True, exist_ok=True)
    baseline_path = args.outdir / "quantum-survival-control.json"
    independent_path = args.outdir / "quantum-survival-independent.json"
    for path in (baseline_path, independent_path, args.outdir / "quantum-survival-rejections.json"):
        if path.exists():
            raise FileExistsError("Preserve existing control outputs: " + str(path))
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    result = producer.assemble(manifest)
    result["manifest_sha256"] = sha256(manifest_path)
    result["registration_sha256"] = sha256(args.registration)
    result["resources"] = {"wall_ns": time.monotonic_ns() - started,
                           "CPU_ns": time.process_time_ns() - cpu,
                           "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    assert result["second_target"]["finite_cohomology_dimension"] == registration["expected_finite_second_target"]
    write(baseline_path, result)
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    verified = independent.run(manifest_path, baseline_path)
    verified["registration_sha256"] = sha256(args.registration)
    verified["resources"] = {"wall_ns": time.monotonic_ns() - started,
                             "CPU_ns": time.process_time_ns() - cpu,
                             "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    write(independent_path, verified)
    rejected = []

    def reject(name, function):
        try:
            function()
        except producer.IncompleteCertificate as error:
            rejected.append({"case": name, "rejected": True, "reason": str(error)})
        else:
            raise AssertionError("Unsafe acceptance: " + name)

    changed = deepcopy(manifest)
    del changed["zero_channels"]["incoming"]["independent_review"]
    reject("missing_complete_incoming_review", lambda: producer.assemble(changed))
    changed = deepcopy(manifest)
    changed["rank"] = 3
    reject("historical_rank_mismatch", lambda: producer.assemble(changed))
    changed = deepcopy(manifest)
    changed["adopted_hypotheses"]["full_native_kernel_and_formal_comparison"] = False
    reject("missing_full_kernel_hypothesis", lambda: producer.assemble(changed))
    evidence = manifest["second_target"]
    dimension = json.loads((ROOT / evidence["dimension"]["path"]).read_text())
    certificate = json.loads((ROOT / evidence["finite_Cartan"]["path"]).read_text())
    review = json.loads((ROOT / evidence["independent_review"]["path"]).read_text())
    target = result["complete_quantum_channels"]["outgoing_residuals"][1]

    def validate(dim, cert, peer):
        return producer.validate_second_target(dim, cert, peer, evidence["finite_Cartan"]["sha256"], 4, target)

    changed = deepcopy(dimension)
    changed["weight"][0] += 1
    reject("wrong_complete_second_target_weight", lambda: validate(changed, certificate, review))
    changed = deepcopy(certificate)
    changed["finite_Cartan_rank"] -= 1
    changed["finite_minor"]["order"] -= 1
    reject("unsaturated_actual_finite_Cartan_minor", lambda: validate(dimension, changed, review))
    changed = deepcopy(review)
    changed["certificate_sha256"] = "0" * 64
    reject("unbound_independent_Cartan_review", lambda: validate(dimension, certificate, changed))
    assert [row["case"] for row in rejected] == registration["fail_closed_cases"]
    write(args.outdir / "quantum-survival-rejections.json", {
        "passed": True, "registration_sha256": sha256(args.registration), "cases": rejected,
        "scope": "In-memory evidence validation mutations only; no new rank calculation and no published input modified.",
        "new_score_points": 0})
    print(json.dumps({"passed": True, "existing_control_rank": 4,
        "finite_second_target": result["second_target"]["finite_cohomology_dimension"],
        "rejected_invalid_inputs": len(rejected), "producer_resources": result["resources"],
        "independent_resources": verified["resources"]}))


if __name__ == "__main__":
    main()
