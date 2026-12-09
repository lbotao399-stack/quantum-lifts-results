#!/usr/bin/env python3
"""Execute experiment v2 exactly once, after public immutable registration.

No reference matrix is generated until every prospective file, old input and
seed-domain condition is authenticated. All unsuccessful trials are retained.
The complete fixed sample runs without a statistical early-stopping rule.
"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import resource
import signal
import sys
import time

from binomial import exact_test, full_seed_domain_check
from record_codec import CHUNK_RECORDS, ChunkWriter
from registration import HERE, ROOT, authenticate_registration, load_frozen_implementation, require

PROCESS_WALL_START = time.monotonic_ns()
ACTIVE_OUTPUT = None
ACTIVE_WRITER = None


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="ascii") as output:
        json.dump(value, output, indent=2, allow_nan=False)
        output.write("\n")
        output.flush()
        os.fsync(output.fileno())
    temporary.replace(path)


def total_cpu_seconds():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time_ns() / 1000000000 + children.ru_utime + children.ru_stime


def resource_check(plan, output):
    limits = plan["resource_limits"]
    require(total_cpu_seconds() < limits["cpu_seconds"], "The fixed total CPU budget was exhausted")
    require((time.monotonic_ns() - PROCESS_WALL_START) < limits["wall_seconds"] * 1000000000,
            "The fixed wall-clock budget was exhausted")
    require(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024 <= limits["maximum_resident_bytes"],
            "The fixed resident-memory budget was exhausted")
    if output is not None:
        size = sum(path.stat().st_size for path in output.rglob("*") if path.is_file())
        require(size < limits["artifact_bytes"], "The fixed artifact budget was exhausted")


def stop_for_budget(signum, frame):
    raise RuntimeError("A registered CPU or wall-clock limit was reached; all completed records remain preserved")


def spectral_certificate(matrix, values, vectors, numeric, exact_frobenius):
    original = numeric.certify(matrix, values, vectors, require_simple=False)
    require(original["lower"][0] > 0, "Reference positivity was not certified")
    reason = None
    if not original["disjoint_intervals"]:
        reason = "original complete intervals overlap"
    else:
        try:
            statistic = numeric.ratio_interval(original)
        except AssertionError:
            reason = "original complete ratio enclosure failed its numerical width or positive-gap condition"
    if reason is None:
        return original, statistic, None
    refined = exact_frobenius.certify(matrix, values, vectors, original)
    require(refined["disjoint_intervals"] and refined["lower"][0] > 0,
            "The registered exact-residual fallback did not resolve the complete spectrum")
    statistic = numeric.ratio_interval(refined)
    return refined, statistic, reason


def main():
    global ACTIVE_OUTPUT, ACTIVE_WRITER
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration-sha", required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    require(__debug__, "Assertions in the unchanged numerical implementation must remain enabled")
    output = arguments.out.resolve()
    require(not output.is_relative_to(ROOT), "Put experimental output outside the immutable checkout")
    require(not output.exists() or (output.is_dir() and not any(output.iterdir())),
            "The complete experiment requires a new empty output directory")
    output.mkdir(parents=True, exist_ok=True)
    ACTIVE_OUTPUT = output
    signal.signal(signal.SIGXCPU, stop_for_budget)
    signal.signal(signal.SIGALRM, stop_for_budget)
    resource.setrlimit(resource.RLIMIT_CPU, (1190, 1200))
    signal.alarm(1800)
    plan, seeds, hashes, input_hashes, seed_check = authenticate_registration(arguments.registration_sha)
    write_json(output / "registration-check.json", {
        "registration_sha": arguments.registration_sha, "registration_files_sha256": hashes,
        "unchanged_public_input_hashes": input_hashes, "seed_domain_check": seed_check,
        "state": "authenticated before the first new matrix",
    })
    legacy, numeric = load_frozen_implementation()
    import exact_frobenius
    import independent_residuals
    import independent_statistics
    import numpy as np
    import scipy
    environment = {
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "python-flint": importlib.metadata.version("python-flint"),
        "machine": platform.machine(), "BLAS_threads": 1,
        "cpu_affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
    }
    for name, expected in plan["required_environment"].items():
        require(environment[name] == expected, "The registered arithmetic environment differs: " + name)
    controls = legacy.protected_and_null_controls(ROOT)
    progress = {"schema": "fixed-calibration-progress-v2", "status": "running",
                "registration_sha": arguments.registration_sha, "completed": {"wigner": 0, "poisson": 0},
                "statistical_early_stopping": False}
    write_json(output / "progress.json", progress)
    chunks, control_records, fallback_indices = [], [], []
    errors = {"wigner": [], "poisson": []}
    symmetry = {}
    corruption_rejected = False
    for kind in ("wigner", "poisson"):
        for index, seed in enumerate(seeds[kind]):
            resource_check(plan, output if index % CHUNK_RECORDS == 0 else None)
            if index % CHUNK_RECORDS == 0:
                ACTIVE_WRITER = ChunkWriter(output, kind, index, index + CHUNK_RECORDS - 1)
            attempt = {"reference": kind, "index": index,
                       "seed_sha256": hashlib.sha256(bytes.fromhex(seed)).hexdigest(), "stage": "input generation"}
            write_json(output / "current_attempt.json", attempt)
            matrix, digest, metadata = legacy.generate(kind, seed, 128)
            attempt.update(input_sha256=digest, input_metadata=metadata, stage="complete eigensystem")
            write_json(output / "current_attempt.json", attempt)
            values, vectors = np.linalg.eigh(matrix)
            attempt.update(eigenvalues_hex=[float(value).hex() for value in values], stage="complete numerical certificate")
            write_json(output / "current_attempt.json", attempt)
            certificate, statistic, fallback_reason = spectral_certificate(matrix, values, vectors, numeric, exact_frobenius)
            if fallback_reason is not None:
                fallback_indices.append([kind, index])
            if index == 0:
                first_values, first_vectors, first_certificate = values.copy(), vectors.copy(), certificate
            if index == 1:
                symmetry[kind] = numeric.common_commutant_certificate(
                    first_values, first_vectors, first_certificate, matrix)
            if kind == "poisson":
                ideal = np.array(metadata["original_level_integers"], dtype=float) * 2.0 ** -40 + 1
                bound = numeric.add_up(certificate["eigenvalue_error_bound"], metadata["ideal_level_displacement_bound"])
                require(max(abs(float(left) - float(right)) for left, right in zip(values, ideal)) <= bound,
                        "The complete structured input displacement bound failed")
            # These eight solver and basis-change controls retain the original
            # implementation and requirements; their failure fails the trial.
            secondary = legacy.extra_checks(matrix, values, vectors) if index < 4 else None
            if kind == "wigner" and index == 0:
                corrupt = values.copy()
                corrupt[-1] += 1 / 1000
                corrupted = numeric.certify(matrix, corrupt, vectors, require_simple=False)
                corruption_rejected = corrupted["eigenvalue_error_bound"] > 1 / 10000
                require(corruption_rejected, "The deliberate eigenvalue corruption was not rejected")
            expected = "random" if kind == "wigner" else "structured"
            if statistic["decision"] != expected:
                errors[kind].append(index)
            record = {
                "reference": kind, "index": index, "seed_sha256": attempt["seed_sha256"],
                "input_sha256": digest, "input_metadata": metadata,
                "eigenvalues_hex": attempt["eigenvalues_hex"], "certificate": certificate,
                "statistic": statistic, "independent_solver_and_basis": secondary,
                "exact_residual_fallback_reason": fallback_reason,
            }
            ACTIVE_WRITER.append(record)
            if index < 4:
                control_records.append(record)
            progress["completed"][kind] += 1
            progress.update(cpu_seconds=total_cpu_seconds(), stage="complete record flushed")
            write_json(output / "progress.json", progress)
            if (index + 1) % CHUNK_RECORDS == 0:
                chunks.append(ACTIVE_WRITER.finish())
                ACTIVE_WRITER = None
                write_json(output / "record-chunks.json", chunks)
                print(json.dumps({"completed": progress["completed"], "cpu_seconds": progress["cpu_seconds"]}), flush=True)
    tests = {
        "false_positives": exact_test(32768, len(errors["poisson"]), 100),
        "missed_random_references": exact_test(512, len(errors["wigner"]), 10),
    }
    domain_tests = {
        "false_positives": full_seed_domain_check(32768, len(errors["poisson"]), 100),
        "missed_random_references": full_seed_domain_check(512, len(errors["wigner"]), 10),
    }
    passed = all(test["passes"] for test in tests.values()) and all(
        test["passes_with_domain_correction"] for test in domain_tests.values())
    result = {
        "schema": "fixed-matched-reference-calibration-result-v2", "status": "complete",
        "registration_sha": arguments.registration_sha, "registration_files_sha256": hashes,
        "unchanged_public_input_hashes": input_hashes, "seed_domain_check": seed_check,
        "matrix_dimension": 128, "independent_trials": plan["independent_trials"],
        "record_chunks": chunks, "numerical_control_records": control_records,
        "exact_residual_fallbacks": fallback_indices, "error_indices": errors,
        "exact_binomial_tests": tests, "full_seed_domain_checks": domain_tests,
        "controls": controls, "symmetry_controls": symmetry,
        "corrupted_eigenvalue_rejected": corruption_rejected,
        "target_spectrum_computed": False, "calibration_passed": passed,
        "sampling_qualification": plan["acceptance"]["sampling_model"],
        "environment": environment,
    }
    progress.update(stage="independent complete rational statistics")
    write_json(output / "progress.json", progress)
    statistics = independent_statistics.verify_complete(output, result, plan, seeds)
    write_json(output / "independent-statistics.json", statistics)
    resource_check(plan, output)
    progress.update(stage="independent exact controls and every numerical fallback")
    write_json(output / "progress.json", progress)
    residuals = independent_residuals.audit(output, result, plan, seeds, legacy.generate)
    write_json(output / "independent-residuals.json", residuals)
    result["independent_statistics_sha256"] = hashlib.sha256((output / "independent-statistics.json").read_bytes()).hexdigest()
    result["independent_residuals_sha256"] = hashlib.sha256((output / "independent-residuals.json").read_bytes()).hexdigest()
    require(authenticate_registration(arguments.registration_sha)[2:4] == (hashes, input_hashes),
            "A registered file or unchanged input changed during execution")
    result.update(cpu_seconds=total_cpu_seconds(),
                  wall_seconds=(time.monotonic_ns() - PROCESS_WALL_START) / 1000000000,
                  max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    resource_check(plan, output)
    raw_result = (json.dumps(result, indent=2, allow_nan=False) + "\n").encode("ascii")
    metadata_bytes = sum(path.stat().st_size for path in output.iterdir() if path.is_file()) + len(raw_result)
    require(metadata_bytes < plan["resource_limits"]["metadata_reservation_bytes"], "Metadata exceeds its fixed reservation")
    require(sum(path.stat().st_size for path in output.rglob("*") if path.is_file()) + len(raw_result)
            < plan["resource_limits"]["artifact_bytes"], "Complete output exceeds its fixed artifact budget")
    write_json(output / "RESULTS.json", result)
    progress.update(status="complete", calibration_passed=passed, stage="all independent checks complete",
                    cpu_seconds=total_cpu_seconds(), results_sha256=hashlib.sha256((output / "RESULTS.json").read_bytes()).hexdigest())
    write_json(output / "progress.json", progress)
    signal.alarm(0)
    print(json.dumps({"status": "complete", "calibration_passed": passed,
                      "false_positives": len(errors["poisson"]), "misses": len(errors["wigner"]),
                      "exact_residual_fallbacks": len(fallback_indices), "cpu_seconds": total_cpu_seconds()}), flush=True)
    return 0 if passed else 2


if __name__ == "__main__":
    try:
        sys.exit(main())
    except BaseException as error:
        if isinstance(error, SystemExit):
            raise
        if ACTIVE_WRITER is not None:
            ACTIVE_WRITER.close_partial()
        if ACTIVE_OUTPUT is not None:
            write_json(ACTIVE_OUTPUT / "failure.json", {
                "status": "failed", "exception": type(error).__name__, "message": str(error),
                "completed_records": "records/", "current_attempt": "current_attempt.json",
                "statistical_early_stopping": False, "new_seed_or_outcome_selected_rerun_allowed": False,
            })
        raise
