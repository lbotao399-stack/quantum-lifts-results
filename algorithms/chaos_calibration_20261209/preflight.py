#!/usr/bin/env python3
"""Exercise experiment-v2 code on archived inputs only, before registration.

The generator wrapper rejects every seed outside the old 128+128 book.
Every old record is decoded and checked; the complete old experiment is
replayed; two archived cases receive forced exact-residual fallbacks and
independent full integer dot-product checks. No fresh matrix is generated.
"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

import copy
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import struct
import sys
import tarfile
import tempfile
import time
import traceback

from registration import HERE, ROOT, authenticate_inputs, check_plan_and_seeds, load_frozen_implementation, read_json, require
from record_codec import ChunkWriter, pack_record


def calculate():
    started = time.process_time_ns()
    authenticate_inputs()
    plan, future_seeds = read_json(HERE / "PLAN.json"), read_json(HERE / "SEEDS.json")
    seed_check = check_plan_and_seeds(plan, future_seeds)
    old = ROOT / "algorithms/chaos_calibration_20261204"
    archived_seeds = read_json(old / "SEEDS.json")
    allowed = {kind: set(archived_seeds[kind]) for kind in ("wigner", "poisson")}
    with tarfile.open(old / "results-complete.tar.gz", "r:gz") as archive:
        archived_raw = archive.extractfile("results/RESULTS.json").read()
    archived = json.loads(archived_raw)
    legacy, numeric = load_frozen_implementation()
    import exact_frobenius
    import independent_residuals
    import independent_statistics
    import numpy as np
    import run as candidate
    generated_old_calls = {"wigner": 0, "poisson": 0}

    def archived_generate(kind, seed, dimension):
        require(seed in allowed[kind] and dimension == 128, "Preflight forbids fresh seeds and matrices")
        generated_old_calls[kind] += 1
        return legacy.generate(kind, seed, dimension)

    archived_record_sizes = []
    archived_statistic_ns = {"wigner": 0, "poisson": 0}
    errors = {"wigner": [], "poisson": []}
    for source in archived["raw_spectra"]:
        row = copy.deepcopy(source)
        row["seed_sha256"] = hashlib.sha256(bytes.fromhex(archived_seeds[row["reference"]][row["index"]])).hexdigest()
        row["exact_residual_fallback_reason"] = None
        packed = pack_record(row)
        archived_record_sizes.append(len(packed))
        decoded = json.loads(packed)
        original_values = struct.pack("<128d", *[float.fromhex(value) for value in row["eigenvalues_hex"]])
        import base64
        require(base64.b64decode(decoded["eigenvalues_binary64_le"]) == original_values, "Spectrum packing lost a bit")
        begin = time.process_time_ns()
        wrong = independent_statistics.verify_record(decoded, archived_seeds[row["reference"]][row["index"]])
        archived_statistic_ns[row["reference"]] += time.process_time_ns() - begin
        if wrong:
            errors[row["reference"]].append(row["index"])
    require(errors == {"wigner": [], "poisson": [86]}, "The archived failed classification changed")
    # These counterexamples test consequential omissions/corruptions, not
    # algebra that merely mirrors the implementation.
    damaged_controls = []
    source = copy.deepcopy(archived["raw_spectra"][0])
    source["seed_sha256"] = hashlib.sha256(bytes.fromhex(archived_seeds["wigner"][0])).hexdigest()
    source["exact_residual_fallback_reason"] = None
    valid = json.loads(pack_record(source))
    for label, modify in (
            ("missing eigenvalue", lambda row: row.update(eigenvalues_binary64_le=base64.b64encode(b"\0" * 1016).decode())),
            ("incorrect seed", lambda row: row.update(seed_sha256="0" * 64)),
            ("incorrect decision", lambda row: row["statistic"].update(decision="structured")),
            ("invalid spectral enclosure", lambda row: row["certificate"].update(eigenvalue_error_bound=1.0))):
        damaged = copy.deepcopy(valid)
        modify(damaged)
        try:
            independent_statistics.verify_record(damaged, archived_seeds["wigner"][0])
        except (ValueError, AssertionError):
            damaged_controls.append({"case": label, "rejected": True})
        else:
            raise ValueError("A necessary corruption control passed: " + label)
    controls = legacy.protected_and_null_controls(ROOT)
    control_records = []
    symmetry = {}
    generation_ns = {"wigner": 0, "poisson": 0}
    replay_statistics_ns = {"wigner": 0, "poisson": 0}
    replay_sizes = []
    replay_errors = {"wigner": [], "poisson": []}
    actual_fallbacks = []
    chunk_sizes = {}
    with tempfile.TemporaryDirectory(prefix="archived-calibration-preflight-") as directory:
        output = Path(directory)
        for kind in ("wigner", "poisson"):
            writer = ChunkWriter(output, kind, 0, 127)
            for index, seed in enumerate(archived_seeds[kind]):
                begin = time.process_time_ns()
                matrix, digest, metadata = archived_generate(kind, seed, 128)
                values, vectors = np.linalg.eigh(matrix)
                certificate, statistic, reason = candidate.spectral_certificate(matrix, values, vectors, numeric, exact_frobenius)
                if reason is not None:
                    actual_fallbacks.append([kind, index])
                if index == 0:
                    first_values, first_vectors, first_certificate = values.copy(), vectors.copy(), certificate
                if index == 1:
                    symmetry[kind] = numeric.common_commutant_certificate(first_values, first_vectors, first_certificate, matrix)
                secondary = legacy.extra_checks(matrix, values, vectors) if index < 4 else None
                row = {
                    "reference": kind, "index": index,
                    "seed_sha256": hashlib.sha256(bytes.fromhex(seed)).hexdigest(),
                    "input_sha256": digest, "input_metadata": metadata,
                    "eigenvalues_hex": [float(value).hex() for value in values],
                    "certificate": certificate, "statistic": statistic,
                    "independent_solver_and_basis": secondary, "exact_residual_fallback_reason": reason,
                }
                expected = archived["raw_spectra"][index + (128 if kind == "poisson" else 0)]
                require(digest == expected["input_sha256"], "An unchanged archived input matrix differs")
                require(all(left <= other_right and other_left <= right
                            for left, right, other_left, other_right in zip(certificate["lower"], certificate["upper"],
                                                                          expected["certificate"]["lower"], expected["certificate"]["upper"])),
                        "Complete old and replayed spectral certificates disagree")
                packed = pack_record(row)
                writer.append(row)
                generation_ns[kind] += time.process_time_ns() - begin
                replay_sizes.append(len(packed))
                begin = time.process_time_ns()
                wrong = independent_statistics.verify_record(json.loads(packed), seed)
                replay_statistics_ns[kind] += time.process_time_ns() - begin
                if wrong:
                    replay_errors[kind].append(index)
                if index < 4:
                    control_records.append(row)
            chunk = writer.finish()
            chunk_sizes[kind] = chunk["bytes"]
            raw = gzip.decompress((output / chunk["path"]).read_bytes())
            require(raw.count(b"\n") == 128 and hashlib.sha256(raw).hexdigest() == chunk["uncompressed_sha256"],
                    "The complete gzip chunk does not reproduce its records")
    require(replay_errors == errors, "A failed archived outcome was removed in the full replay")
    begin = time.process_time_ns()
    exact_controls = independent_residuals.check_controls(
        {"numerical_control_records": control_records, "symmetry_controls": symmetry}, plan, archived_seeds, archived_generate)
    exact_control_ns = time.process_time_ns() - begin
    forced = []
    for kind in ("wigner", "poisson"):
        begin = time.process_time_ns()
        seed = archived_seeds[kind][0]
        matrix, _, _ = archived_generate(kind, seed, 128)
        values, vectors = np.linalg.eigh(matrix)
        original = numeric.certify(matrix, values, vectors, require_simple=False)
        refined = exact_frobenius.certify(matrix, values, vectors, original)
        statistic = numeric.ratio_interval(refined)
        require(refined["disjoint_intervals"] and refined["eigenvalue_error_bound"] < original["eigenvalue_error_bound"],
                "The forced exact fallback does not refine the archived enclosure")
        row = copy.deepcopy(next(row for row in control_records if row["reference"] == kind and row["index"] == 0))
        row.update(certificate=refined, statistic=statistic, exact_residual_fallback_reason="forced archived preflight only")
        packed = pack_record(row)
        production_ns = time.process_time_ns() - begin
        begin = time.process_time_ns()
        independent = independent_residuals.check_fallback_record(json.loads(packed), seed, archived_generate)
        independent_statistics.verify_record(json.loads(packed), seed)
        integer_replay_ns = time.process_time_ns() - begin
        forced.append({"reference": kind, "archived_index": 0, "complete_record_bytes": len(packed),
                       "production_cpu_nanoseconds": production_ns,
                       "independent_integer_and_rational_replay_nanoseconds": integer_replay_ns,
                       "primary_eigenvalue_error_hex": original["eigenvalue_error_bound"].hex(),
                       "refined_eigenvalue_error_hex": refined["eigenvalue_error_bound"].hex(),
                       "independent_complete_check": independent})
    extrapolated_ns = sum(Fraction(generation_ns[kind] + replay_statistics_ns[kind], 128)
                          * plan["independent_trials"][kind] for kind in ("wigner", "poisson")) + exact_control_ns
    budget_seconds = plan["resource_limits"]["cpu_seconds"]
    headroom_ns = budget_seconds * 1000000000 - extrapolated_ns
    worst_forced_ns = max(row["production_cpu_nanoseconds"] + row["independent_integer_and_rational_replay_nanoseconds"]
                          for row in forced)
    files = sorted(path for path in HERE.iterdir() if path.is_file() and path.suffix == ".py")
    return {
        "schema": "archived-only-prospective-calibration-preflight-v2",
        "status": "passed" if headroom_ns > 0 else "resource_revision_required_before_registration",
        "fresh_reference_matrices_generated": 0, "only_archived_seeds_permitted_by_wrapper": True,
        "archived_source_sha256": hashlib.sha256(archived_raw).hexdigest(),
        "public_future_seed_book_check_without_evaluation": seed_check,
        "archive_records_independently_replayed": 256, "archive_eigenvalue_intervals_checked": 32768,
        "archive_gap_ratios_checked": 32256, "retained_archived_error_indices": errors,
        "new_complete_replay_of_archived_matrices": 256, "replayed_archived_error_indices": replay_errors,
        "archived_generator_calls_including_controls_and_forced_replay": generated_old_calls,
        "largest_archived_complete_record_bytes": max(archived_record_sizes),
        "largest_replayed_complete_record_bytes": max(replay_sizes),
        "largest_forced_fallback_record_bytes": max(row["complete_record_bytes"] for row in forced),
        "prospective_complete_record_bound": 7680,
        "old_128_record_chunk_bytes": chunk_sizes, "corruption_controls": damaged_controls,
        "archived_interval_arithmetic_nanoseconds": archived_statistic_ns,
        "full_generation_numerical_controls_and_storage_nanoseconds": generation_ns,
        "complete_independent_rational_replay_nanoseconds": replay_statistics_ns,
        "fixed_eight_control_integer_audit_nanoseconds": exact_control_ns,
        "fixed_controls": exact_controls, "actual_fallbacks_during_old_replay": actual_fallbacks,
        "forced_archived_exact_fallbacks": forced,
        "linear_extrapolation_including_full_rational_replay_seconds": str(extrapolated_ns / 1000000000),
        "fixed_budget_seconds": budget_seconds, "extrapolated_headroom_seconds": str(headroom_ns / 1000000000),
        "measured_worst_forced_fallback_total_nanoseconds": worst_forced_ns,
        "additional_fallback_cases_fitting_that_linear_time_model": max(0, int(headroom_ns // worst_forced_ns)),
        "runtime_qualification": "Planning extrapolation on unchanged archived seeds only, not a future runtime guarantee; every actual fallback and complete independent replay consumes the hard prospective budget.",
        "script_hashes": {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in files},
        "total_preflight_cpu_nanoseconds": time.process_time_ns() - started,
    }


def main():
    output = HERE / "PREFLIGHT.json"
    previous = json.loads(output.read_text()) if output.exists() else None
    history = previous.get("development_history", []) if previous else []
    if previous:
        history.append({key: value for key, value in previous.items() if key != "development_history"})
    try:
        answer = calculate()
    except BaseException as error:
        failure = {"status": "failed", "exception": type(error).__name__, "message": str(error),
                   "traceback": traceback.format_exc(), "fresh_reference_matrices_generated": 0,
                   "preflight_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   "development_history": history}
        output.write_text(json.dumps(failure, indent=2) + "\n")
        raise
    answer["development_history"] = history
    output.write_text(json.dumps(answer, indent=2) + "\n")
    print(json.dumps({key: answer[key] for key in (
        "status", "fresh_reference_matrices_generated", "largest_replayed_complete_record_bytes",
        "largest_forced_fallback_record_bytes", "linear_extrapolation_including_full_rational_replay_seconds",
        "additional_fallback_cases_fitting_that_linear_time_model", "total_preflight_cpu_nanoseconds")}))


if __name__ == "__main__":
    main()
