#!/usr/bin/env python3
"""Exact prospective sample design and unchanged historical-data comparison.

This reads only the archived 2026-12-04 results. It never imports a matrix
generator and never reads or evaluates a new seed.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import tarfile

from binomial import exact_probability, exact_test, full_seed_domain_check
from registration import HERE, ROOT, authenticate_inputs, require


def fraction_record(value):
    return {"numerator": str(value.numerator), "denominator": str(value.denominator)}


def calculate():
    authenticate_inputs()
    design = {}
    for label, trials, denominator, cutoff, alternative in (
            ("false_positives", 32768, 100, 292, 128),
            ("missed_random_references", 512, 10, 37, 20)):
        accepted = exact_test(trials, cutoff, denominator)
        rejected = exact_test(trials, cutoff + 1, denominator)
        corrected = full_seed_domain_check(trials, cutoff, denominator)
        require(accepted["passes"] and not rejected["passes"] and corrected["passes_with_domain_correction"],
                "A prospective cutoff is not maximal or its disjoint-domain correction fails")
        probability = exact_probability(trials, cutoff, alternative)
        lower = probability.numerator * 1000000 // probability.denominator
        require(Fraction(lower, 1000000) < probability < Fraction(lower + 1, 1000000),
                "The exact planning probability bracket fails")
        design[label] = {
            "last_passing_count": accepted, "first_failing_count": rejected,
            "full_original_seed_domain_check": corrected,
            "planning_error_probability": [1, alternative],
            "planning_acceptance_probability": fraction_record(probability),
            "strict_planning_probability_bracket": [[lower, 1000000], [lower + 1, 1000000]],
        }
    joint = (exact_probability(32768, 292, 128) + exact_probability(512, 37, 20) - 1)
    require(joint > Fraction(976801, 1000000), "The stated joint planning bound fails")
    archive_path = ROOT / "algorithms/chaos_calibration_20261204/results-complete.tar.gz"
    with tarfile.open(archive_path, "r:gz") as archive:
        old_raw = archive.extractfile("results/RESULTS.json").read()
    old = json.loads(old_raw)
    errors = {"wigner": [], "poisson": []}
    counts = {"wigner": 0, "poisson": 0}
    for row in old["raw_spectra"]:
        kind = row["reference"]
        require(row["index"] == counts[kind], "The archived trial order is incomplete")
        counts[kind] += 1
        expected = "random" if kind == "wigner" else "structured"
        if row["statistic"]["decision"] != expected:
            errors[kind].append(row["index"])
    require(counts == {"wigner": 128, "poisson": 128}
            and errors == {"wigner": [], "poisson": [86]}, "The retained unsuccessful history differs")
    old_tests = {"false_positives": exact_test(128, 1, 20), "missed_random_references": exact_test(128, 0, 20)}
    unchanged_tests = {"false_positives": exact_test(128, 1, 100), "missed_random_references": exact_test(128, 0, 10)}
    even_zero = exact_test(128, 0, 100)
    require(all(row["passes"] for row in old_tests.values())
            and not unchanged_tests["false_positives"]["passes"]
            and unchanged_tests["missed_random_references"]["passes"] and not even_zero["passes"],
            "The unchanged same-evidence comparison fails")
    old_cpu = Fraction(str(old["cpu_seconds"]))
    record_bound = 33280 * (7680 + 64) + 130 * 64
    complete_bound = record_bound + 8388608
    require(complete_bound < 268435456, "The fixed storage design is infeasible")
    return {
        "schema": "exact-prospective-calibration-design-v2", "fresh_reference_samples_generated": 0,
        "fixed_trials": {"poisson": 32768, "wigner": 512}, "matrix_dimension": 128,
        "threshold": [23, 50], "one_sided_alpha_each": [1, 40],
        "maximum_false_positive_probability": [1, 100], "minimum_power": [9, 10],
        "exact_cutoffs": design,
        "joint_planning_acceptance_lower_bound": fraction_record(joint),
        "joint_planning_acceptance_strictly_above": [976801, 1000000],
        "planning_scope": "These are exact design probabilities at explicitly assumed alternatives, not measurements or promises about the future reference error rates.",
        "same_evidence_comparison": {
            "archive_sha256": hashlib.sha256(archive_path.read_bytes()).hexdigest(),
            "results_sha256": hashlib.sha256(old_raw).hexdigest(),
            "complete_trial_counts": counts, "all_old_error_indices": errors,
            "old_registered_weaker_tests": old_tests,
            "unchanged_required_scientific_tests": unchanged_tests,
            "even_zero_old_false_positives_fails": even_zero,
            "old_award_valid_under_unchanged_scope": False,
            "old_trials_reused_in_new_denominators": 0,
            "old_budget": {"cpu_workers": 1, "cpu_seconds": 120, "artifact_bytes": 20971520},
            "experiment_v2_budget": {"cpu_workers": 1, "cpu_seconds": 1200, "wall_seconds": 1800,
                                     "maximum_resident_bytes": 1073741824, "artifact_bytes": 268435456},
            "same_old_evidence_earns_zero_under_both_resource_versions": True,
            "scientific_gate_scope_policy_and_weights_changed": False,
        },
        "feasibility_without_fresh_samples": {
            "complete_spectral_intervals": 4259840, "complete_adjacent_gap_ratios": 4193280,
            "dense_cubic_size_units": 33280 * 128 ** 3,
            "cubic_unit_qualification": "An input-size operation-count scale, not a claim about the exact BLAS or eigensolver flop count.",
            "archived_cpu_seconds_decimal": str(old["cpu_seconds"]),
            "balanced_per_trial_linear_extrapolation_seconds": fraction_record(old_cpu * 130),
            "per_family_allocation_of_entire_old_runtime_extrapolation_seconds": fraction_record(old_cpu * 260),
            "timing_qualification": "Planning extrapolations only. Fixed-size matrix work streams sequentially; exact fallbacks and their independent replay also consume the hard v2 budget. Exhaustion fails the trial.",
            "maximum_record_bytes": 7680, "maximum_overhead_per_record": 64,
            "complete_record_chunks": 130, "maximum_chunk_header_overhead": 130 * 64,
            "enforced_record_storage_bound": record_bound,
            "metadata_reservation_bytes": 8388608, "complete_enforced_storage_bound": complete_bound,
            "artifact_cap_bytes": 268435456, "storage_headroom_bytes": 268435456 - complete_bound,
            "memory_method": "One matrix, its complete eigensystem and one record at a time; only the eight fixed controls and the public seed book are retained in memory.",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "DESIGN.json")
    args = parser.parse_args()
    answer = calculate()
    args.out.write_text(json.dumps(answer, indent=2) + "\n")
    print(json.dumps({"exact_design_passed": True, "fresh_reference_samples_generated": 0,
                      "false_positive_cutoff": 292, "miss_cutoff": 37,
                      "artifact_sha256": hashlib.sha256(args.out.read_bytes()).hexdigest()}))


if __name__ == "__main__":
    main()
