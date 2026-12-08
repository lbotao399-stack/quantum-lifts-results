#!/usr/bin/env python3
"""Audit the frozen L-G02 probability threshold using exact integers only.

Reads the unchanged scope and the archived original complete experiment.
No new reference trial is drawn and no scoring file is modified.
"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import comb
from pathlib import Path
import tarfile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def tail(errors, trials, probability):
    numerator = sum(comb(trials, j) * probability.numerator ** j
                    * (probability.denominator - probability.numerator) ** (trials - j)
                    for j in range(errors + 1))
    denominator = probability.denominator ** trials
    return numerator, denominator


def record(errors, trials, probability):
    numerator, denominator = tail(errors, trials, probability)
    return {
        "errors": errors, "trials": trials,
        "null_error_probability": str(probability),
        "one_sided_alpha": "1/40",
        "exact_lower_tail_numerator": str(numerator),
        "exact_lower_tail_denominator": str(denominator),
        "passes_exact_test_40_times_numerator_at_most_denominator": 40 * numerator <= denominator,
        "signed_difference_40_times_numerator_minus_denominator": str(40 * numerator - denominator),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scope", type=Path, required=True)
    parser.add_argument("--results-archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("binomial.json"))
    args = parser.parse_args()
    scope_bytes = args.scope.read_bytes()
    scope = json.loads(scope_bytes)
    maximum = scope["chaos"]["calibration_maximum_false_positive_probability"]
    minimum = scope["chaos"]["calibration_minimum_power_against_declared_finite_models"]
    false_positive_probability = Fraction(maximum["numerator"], maximum["denominator"])
    power = Fraction(minimum["numerator"], minimum["denominator"])
    assert false_positive_probability == Fraction(1, 100)
    assert power == Fraction(9, 10)
    with tarfile.open(args.results_archive, "r:gz") as archive:
        handle = archive.extractfile("results/RESULTS.json")
        assert handle is not None
        results_bytes = handle.read()
    results = json.loads(results_bytes)
    assert results["matrix_dimension"] == 128
    assert len(results["raw_spectra"]) == 256
    counts = Counter()
    errors = Counter()
    for row in results["raw_spectra"]:
        kind = row["reference"]
        assert kind in ("wigner", "poisson")
        assert row["index"] == counts[kind]
        counts[kind] += 1
        expected = "structured" if kind == "poisson" else "random"
        errors[kind] += row["statistic"]["decision"] != expected
    assert counts == {"poisson": 128, "wigner": 128}
    assert errors == {"poisson": 1, "wigner": 0}
    required_false_positive = record(errors["poisson"], counts["poisson"], false_positive_probability)
    required_power = record(errors["wigner"], counts["wigner"], 1 - power)
    hypothetical_zero_errors = record(0, counts["poisson"], false_positive_probability)
    original_false_positive = record(errors["poisson"], counts["poisson"], Fraction(1, 20))
    assert not required_false_positive["passes_exact_test_40_times_numerator_at_most_denominator"]
    assert not hypothetical_zero_errors["passes_exact_test_40_times_numerator_at_most_denominator"]
    assert required_power["passes_exact_test_40_times_numerator_at_most_denominator"]
    assert original_false_positive["passes_exact_test_40_times_numerator_at_most_denominator"]
    # Explicit integer forms of the two decisive failed inequalities.
    assert 40 * 227 * 99 ** 127 > 100 ** 128
    assert 40 * 99 ** 128 > 100 ** 128
    assert 40 * 147 * 19 ** 127 <= 20 ** 128
    assert 40 * 9 ** 128 <= 10 ** 128
    output = {
        "exact_audit_passed": True,
        "scope_sha256": digest(scope_bytes),
        "results_archive_sha256": digest(args.results_archive.read_bytes()),
        "results_member_sha256": digest(results_bytes),
        "code_sha256": digest(Path(__file__).read_bytes()),
        "frozen_maximum_false_positive_probability": str(false_positive_probability),
        "frozen_minimum_power": str(power),
        "declared_per_test_alpha": "1/40",
        "observed_false_positives": 1, "observed_misses": 0,
        "structured_trials": 128, "random_trials": 128,
        "required_false_positive_test": required_false_positive,
        "required_power_test": required_power,
        "even_zero_false_positives_would_fail": hypothetical_zero_errors,
        "original_weaker_five_percent_test": original_false_positive,
        "decisive_exact_inequalities": [
            "40 * 227 * 99^127 > 100^128",
            "40 * 99^128 > 100^128",
            "40 * 147 * 19^127 <= 20^128",
            "40 * 9^128 <= 10^128",
        ],
        "observed_fraction_is_not_a_probability_upper_bound": "1/128 < 1/100 does not establish that the ensemble false-positive probability is at most 1/100.",
        "unchanged_L_G02_gate_satisfied": False,
        "recommended_gate_status": "revoked",
        "recommended_earned_points": 0,
        "new_samples_generated": 0,
    }
    args.out.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"exact_audit_passed": True,
                      "frozen_false_positive_test_passes": False,
                      "even_zero_errors_passes": False,
                      "frozen_power_test_passes": True,
                      "output_sha256": digest(args.out.read_bytes())}))


if __name__ == "__main__":
    main()
