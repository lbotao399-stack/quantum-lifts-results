#!/usr/bin/env python3
"""Independent exact rational replay of the frozen one-percent calibration.

No NumPy, SciPy, floating certificate routine, or production binomial routine
is imported. Spectral inclusion and residual arithmetic are separately audited.
"""
import argparse
from fractions import Fraction
import json
from math import comb
from pathlib import Path


def verify(result):
    assert result["matrix_dimension"] == 128
    assert result["trials_per_reference"] == 1024
    assert result["statistic_threshold_rational"] == [12, 25]
    assert result["frozen_scope"]["maximum_false_positive_probability"] == [1, 100]
    assert result["frozen_scope"]["minimum_power"] == [9, 10]
    records = result["raw_spectra"]
    assert len(records) == 2048
    observed = {"wigner": [], "poisson": []}
    threshold = Fraction(12, 25)
    checked_ratios = 0
    for row in records:
        kind = row["reference"]
        assert kind in observed
        assert row["index"] == len(observed[kind])
        values = [Fraction.from_float(float.fromhex(x)) for x in row["eigenvalues_hex"]]
        certificate = row["certificate"]
        error = Fraction.from_float(certificate["eigenvalue_error_bound"])
        assert error > 0
        lower = [Fraction.from_float(x) for x in certificate["lower"]]
        upper = [Fraction.from_float(x) for x in certificate["upper"]]
        assert len(values) == len(lower) == len(upper) == 128
        for value, lo, hi in zip(values, lower, upper):
            assert lo <= value - error and value + error <= hi
        assert all(upper[i] < lower[i+1] for i in range(127))
        assert lower[0] > 0
        gap_lower = [lower[i+1] - upper[i] for i in range(127)]
        gap_upper = [upper[i+1] - lower[i] for i in range(127)]
        lo = sum((min(gap_lower[i:i+2]) / max(gap_upper[i:i+2])
                  for i in range(126)), Fraction(0)) / 126
        hi = sum((min(Fraction(1), min(gap_upper[i:i+2]) / max(gap_lower[i:i+2]))
                  for i in range(126)), Fraction(0)) / 126
        given_lo = Fraction.from_float(row["statistic"]["mean_lower"])
        given_hi = Fraction.from_float(row["statistic"]["mean_upper"])
        assert 0 <= given_lo <= lo <= hi <= given_hi <= 1
        assert given_hi - given_lo < Fraction(1, 1000000)
        assert row["statistic"]["ratio_count"] == 126
        decision = ("random" if given_lo > threshold else
                    "structured" if given_hi < threshold else "undecidable")
        assert decision == row["statistic"]["decision"]
        expected = "random" if kind == "wigner" else "structured"
        observed[kind].append(decision != expected)
        checked_ratios += 126
    assert len(observed["wigner"]) == len(observed["poisson"]) == 1024
    acceptance = []
    for key, kind, denominator, cutoff in [
        ("false_positives", "poisson", 100, 4),
        ("missed_random_references", "wigner", 10, 83),
    ]:
        count = sum(observed[kind])
        numerator = sum(comb(1024, j) * (denominator-1)**(1024-j)
                        for j in range(count+1))
        full_denominator = denominator**1024
        cutoff_tail = sum(comb(1024, j) * (denominator-1)**(1024-j)
                          for j in range(cutoff+1))
        next_tail = cutoff_tail + comb(1024, cutoff+1) * (denominator-1)**(1023-cutoff)
        assert 40 * cutoff_tail <= full_denominator < 40 * next_tail
        saved = result["exact_binomial_tests"][key]
        assert saved["errors"] == count and saved["trials"] == 1024
        assert saved["error_probability_numerator"] == 1
        assert saved["error_probability_denominator"] == denominator
        assert saved["alpha_numerator"] == 1 and saved["alpha_denominator"] == 40
        assert int(saved["tail_numerator"]) == numerator
        assert int(saved["tail_denominator"]) == full_denominator
        accepted = 40 * numerator <= full_denominator
        assert saved["passes"] == accepted == (count <= cutoff)
        acceptance.append(accepted)
    assert result["calibration_passed"] == all(acceptance)
    return {
        "all_statistics_independently_replayed": True,
        "arithmetic": "exact rational arithmetic on stored IEEE values",
        "spectra_checked": 2048,
        "eigenvalues_checked": 262144,
        "gap_ratios_checked": checked_ratios,
        "threshold_rational": [12, 25],
        "false_positives": sum(observed["poisson"]),
        "misses": sum(observed["wigner"]),
        "false_positive_count_limit": 4,
        "miss_count_limit": 83,
        "simultaneous_confidence_coverage_lower_bound": [19, 20],
        "calibration_passed": all(acceptance),
        "scope": "Complete rational interval propagation, classifications, fixed denominators and exact binomial inference. Eigenvector residual theorem and arithmetic are audited separately.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    answer = verify(json.loads(args.results.read_text()))
    args.out.write_text(json.dumps(answer, indent=2) + "\n")
    print(json.dumps(answer, sort_keys=True))


if __name__ == "__main__":
    main()
