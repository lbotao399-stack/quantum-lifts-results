#!/usr/bin/env python3
"""Independent integer and rational audit of the December 11 calibration.

Only the frozen seed-to-dyadic-matrix generator is shared with production.
A different LAPACK driver supplies an independent binary eigenvector frame
for the saved eigenvalues. Both are then treated as exact dyadic inputs.
No production certificate or statistical routine is called: all residual
and orthogonality entries are multiplied over Z, and every interval and
binomial inequality is checked over Q. Bitwise eigensolver agreement is
unnecessary: the exact residual proves the saved spectral enclosure.
"""
from __future__ import annotations

import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
from math import comb
from pathlib import Path
import resource
import subprocess
import sys
import time

import numpy as np
import scipy.linalg
from flint import fmpz_mat


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fraction(value):
    return Fraction.from_float(float(value))


def integer_matrix(array):
    values = [[float(x).as_integer_ratio() for x in row] for row in array]
    denominator = max(d for row in values for _, d in row)
    require(denominator & (denominator - 1) == 0, "nondyadic input")
    return fmpz_mat([[n * (denominator // d) for n, d in row]
                    for row in values]), denominator


def largest_entry(matrix):
    return max(abs(int(matrix[i, j]))
               for i in range(matrix.nrows()) for j in range(matrix.ncols()))


def check_statistics(record):
    cert = record["certificate"]
    values = [fraction(float.fromhex(s)) for s in record["eigenvalues_hex"]]
    low = list(map(fraction, cert["lower"]))
    high = list(map(fraction, cert["upper"]))
    require(len(values) == len(low) == len(high) == 128, "missing eigenvalue")
    radius = fraction(cert["eigenvalue_error_bound"])
    for value, left, right in zip(values, low, high):
        require(left <= value - radius <= value + radius <= right,
                "non-outward eigenvalue interval")
    require(all(high[i] < low[i + 1] for i in range(127)), "overlapping levels")
    lower_gaps = [low[i + 1] - high[i] for i in range(127)]
    upper_gaps = [high[i + 1] - low[i] for i in range(127)]
    lower_ratios = [min(lower_gaps[i], lower_gaps[i + 1]) /
                    max(upper_gaps[i], upper_gaps[i + 1]) for i in range(126)]
    upper_ratios = [min(Fraction(1), min(upper_gaps[i], upper_gaps[i + 1]) /
                    max(lower_gaps[i], lower_gaps[i + 1])) for i in range(126)]
    left, right = (fraction(record["statistic"][key])
                   for key in ("mean_lower", "mean_upper"))
    require(left <= sum(lower_ratios) / 126 <= sum(upper_ratios) / 126 <= right,
            "gap-ratio enclosure invalid")
    require(right - left < Fraction(1, 1000000), "statistic uncertainty too wide")
    label = "random" if left > Fraction(12, 25) else (
        "structured" if right < Fraction(12, 25) else "undecidable")
    require(record["statistic"]["decision"] == label, "wrong classification")
    return label


def tail(errors, trials, denominator):
    numerator = sum(comb(trials, j) * (denominator - 1) ** (trials - j)
                    for j in range(errors + 1))
    total = denominator ** trials
    return numerator, total


def acceptance_limit(denominator):
    last = -1
    for errors in range(1025):
        numerator, total = tail(errors, 1024, denominator)
        if 40 * numerator > total:
            return last
        last = errors
    raise ValueError("unexpected unbounded acceptance")


def audit(calibration, results, output):
    start = time.monotonic_ns()
    cpu = time.process_time_ns()
    root = Path(__file__).resolve().parents[4]
    result = json.loads(results.read_text())
    plan = json.loads((calibration / "PLAN.json").read_text())
    seeds = json.loads((calibration / "SEEDS.json").read_text())
    require(plan["matrix_dimension"] == 128, "wrong matrix size")
    require(plan["independent_trials_per_reference"] == 1024, "wrong sample count")
    require(plan["statistic"]["threshold_rational"] == [12, 25], "wrong threshold")
    require(plan["acceptance"]["maximum_false_positive_probability"] == [1, 100],
            "wrong frozen false-positive requirement")
    require(plan["acceptance"]["minimum_power"] == [9, 10], "wrong power")
    require(plan["acceptance"]["one_sided_binomial_alpha_each"] == [1, 40],
            "wrong confidence test")
    for name in plan["registration_files"]:
        local = calibration / name
        relative = local.relative_to(root).as_posix()
        published = subprocess.check_output(
            ["git", "show", result["registration_sha"] + ":" + relative], cwd=root)
        require(published == local.read_bytes(), "registration changed: " + name)
        require(hashlib.sha256(published).hexdigest() ==
                result["registration_files_sha256"][name], "wrong source hash")
    require(len(seeds["wigner"]) == len(seeds["poisson"]) == 1024, "seed count")
    require(len(set(seeds["wigner"] + seeds["poisson"])) == 2048, "duplicate seeds")
    require(len(result["raw_spectra"]) == 2048, "incomplete calibration")
    sys.path.insert(0, str(calibration))
    spec = importlib.util.spec_from_file_location("frozen_calibration_inputs", calibration / "run.py")
    inputs = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(inputs)
    identity = fmpz_mat(np.eye(128, dtype=int).tolist())
    counts = {"wigner": 0, "poisson": 0}
    errors = {"wigner": 0, "poisson": 0}
    first = {}
    checked = []
    symmetries = {}
    for record in result["raw_spectra"]:
        kind = record["reference"]
        require(kind in counts, "unknown model")
        index = record["index"]
        require(index == counts[kind] and index < 1024, "reordered or repeated trial")
        counts[kind] += 1
        matrix, digest, _ = inputs.generate(kind, seeds[kind][index], 128)
        require(digest == record["input_sha256"], "matrix hash mismatch")
        alternate_values, vectors = scipy.linalg.eigh(matrix, driver="ev")
        values = np.array([float.fromhex(x) for x in record["eigenvalues_hex"]])
        require(np.all(np.isfinite(alternate_values)) and np.all(np.isfinite(vectors)),
                "invalid independent eigensystem")
        require(np.all(np.diff(values) > 0), "unordered saved spectrum")
        a, ad = integer_matrix(matrix)
        v, vd = integer_matrix(vectors)
        diagonal, ld = integer_matrix(np.diag(values))
        common = max(ad, ld)
        residual = (a * v) * (common // ad) - (v * diagonal) * (common // ld)
        defect = v.transpose() * v - identity * (vd * vd)
        residual_max = Fraction(largest_entry(residual), common * vd)
        defect_max = Fraction(largest_entry(defect), vd * vd)
        cert = record["certificate"]
        # The saved residual entries refer to the producer's eigenvectors.
        # This independent frame is checked directly against the saved
        # eigenvalue radius, without requiring the two frames to be equal.
        shift = cert["centering_shift"]
        row_bound = max(sum(abs(Fraction(int(a[i, j]), ad) -
                                   (shift if i == j else 0)) for j in range(128))
                        for i in range(128))
        eigen_bound = max(abs(fraction(x) - shift) for x in values)
        exact_error = 128 * residual_max + (row_bound + eigen_bound) * 128 * defect_max
        require(128 * defect_max < 1, "singular eigenvector frame")
        require(exact_error <= fraction(cert["eigenvalue_error_bound"]),
                f"complete exact spectral error exceeds published radius: {kind}[{index}]")
        label = check_statistics(record)
        expected = "random" if kind == "wigner" else "structured"
        errors[kind] += label != expected
        if index == 0:
            first[kind] = (v, vd, residual_max, defect_max, cert)
        if index == 1:
            first_v, first_d, first_residual, first_defect, first_cert = first[kind]
            couplings = first_v.transpose() * (a - identity * (shift * ad)) * first_v
            coupling_d = first_d ** 2 * ad
            evidence = result["symmetry_controls"][kind]
            edge_error = fraction(evidence["coupling_entry_error_bound"])
            separation = min(fraction(first_cert["lower"][i + 1]) -
                             fraction(first_cert["upper"][i]) for i in range(127))
            require(separation > 0, "uncertified first spectral gap")
            first_delta = 128 * first_defect
            distance = first_delta + 48 * first_residual / separation
            exact_edge_error = row_bound * distance * (2 + first_delta)
            edge_error = max(edge_error, exact_edge_error)
            reached = {0}
            margins = []
            edges = evidence["certified_spanning_tree"]
            require(len(edges) == 127, "incomplete symmetry tree")
            for i, j, _ in edges:
                require(i in reached and j not in reached, "nonspanning symmetry edge")
                reached.add(j)
                margin = Fraction(abs(int(couplings[i, j])), coupling_d) - edge_error
                require(margin > 0, "uncertified symmetry edge")
                margins.append(margin)
            require(reached == set(range(128)), "disconnected commutant")
            symmetries[kind] = {"exact_edges": 127, "vertices": 128,
                                "exact_eigenvector_distance_bound": str(distance),
                                "exact_coupling_error_bound": str(exact_edge_error),
                                "minimum_exact_margin": str(min(margins))}
        checked.append({"reference": kind, "index": index, "input_sha256": digest,
                        "residual_entry_max": str(residual_max),
                        "orthogonality_entry_max": str(defect_max),
                        "complete_spectral_error": str(exact_error), "decision": label})
        if len(checked) % 128 == 0:
            output.parent.mkdir(parents=True, exist_ok=True)
            output.with_suffix(".progress.json").write_text(json.dumps(
                {"complete_matrices": len(checked), "total": 2048}) + "\n")
    require(counts == {"wigner": 1024, "poisson": 1024}, "omitted observations")
    require((acceptance_limit(100), acceptance_limit(10)) == (4, 83), "wrong exact cutoffs")
    binomial = {}
    for key, kind, denominator in (("false_positives", "poisson", 100),
                                   ("missed_random_references", "wigner", 10)):
        numerator, total = tail(errors[kind], 1024, denominator)
        saved = result["exact_binomial_tests"][key]
        require(saved["errors"] == errors[kind] and saved["trials"] == 1024, "wrong error count")
        require(int(saved["tail_numerator"]) == numerator and
                int(saved["tail_denominator"]) == total, "wrong exact binomial tail")
        passed = 40 * numerator <= total
        require(saved["passes"] == passed, "wrong binomial decision")
        binomial[key] = {"errors": errors[kind], "trials": 1024,
                         "null_error_probability": "1/" + str(denominator),
                         "tail_numerator": str(numerator), "tail_denominator": str(total),
                         "passes": passed}
    g = plan["protected_physical_benchmark"]["source_metric"]
    c = plan["protected_physical_benchmark"]["product_metric"]
    leading = g[0][0] * g[1][1] - g[0][1] * g[1][0]
    linear = -(c[0][0] * g[1][1] + g[0][0] * c[1][1] -
               c[0][1] * g[1][0] - g[0][1] * c[1][0])
    constant = c[0][0] * c[1][1] - c[0][1] * c[1][0]
    require(g[0][0] > 0 and leading > 0, "physical metric not positive")
    require(linear == -152 * leading and constant == 4480 * leading,
            "physical characteristic polynomial")
    require(result["controls"]["physical_exact_values"] == [40, 112], "physical eigenvalues")
    require(result["controls"]["degenerate_spacing_sample_rejected"] is True, "null-mode control")
    require(result["corrupted_eigenvalue_rejected"] is True, "corruption control")
    require(result["target_spectrum_computed"] is False, "reference/target conflation")
    passed = all(item["passes"] for item in binomial.values())
    require(result["calibration_passed"] == passed, "aggregate decision")
    review = {"schema": "independent-complete-integer-calibration-audit-v1",
              "registration_sha": result["registration_sha"],
              "results_sha256": hashlib.sha256(results.read_bytes()).hexdigest(),
              "reviewer_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "input_generation_shared": True, "production_certificate_imported": False,
              "independent_eigensolver": "scipy.linalg.eigh(driver='ev'); production uses numpy.linalg.eigh",
              "complete_eigensystems": 2048, "exact_residual_and_orthogonality_entries": 2048 * 2 * 128 * 128,
              "eigenvalue_intervals": 2048 * 128, "exact_gap_ratios": 2048 * 126,
              "symmetry_controls": symmetries, "binomial_tests": binomial,
              "physical_characteristic_polynomial_coefficients": [leading, linear, constant],
              "physical_exact_eigenvalues": [40, 112], "calibration_passed": passed,
              "verification_passed": True, "records": checked,
              "cpu_nanoseconds": time.process_time_ns() - cpu,
              "wall_nanoseconds": time.monotonic_ns() - start,
              "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              "scope": "Entire finite reference calibration, not a physical chaos or target-survival claim."}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(review, indent=2) + "\n")
    print(json.dumps({key: review[key] for key in (
        "verification_passed", "calibration_passed", "complete_eigensystems",
        "exact_residual_and_orthogonality_entries", "cpu_nanoseconds")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--calibration", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    audit(args.calibration.resolve(), args.results.resolve(), args.out.resolve())
