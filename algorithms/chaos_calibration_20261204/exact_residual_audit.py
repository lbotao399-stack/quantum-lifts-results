#!/usr/bin/env python3
"""Independent integer audit of the preregistered numerical controls.

The frozen generator supplies inputs, and NumPy reconstructs saved eigenvectors.
No floating certificate routine is called. Every residual and orthogonality
entry in the eight prospectively selected control matrices is recomputed over
the integers. This is independent of the production roundoff/error kernel,
not an independent random-matrix generator or eigensolver.
"""
from __future__ import annotations

import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np
from flint import fmpz_mat

# This imported function only materializes the immutable dyadic input.
from run import generate


def integer_matrix(array):
    rows = [[float(x).as_integer_ratio() for x in row] for row in array]
    denominator = max(d for row in rows for _, d in row)
    assert denominator & (denominator - 1) == 0
    return fmpz_mat([[n * (denominator // d) for n, d in row] for row in rows]), denominator


def max_abs(matrix):
    return max(abs(int(matrix[i, j])) for i in range(matrix.nrows()) for j in range(matrix.ncols()))


def audit(results):
    started = time.process_time_ns()
    here = Path(__file__).resolve().parent
    result = json.loads(results.read_text())
    plan = json.loads((here / "PLAN.json").read_text())
    seeds = json.loads((here / "SEEDS.json").read_text())
    assert plan["numerical_certificate"]["alternate_solver_indices_per_reference"] == [0, 1, 2, 3]
    for name, digest in result["registration_files_sha256"].items():
        assert hashlib.sha256((here / name).read_bytes()).hexdigest() == digest
    rows = []
    symmetry = {}
    for kind in ("wigner", "poisson"):
        selected = [r for r in result["raw_spectra"] if r["reference"] == kind and r["index"] < 4]
        assert [r["index"] for r in selected] == [0, 1, 2, 3]
        for record in selected:
            matrix, digest, _ = generate(kind, seeds[kind][record["index"]], 128)
            assert digest == record["input_sha256"]
            values, vectors = np.linalg.eigh(matrix)
            assert [float(v).hex() for v in values] == record["eigenvalues_hex"]
            a, ad = integer_matrix(matrix)
            v, vd = integer_matrix(vectors)
            diagonal, ld = integer_matrix(np.diag(values))
            denominator = max(ad, ld)
            residual = (a * v) * (denominator // ad) - (v * diagonal) * (denominator // ld)
            residual_max = Fraction(max_abs(residual), denominator * vd)
            orthogonality = v.transpose() * v - fmpz_mat(np.eye(128, dtype=int).tolist()) * (vd * vd)
            orthogonality_max = Fraction(max_abs(orthogonality), vd * vd)
            certificate = record["certificate"]
            residual_bound = Fraction.from_float(certificate["residual_max"]) + Fraction.from_float(certificate["residual_entry_roundoff"])
            orthogonality_bound = Fraction.from_float(certificate["orthogonality_max"]) + Fraction.from_float(certificate["orthogonality_entry_roundoff"])
            assert residual_max <= residual_bound
            assert orthogonality_max <= orthogonality_bound
            rows.append({"reference": kind, "index": record["index"], "input_sha256": digest,
                         "exact_residual_entry_max": str(residual_max),
                         "exact_orthogonality_entry_max": str(orthogonality_max),
                         "every_residual_and_orthogonality_entry_checked": True,
                         "production_bounds_contain_exact_entries": True})
            if record["index"] == 0:
                first_vectors, first_denominator = v, vd
            if record["index"] == 1:
                # Scalar centering cancels exactly between distinct true
                # eigenvectors. Reproduce its exact value before checking
                # the stored perturbation margin for approximate columns.
                shift = int(round(float(np.trace(matrix)) / 128))
                b, bd = integer_matrix(matrix - shift * np.eye(128))
                couplings = first_vectors.transpose() * b * first_vectors
                coupling_denominator = first_denominator ** 2 * bd
                proof = result["symmetry_controls"][kind]
                bound = Fraction.from_float(proof["coupling_entry_error_bound"])
                edges = proof["certified_spanning_tree"]
                assert len(edges) == 127
                reached = {0}
                margins = []
                for i, j, _ in edges:
                    assert i in reached and j not in reached
                    reached.add(j)
                    exact_coupling = Fraction(abs(int(couplings[i, j])), coupling_denominator)
                    assert exact_coupling > bound
                    margins.append(exact_coupling - bound)
                assert reached == set(range(128))
                symmetry[kind] = {"exact_integer_couplings_checked": 127,
                                  "connected_vertices": 128,
                                  "minimum_exact_margin": str(min(margins))}

    # Exact generalized characteristic polynomial, retaining both states.
    g = plan["protected_physical_benchmark"]["source_metric"]
    c = plan["protected_physical_benchmark"]["product_metric"]
    leading = g[0][0]*g[1][1] - g[0][1]*g[1][0]
    linear = -(c[0][0]*g[1][1] + g[0][0]*c[1][1] - c[0][1]*g[1][0] - g[0][1]*c[1][0])
    constant = c[0][0]*c[1][1] - c[0][1]*c[1][0]
    assert g[0][0] > 0 and leading > 0
    assert linear == -152 * leading and constant == 4480 * leading
    assert (40 + 112, 40 * 112) == (152, 4480)
    return {"schema": "independent-integer-calibration-audit-v1",
            "registration_sha": result["registration_sha"],
            "results_sha256": hashlib.sha256(results.read_bytes()).hexdigest(),
            "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "integer_residual_matrices": 8, "integer_entries_checked": 8 * 128 * 128 * 2,
            "controls": rows, "exact_symmetry_couplings": symmetry,
            "physical_characteristic_polynomial_coefficients": [leading, linear, constant],
            "physical_exact_eigenvalues": [40, 112],
            "accepted": True,
            "cpu_seconds": (time.process_time_ns() - started)/10**9,
            "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "scope": "Independent exact integer residual/orthogonality and connected-coupling checks on all eight preregistered numerical controls; complete physical generalized determinant. No target spectrum or new reference trial."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    answer = audit(args.results)
    args.out.write_text(json.dumps(answer, indent=2) + "\n")
    print(json.dumps({k: answer[k] for k in ("accepted", "integer_entries_checked", "cpu_seconds", "max_rss_kib")}))
