#!/usr/bin/env python3
"""Reproduce the exact complete protected/null control receipt.

This verifies rational basis changes, integer eigenvector identities, and
retained control records. It does not call a floating eigensolver or the
production numerical-certificate code.
"""
import argparse
from fractions import Fraction
import hashlib
from itertools import permutations
import json
from math import prod
from pathlib import Path


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def multiply(left, right):
    return [[sum((x*y for x, y in zip(row, column)), Fraction(0))
             for column in zip(*right)] for row in left]


def determinant(matrix):
    return sum((-1)**sum(order[i] > order[j]
                        for i in range(len(order)) for j in range(i+1, len(order)))
               * prod(matrix[i][j] for i, j in enumerate(order))
               for order in permutations(range(len(matrix))))


def verify(results):
    here = Path(__file__).resolve().parent
    root = here.parents[1]
    plan = json.loads((here / "PLAN.json").read_text())
    result = json.loads(results.read_text())
    source = root / plan["protected_physical_benchmark"]["input"]
    assert hashlib.sha256(source.read_bytes()).hexdigest() == plan["protected_physical_benchmark"]["sha256"]
    packet = json.loads(source.read_text())
    metric = [[Fraction(x) for x in row] for row in packet["radial_gram"]]
    product_metric = [[Fraction(x) for x in row] for row in packet["product_radial_gram"]]
    change = [[Fraction(1), -Fraction(1, 24)], [Fraction(0), Fraction(1)]]
    assert determinant(change) == 1
    changed_metric = multiply(multiply(transpose(change), metric), change)
    changed_product = multiply(multiply(transpose(change), product_metric), change)
    assert changed_metric == [[46080, 0], [0, 6720]]
    assert changed_product == [[5160960, 0], [0, 268800]]
    assert [changed_product[i][i] / changed_metric[i][i] for i in range(2)] == [112, 40]
    leading = determinant(metric)
    linear = -(product_metric[0][0]*metric[1][1] + metric[0][0]*product_metric[1][1]
               - product_metric[0][1]*metric[1][0] - metric[0][1]*product_metric[1][0])
    constant = determinant(product_metric)
    assert [leading, linear, constant] == [309657600, -47067955200, 1387266048000]
    null = [[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 2, 0], [0, 0, 0, 3]]
    basis = [[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    diagonal = [[0, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 3]]
    assert determinant(basis) == 2
    assert multiply(null, basis) == multiply(basis, diagonal)
    controls = result["controls"]
    assert controls["physical_exact_values"] == [40, 112]
    assert controls["physical_usable_gap_triples"] == 0
    assert controls["physical_spacing_inference"] is False
    assert controls["null_exact_rank"] == 3
    assert controls["null_exact_vector"] == [1, -1, 0, 0]
    assert controls["degenerate_spacing_sample_rejected"]
    assert result["corrupted_eigenvalue_rejected"]
    assert all(abs(Fraction(value)-exact) < Fraction(1, 2**35)
               for value, exact in zip(controls["physical_values"], [40, 112]))
    assert Fraction(controls["physical_generalized_residual"]) < Fraction(1, 2**25)
    for kind in ["wigner", "poisson"]:
        selected = [row for row in result["raw_spectra"] if row["reference"] == kind
                    and row["independent_solver_and_basis"]]
        assert [row["index"] for row in selected] == [0, 1, 2, 3]
        assert all(row["independent_solver_and_basis"]["exact_input_reconstruction"]
                   and row["independent_solver_and_basis"]["all_intervals_agree"]
                   for row in selected)
    return {
        "accepted": True,
        "arithmetic": "exact rational basis change and integer polynomial checks; no floating eigensolver used in this check",
        "registration_sha": result["registration_sha"],
        "protected_input_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "results_sha256": hashlib.sha256(results.read_bytes()).hexdigest(),
        "changed_source_metric": [[str(v) for v in row] for row in changed_metric],
        "changed_product_metric": [[str(v) for v in row] for row in changed_product],
        "generalized_characteristic_polynomial": [int(leading), int(linear), int(constant)],
        "physical_eigenvalues": [40, 112],
        "physical_spacing_triples": 0,
        "null_eigenvalues": [0, 2, 2, 3],
        "null_basis_determinant": int(determinant(basis)),
        "null_rank": 3,
        "all_eight_registered_alternate_controls_present": True,
        "corruption_rejected": True,
        "scope": "Checks complete retained protected and null controls and presence of all eight alternate-solver/basis controls. Full matrix residual arithmetic is in the independent full reviewer.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path,
                        default=Path(__file__).resolve().parent / "results/RESULTS.json")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    receipt = verify(args.results)
    args.out.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"accepted": receipt["accepted"],
                      "physical_eigenvalues": receipt["physical_eigenvalues"],
                      "null_rank": receipt["null_rank"]}))
