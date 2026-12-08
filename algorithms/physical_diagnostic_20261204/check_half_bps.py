#!/usr/bin/env python3
"""Exact physical Wick calibration, not a target 1/16-BPS spectrum.

No cohomology projector, production differential, saved Gram matrix, or sampled
Gaussian input is imported. The eight explicit compact SU(3) colour matrices
generate the complete one-scalar invariant ring in the two stated degrees.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import sympy as s


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    x = s.symbols("x0:8", real=True)
    colour = [s.diag(1, -1, 0), s.diag(1, 1, -2)]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        symmetric, antisymmetric = s.zeros(3), s.zeros(3)
        symmetric[i, j] = symmetric[j, i] = 1
        antisymmetric[i, j], antisymmetric[j, i] = s.I, -s.I
        colour.extend([symmetric, antisymmetric])
    colour_metric = s.Matrix([[(a * b).trace() for b in colour] for a in colour])
    assert colour_metric == s.diag(2, 6, 2, 2, 2, 2, 2, 2)
    covariance = [1 / colour_metric[i, i] for i in range(8)]
    matrix = sum((x[i] * colour[i] for i in range(8)), s.zeros(3))
    p2 = s.Poly(s.expand((matrix * matrix).trace()), *x)
    p3 = s.Poly(s.expand((matrix * matrix * matrix).trace()), *x)
    source = [p2 ** 3, p3 ** 2]
    target = [p2 * f for f in source]

    def wick(f: s.Poly, g: s.Poly):
        result = s.Integer(0)
        right = g.as_dict()
        for monomial, coefficient in f.terms():
            weight = s.Integer(1)
            for degree, propagator in zip(monomial, covariance):
                weight *= math.factorial(degree) * propagator ** degree
            result += s.conjugate(coefficient) * right.get(monomial, 0) * weight
        return s.cancel(result)

    gram = s.Matrix([[wick(f, g) for g in source] for f in source])
    product_gram = s.Matrix([[wick(f, g) for g in target] for f in target])
    intrinsic = gram.inv() * product_gram
    assert intrinsic == s.Matrix([[112, 3], [0, 40]])
    assert gram * intrinsic == intrinsic.T * gram
    assert gram.det() > 0 and gram[0, 0] > 0
    assert product_gram.det() > 0 and product_gram[0, 0] > 0
    assert sorted(intrinsic.eigenvals()) == [40, 112]
    assert gram[0, 0] == 46080 and gram[0, 1] == 1920

    # An exact non-unitary coordinate change must change matrices covariantly.
    change = s.Matrix([[2, 1], [1, 1]])
    changed_gram = change.T * gram * change
    changed_product_gram = change.T * product_gram * change
    changed_intrinsic = changed_gram.inv() * changed_product_gram
    assert changed_intrinsic == change.inv() * intrinsic * change
    assert changed_intrinsic.charpoly().all_coeffs() == intrinsic.charpoly().all_coeffs()

    # A coefficient Euclidean metric gives a different, invalid answer.
    assert product_gram.charpoly().all_coeffs() != intrinsic.charpoly().all_coeffs()
    bad = product_gram.copy()
    bad[0, 1] += 1
    assert bad != bad.T
    # Mixing must retain the full two-dimensional exact protected block.
    # Reading off the second diagonal ratio wrongly discards its first direction.
    assert product_gram[1, 1] / gram[1, 1] != 40

    def encode(m):
        return [[str(v) for v in m.row(i)] for i in range(m.rows)]

    result = {
        "scope": "Complete SU(3) one-scalar half-BPS degree-six block and its degree-eight product target; control only",
        "normalization": "Tr(T_A T_B)=delta_AB and unit radial norm per canonical native scalar colour component",
        "independent_construction": "Explicit compact-colour matrices and exact Wick factorial sums",
        "source": ["(Tr X^2)^3", "(Tr X^3)^2"],
        "target": ["(Tr X^2)^4", "(Tr X^2)(Tr X^3)^2"],
        "source_hilbert_series_coefficient": 2,
        "target_hilbert_series_coefficient": 2,
        "source_monomial_counts": [len(f.terms()) for f in source],
        "target_monomial_counts": [len(f.terms()) for f in target],
        "radial_gram": encode(gram),
        "product_radial_gram": encode(product_gram),
        "intrinsic_matrix": encode(intrinsic),
        "exact_eigenvalues": ["40", "112"],
        "characteristic_polynomial": [str(a) for a in intrinsic.charpoly().all_coeffs()],
        "changed_intrinsic_matrix": encode(changed_intrinsic),
        "wrong_one_direction_ratio": str(product_gram[1, 1] / gram[1, 1]),
        "controls": {
            "physical_hermiticity": True,
            "source_and_product_positivity": True,
            "basis_covariance": True,
            "coefficient_metric_shortcut_rejected": True,
            "corrupt_mixed_pairing_rejected": True,
            "omitted_mixing_direction_rejected": True,
        },
        "target_1_16_bps_spectrum_computed": False,
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"output": str(args.out), "eigenvalues": [40, 112], "gram": encode(gram)}))


if __name__ == "__main__":
    main()
