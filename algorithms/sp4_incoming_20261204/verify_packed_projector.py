#!/usr/bin/env python3
"""Independent characteristic-zero proof of the fixed native highest projector.

No native letter, trace, Pfaffian or packed arithmetic code is imported.
All GL3 polynomial irreducibles of degree fourteen that can contain the
weight (8,3,3) are covered inside explicit polynomial tensor models.
"""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json
import time


def compositions(degree):
    for first in range(degree + 1):
        for second in range(degree - first + 1):
            yield first, second, degree - first - second


def action(polynomial, i, j):
    """Eij = x_i d/dx_j - y_j d/dy_i on V and its dual."""
    result = defaultdict(Fraction)
    for (x, y), coefficient in polynomial.items():
        if x[j]:
            changed = list(x)
            changed[j] -= 1
            changed[i] += 1
            result[(tuple(changed), y)] += coefficient * x[j]
        if y[i]:
            changed = list(y)
            changed[i] -= 1
            changed[j] += 1
            result[(x, tuple(changed))] -= coefficient * y[i]
    return {monomial: coefficient for monomial, coefficient in result.items()
            if coefficient}


def project(polynomial):
    weight = (8, 3, 3)
    for i, j, shift in ((1, 2, 2), (0, 2, 3), (0, 1, 2)):
        result = defaultdict(Fraction, polynomial)
        raised, coefficient = polynomial, Fraction(1)
        for order in range(1, 5):
            raised = action(raised, i, j)
            if not raised:
                break
            assert order <= 3, "Fourth raising must vanish in degree-fourteen polynomial tensors"
            coefficient /= -order * (weight[i] - weight[j] + shift + order - 1)
            lowered = raised
            for _ in range(order):
                lowered = action(lowered, j, i)
            for monomial, value in lowered.items():
                result[monomial] += coefficient * value
        polynomial = {monomial: value for monomial, value in result.items() if value}
    return polynomial


def verify():
    started = time.process_time_ns()
    records, total = [], 0
    # All partitions of fourteen into at most three rows, with the exact
    # dominance conditions required to contain the dominant target weight.
    for first in range(14, -1, -1):
        for second in range(min(first, 14 - first), -1, -1):
            third = 14 - first - second
            if not 0 <= third <= second or first < 8 or first + second < 11:
                continue
            x_degree, y_degree, determinant_power = first - second, second - third, second
            states = [(x, y) for x in compositions(x_degree) for y in compositions(y_degree)
                      if tuple(x[i] - y[i] + determinant_power for i in range(3)) == (8, 3, 3)]
            assert states
            for state in states:
                result = project({state: Fraction(1)})
                assert not action(result, 0, 1)
                assert not action(result, 1, 2)
            total += len(states)
            records.append({"highest_weight": [first, second, third],
                            "x_degree": x_degree, "dual_degree": y_degree,
                            "determinant_power": determinant_power,
                            "complete_target_weight_basis_checked": len(states)})
    assert len(records) == 16 and total == 50
    return {"schema": "independent-rational-flavour-projector-proof-v1",
            "passed": True, "coefficient_field": "Q", "native_flavour_weight": [8, 3, 3],
            "polynomial_degree": 14, "highest_types": records,
            "irreducible_types_covered": len(records), "complete_model_basis_vectors_checked": total,
            "both_simple_raising_actions_zero_exactly": True,
            "all_root_fourth_raises_zero_exactly": True,
            "imports_native_or_packed_arithmetic": False,
            "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "cpu_ns": time.process_time_ns() - started,
            "scope": "Exact highest-output identity on every possible native degree-fourteen flavour representation; no identity-image rank, new cohomology, or quantum-survival claim."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    result = verify()
    arguments.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in
                     ("passed", "irreducible_types_covered", "complete_model_basis_vectors_checked", "cpu_ns")}))
