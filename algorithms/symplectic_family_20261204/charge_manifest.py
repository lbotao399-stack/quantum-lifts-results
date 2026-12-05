#!/usr/bin/env python3
"""Complete homogeneous order inventory in the existing parent charges.

This performs no target basis generation, relation search or discovery trial.
The finite bounds are consequences of the native nonnegative component counts.
"""
from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sector(weight, length):
    return {"flavour_first_weight": list(weight), "length": length,
            "native_dotted_first_weight": list(weight[3:] + weight[:3])}


def shifted(weight, coefficient):
    return tuple(value + coefficient * step
                 for value, step in zip(weight, (1, 1, 1, -1, -1)))


def charges(weight, length):
    theta = sum(weight[:3])
    plus, minus = weight[3:]
    return (Fraction(theta + length, 2) + plus + minus,
            tuple(Fraction(value) - Fraction(theta - length, 2) for value in weight[:3]),
            Fraction(theta - length + plus + minus, 2), Fraction(plus - minus, 2))


def manifest(rank):
    assert rank >= 3
    weight = (2 * rank - 1, 2, 2, 1, 1)
    length = 2 * rank + 3
    correction_bound = min(weight[:3])
    incoming_bound = min(weight[3:])
    target_charges = charges(weight, length)
    assert target_charges == (2 * rank + 5, (2 * rank - 1, 2, 2), 1, 0)
    corrections = []
    equations = []
    for order in range(correction_bound + 1):
        w = shifted(weight, -order)
        assert min(w) >= 0
        assert charges(w, length - order) == target_charges
        corrections.append({"order": order, **sector(w, length - order)})
        equations.append({"order": order, "target": sector(w, length + 1 - order),
                          "summands": [{"differential_order": j, "correction_order": order - j}
                                       for j in range(order + 1)],
                          "all_homogeneous_previous_corrections_retained": True})
    incoming = [{"page": order,
                 "source": sector(shifted(weight, order), length + order - 1),
                 "target": sector(weight, length)}
                for order in range(1, incoming_bound + 1)]
    assert shifted(weight, -(correction_bound + 1))[1] == -1
    assert shifted(weight, incoming_bound + 1)[3] == -1
    return {"group": f"Sp({rank})", "parent": sector(weight, length),
            "physical_charges": {"E": 2 * rank + 5, "R": [2 * rank - 1, 2, 2],
                                 "J_L": 1, "J_R": 0, "j": 4 * rank + 12},
            "corrections": corrections, "complete_outgoing_equations": equations,
            "complete_positive_incoming_orders": incoming,
            "higher_outgoing_absence": "For r >= 3, theta2 = theta3 = 2-r < 0.",
            "higher_incoming_absence": "For r >= 2, n_plus = n_minus = 1-r < 0.",
            "required_decisions": ["d1 outgoing", "d2 outgoing with every first-correction freedom",
                                   "full d1 incoming image"],
            "decisions_computed_by_this_manifest": False}


def main():
    records = [manifest(rank) for rank in (3, 4, 5)]
    result = {"schema": "complete-symplectic-parent-order-inventory-v1", "passed": True,
              "notation": "The repository flavour-first lambda, letter count Y and d=(1,1,1;-1,-1).",
              "uniform_domain": "Every integer N >= 3, whether or not the proposed classical class exists.",
              "is_discovery_run": False, "points_claimed": 0, "records": records}
    (HERE / "charge-inventory.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"passed": True, "ranks": [3, 4, 5],
                      "correction_orders": [0, 1, 2], "positive_incoming_orders": [1]}))


if __name__ == "__main__":
    main()
