"""Independent Schur branching by an alternating-polynomial coefficient.

No symmetric-group character routine, tensor factor, or symmetry-selection
operator is imported. The output checks the full order-three/four support.
"""

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
INVENTORY = HERE.parent / "f4_higher_inventory_20261212"


def compositions(total, width):
    if width == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for suffix in compositions(total - first, width - 1):
            yield (first,) + suffix


def parity(permutation):
    return (-1) ** sum(permutation[i] > permutation[j]
                       for i in range(len(permutation))
                       for j in range(i + 1, len(permutation)))


def two_row_schur(row, width):
    # Jacobi--Trudi for the two equal rows, using complete homogeneous
    # symmetric polynomials, each monomial of which has coefficient one.
    result = Counter()
    for first in compositions(row, width):
        for second in compositions(row, width):
            result[tuple(a + b for a, b in zip(first, second))] += 1
    for first in compositions(row - 1, width):
        for second in compositions(row + 1, width):
            result[tuple(a + b for a, b in zip(first, second))] -= 1
    result = {powers: coefficient for powers, coefficient in result.items() if coefficient}
    if any(coefficient < 0 for coefficient in result.values()):
        raise ArithmeticError("Invalid two-row Schur polynomial")
    return result


def branching(power, order):
    width = order + 2
    staircase = tuple(range(width - 1, -1, -1))
    flavour = (3,) * order + (0, 0)
    alternant = tuple(a + b for a, b in zip(flavour, staircase))
    scalar = two_row_schur(power - order, width)
    coefficients = Counter()
    # Multiplying s_(p-r,p-r) by the flavour alternant avoids a division.
    # Every strictly decreasing exponent occurs in exactly one alternant.
    for permutation in itertools.permutations(range(width)):
        signed = parity(permutation)
        exponents = tuple(alternant[i] for i in permutation)
        for powers, coefficient in scalar.items():
            total = tuple(a + b for a, b in zip(exponents, powers))
            if all(total[i] > total[i + 1] for i in range(width - 1)):
                shape = tuple(a - b for a, b in zip(total, staircase))
                shape = tuple(a for a in shape if a)
                coefficients[shape] += signed * coefficient
    coefficients = {shape: coefficient for shape, coefficient in coefficients.items() if coefficient}
    if any(coefficient < 1 for coefficient in coefficients.values()):
        raise ArithmeticError("Invalid alternating-polynomial branching coefficient")
    return coefficients, len(scalar)


def main():
    outputs = []
    for order in (1, 2, 3, 4):
        if order < 3:
            path = HERE.parent / "f4_complete_source_20261124" / (
                "first_correction_inventory.json" if order == 1 else "second_source_inventory.json")
            source = json.loads(path.read_text())
            source_record = next(record for record in source["records"] if record["power"] == 7)
        else:
            path = INVENTORY / ("order%d.json" % order)
            source = json.loads(path.read_text())
            source_record = source["record"]
        rows = source_record["all_spin_flavour_singlet_taylor_types"]
        expected = {tuple(row["taylor_partition"]): row["branching_multiplicity"] for row in rows}
        result, terms = branching(7, order)
        if result != expected:
            raise ValueError("Independent branching differs at order " + str(order))
        totals = {}
        for length in (12 + order, 13 + order, 14 + order):
            totals[str(length)] = sum(result[tuple(row["taylor_partition"])] *
                                      row["cochain_dimensions_by_length"][str(length)] for row in rows)
        if totals != source_record["full_singlet_dimensions_by_length"]:
            raise ValueError("Weighted cochain sum differs")
        correction_slots = []
        for correction in range(order):
            charge = [7 - order + correction] * 2 + [order - correction] * 3
            total_degree = sum(charge)
            length = 13 + order - correction
            if total_degree - length != 1:
                raise ValueError("Correction does not have exactly one second jet")
            correction_slots.append({"correction_order": correction,
                                     "native_charge_dotted_first": charge,
                                     "length": length,
                                     "total_taylor_degree": total_degree,
                                     "excess_degree": total_degree - length})
        outputs.append({"order": order,
                        "input_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                        "two_row_schur_monomials": terms,
                        "all_taylor_types": [{"shape": list(shape), "multiplicity": coefficient}
                                             for shape, coefficient in sorted(result.items(), reverse=True)],
                        "full_singlet_dimensions_by_length_arithmetic_check": totals,
                        "all_correction_slots": correction_slots})
    output = {"method": "Jacobi--Trudi complete homogeneous polynomials times a flavour alternant; strictly decreasing coefficient extraction",
              "reviewer_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "records": outputs,
              "dimension_scope": "Independent branching and weighted arithmetic only; F4 colour character values are inherited and not independently recomputed here",
              "higher_bare_kernel_exclusion": "At every correction stage a j+1-letter contraction has at most j+2 flavour slots, less than 3j for every j>=2",
              "remaining_effective_orders": [3, 4],
              "score_claim": 0}
    target = HERE / "f4-branching-review.json"
    target.write_text(json.dumps(output, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"output": str(target),
                      "type_counts": [len(row["all_taylor_types"]) for row in outputs],
                      "totals": [row["full_singlet_dimensions_by_length_arithmetic_check"] for row in outputs]}, indent=2))


if __name__ == "__main__":
    main()
