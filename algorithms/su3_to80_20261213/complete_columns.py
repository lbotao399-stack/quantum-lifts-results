"""Exact terminal recovery and full high-length second-page map exclusion.

No native projector is constructed.  Terminal dimensions are independently
checked by literal finite permutation equations.  The new map decision uses
the already certified full reverse-Taylor descent and two character checks.
"""

import argparse
from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import comb, prod
from pathlib import Path

from flint import fmpq_mat


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CENSUS = ROOT / "algorithms/su_full_jet_census_20261206"
WARD = ROOT / "algorithms/su3_second_reverse_ward_20261207"
CHARGES = ((1, 0, 7, 4, 2), (2, 1, 6, 3, 1), (3, 2, 5, 2, 0))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def symmetric_power(matrix, degree):
    # Columns are the complete monomial basis, with first-variable exponent 0..degree.
    result = [[0] * (degree + 1) for _ in range(degree + 1)]
    (a, b), (c, d) = matrix
    for column in range(degree + 1):
        for left in range(column + 1):
            for right in range(degree - column + 1):
                result[left + right][column] += (
                    comb(column, left) * a ** left * b ** (column - left)
                    * comb(degree - column, right) * c ** right * d ** (degree - column - right)
                )
    return result


def exterior_power(matrix, degree):
    if degree == 0:
        return [[1]]
    if degree == 1:
        return [[matrix[j][i] for j in range(2)] for i in range(2)]
    if degree == 2:
        return [[matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]]]
    return []


def tensor(left, right):
    return [[a * b for a in row for b in other] for row in left for other in right]


def literal_diagonal_invariants(charge):
    # These generators act on the traceless three-colour diagonal algebra.
    # We impose both complete invariance equations, never their average.
    generators = (((0, 1), (1, 0)), ((0, 1), (-1, -1)))
    matrices = []
    for generator in generators:
        whole = [[1]]
        for index, degree in enumerate(charge):
            factor = exterior_power(generator, degree) if index < 2 else symmetric_power(generator, degree)
            whole = tensor(whole, factor)
        matrices.append(whole)
    dimension = len(matrices[0])
    rows = [
        [matrix[i][j] - int(i == j) for j in range(dimension)]
        for matrix in matrices for i in range(dimension)
    ]
    rank = fmpq_mat(rows).rank() if dimension else 0
    return {
        "complete_diagonal_polynomial_dimension": dimension,
        "literal_invariance_equations": len(rows),
        "rational_constraint_rank": rank,
        "invariant_dimension": dimension - rank,
        "constraint_matrix_sha256": sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
    }


def cycle_character(degree, cycle_type, odd):
    # Exact characters of the traceless permutation representation of three colours.
    polynomial = [1] + [0] * degree
    if odd:
        for length in cycle_type:
            for index in range(degree, length - 1, -1):
                polynomial[index] -= (-1) ** length * polynomial[index - length]
        for index in range(1, degree + 1):
            polynomial[index] -= polynomial[index - 1]
    else:
        for length in cycle_type:
            for index in range(length, degree + 1):
                polynomial[index] += polynomial[index - length]
        for index in range(degree, 0, -1):
            polynomial[index] -= polynomial[index - 1]
    return polynomial[degree]


def terminal_character(charge):
    traces = [prod(cycle_character(degree, cycles, index < 2)
                   for index, degree in enumerate(charge))
              for cycles in ((1, 1, 1), (2, 1), (3,))]
    numerator = traces[0] + 3 * traces[1] + 2 * traces[2]
    assert numerator % 6 == 0
    return traces, numerator // 6


def partitions(total, maximum=None):
    if not total:
        yield ()
        return
    for first in range(min(total, total if maximum is None else maximum), 0, -1):
        for tail in partitions(total - first, first):
            yield (first,) + tail


def polynomial_highest(shape):
    return (shape + (0, 0))[:2] + tuple(max(0, sum(row >= column for row in shape) - 2)
                                      for column in (1, 2, 3))


def allowed_pairs():
    sources = {polynomial_highest(shape): shape for shape in partitions(14)
               if len(shape) < 3 or shape[2] <= 3}
    targets = [shape for shape in partitions(12) if len(shape) < 3 or shape[2] <= 3]
    pairs = []
    for target in targets:
        weight = polynomial_highest(target)
        source_weight = tuple(a - b for a, b in zip(weight, (2, 2, -2, -2, -2)))
        if source_weight in sources:
            pairs.append((sources[source_weight], target))
    assert len(sources) == 130 and len(pairs) == 5
    return pairs


def tableaux_coefficient(shape, weight):
    # Full semistandard supertableaux: the first two labels are even,
    # the last three odd.  No highest-vector projection is used.
    cells = [(i, j) for i, width in enumerate(shape) for j in range(width)]
    entries = {}
    counts = list(weight)

    def fill(index):
        if index == len(cells):
            return int(not any(counts))
        row, column = cells[index]
        left = entries.get((row, column - 1), -1)
        above = entries.get((row - 1, column), -1)
        total = 0
        for label in range(max(0, left, above), 5):
            if not counts[label] or (label >= 2 and label == left) or (label < 2 and label == above):
                continue
            entries[row, column] = label
            counts[label] -= 1
            total += fill(index + 1)
            counts[label] += 1
            del entries[row, column]
        return total

    return fill(0)


@cache
def complete_character(degree, cap):
    if degree < 0:
        return {}
    result = {}
    for odd in product((0, 1), repeat=3):
        rest = degree - sum(odd)
        for first in range(max(-1, rest) + 1):
            second = rest - first
            weight = (first, second) + odd
            if second >= 0 and all(0 <= a <= b for a, b in zip(weight, cap)):
                result[weight] = 1
    return result


def multiply_characters(left, right, cap):
    result = defaultdict(int)
    for a, coefficient in left.items():
        for b, other in right.items():
            weight = tuple(i + j for i, j in zip(a, b))
            if all(i <= j for i, j in zip(weight, cap)):
                result[weight] += coefficient * other
    return dict(result)


def jacobi_trudi_coefficient(shape, weight):
    total = 0
    for permutation in permutations(range(len(shape))):
        sign = (-1) ** sum(permutation[i] > permutation[j]
                          for i in range(len(shape)) for j in range(i + 1, len(shape)))
        polynomial = {(0, 0, 0, 0, 0): sign}
        for row, column in enumerate(permutation):
            polynomial = multiply_characters(polynomial, complete_character(shape[row] - row + column, weight), weight)
        total += polynomial.get(weight, 0)
    return total


def calculate():
    cochains = defaultdict(Counter)
    with gzip.open(CENSUS / "data/su3-cochains.csv.gz", "rt") as handle:
        for row in csv.DictReader(handle):
            weight = tuple(int(row[key]) for key in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            if weight in CHARGES:
                cochains[weight][int(row["Y"]), int(row["C"])] += int(row["finite"])
    archived = dict((tuple(weight), value) for weight, value in
                    json.loads((CENSUS / "data/su3-maximal-length.json").read_text())["ordinary"])
    terminal = []
    for charge, expected in zip(CHARGES, (40, 19, 0)):
        traces, dimension = terminal_character(charge)
        literal = literal_diagonal_invariants(charge)
        assert dimension == literal["invariant_dimension"] == archived[charge] == expected
        full = sum(cochains[charge][sum(charge), parity] for parity in (-1, 1))
        classical_by_parity = {str(parity): dimension if parity == (-1) ** sum(charge) else 0 for parity in (-1, 1)}
        incoming_by_parity = {str(parity): cochains[charge][sum(charge), parity] - classical_by_parity[str(parity)]
                              for parity in (-1, 1)}
        terminal.append({"charge": charge, "length": sum(charge), "full_native_dimension": full,
                         "cycle_traces": traces, "classical_and_permanent_dimension": dimension,
                         "complete_native_incoming_rank": full - dimension,
                         "classical_and_permanent_dimensions_by_parity": classical_by_parity,
                         "complete_native_incoming_ranks_by_parity": incoming_by_parity,
                         "nonzero_class_conjugation_parity": (-1) ** sum(charge) if dimension else None,
                         "literal_independent_check": literal,
                         "historical_recovery_not_new_discovery": True})

    inherited = json.loads((WARD / "data/narrow-target.json").read_text())
    totals = Counter()
    first_colours = []
    for pair in ("01", "23", "45", "67"):
        path = WARD / "data" / f"colours-{pair}.json"
        row = json.loads(path.read_text())
        assert digest(path) == inherited["native_symbol_packet_sha256"][path.name]
        assert row["maximum_input_slots"] == 7 and row["counts"]["letter_multisets"] == 194
        totals.update(row["counts"])
        first_colours.extend(row["first_colours"])
    assert first_colours == list(range(8))
    assert [totals[key] for key in ("inputs", "equations", "nonzero_composite_coefficients")] == [90304, 1545148, 3470872]
    fresh = json.loads((HERE / "ward_five.json").read_text())
    assert fresh["maximum_input_slots"] == 5 and fresh["nonzero_residuals"] == 0
    assert fresh["native_input_sha256"] == row["native_input_sha256"]
    assert [fresh["counts"][key] for key in ("inputs", "equations", "nonzero_composite_coefficients")] == [2048, 12288, 24576]
    assert fresh["composite_coefficient_sha256"] == "eb0b5aca48454321ccb48c06fbaf01265a0efea33e6e38b3a5c96a860c378982"
    first = json.loads((CENSUS / "data/reverse-ward-nine-native.json").read_text())
    assert first["degree"] == 9 and first["equations"] == 9674274

    pairs = []
    for source, target in allowed_pairs():
        direct = tableaux_coefficient(target, CHARGES[2])
        independent = jacobi_trudi_coefficient(target, CHARGES[2])
        highest = polynomial_highest(target)
        highest_direct = tableaux_coefficient(target, highest)
        highest_independent = jacobi_trudi_coefficient(target, highest)
        assert highest_direct == highest_independent == 1
        assert direct == independent == 0 and len(target) < CHARGES[2][2]
        pairs.append({"source_diagram": source, "target_diagram": target,
                      "target_rows": len(target), "literal_tableaux_coefficient": direct,
                      "independent_Jacobi_Trudi_coefficient": independent,
                      "highest_weight_control": highest,
                      "highest_weight_coefficient_both_implementations": highest_direct})
    assert [[list(row["target_diagram"]), list(row["source_diagram"])] for row in pairs] == [
        [row["target_diagram"], row["source_diagram"]]
        for row in inherited["separate_polynomial_degree_twelve_pairs"]]

    columns = []
    for target_length in (9, 10, 11):
        source_length = target_length + 1
        bound = 16 - target_length
        assert bound <= 7 and bound <= first["degree"]
        dimensions = lambda charge, length: {str(parity): cochains[charge][length, parity] for parity in (-1, 1)}
        columns.append({
            "source_length": source_length, "target_length": target_length,
            "source_full_native_dimensions": dimensions(CHARGES[0], source_length),
            "first_correction_full_native_dimensions": dimensions(CHARGES[1], target_length),
            "first_correction_equation_full_native_dimensions": dimensions(CHARGES[1], source_length),
            "target_full_native_dimensions": dimensions(CHARGES[2], target_length),
            "second_correction_full_native_dimensions": dimensions(CHARGES[2], target_length - 1),
            "second_order_active_triple_bound": bound,
            "first_correction_active_pair_bound": 15 - target_length,
            "source_incoming_first_page_active_pair_bound": bound,
            "induced_second_differential_rank_each_parity": {"-1": 0, "1": 0},
            "all_homogeneous_first_corrections_retained": True,
            "all_finite_colour_relations_retained": True,
            "complete_classical_dimensions_claimed": False,
            "proof": "Complete reverse-Taylor descent; exhaustive polynomial image types; actual target weight absent from every type.",
        })
    names = [CENSUS / "data/su3-cochains.csv.gz", CENSUS / "data/su3-maximal-length.json",
             CENSUS / "maximal_length.py", CENSUS / "README.md", WARD / "README.md",
             WARD / "decide_narrow_target.py", WARD / "data/narrow-target.json",
             CENSUS / "data/reverse-ward-nine.json", CENSUS / "data/reverse-ward-nine-native.json",
             HERE / "ward_five.json", HERE / "ward_five.py", HERE / "inputs/reverse_ward.py"]
    return {"weight_order": ["n_plus", "n_minus", "theta_1", "theta_2", "theta_3"],
            "source_middle_target_charges": CHARGES, "terminal_exact_recovery": terminal,
            "all_possible_polynomial_second_order_image_types": pairs,
            "complete_zero_second_differential_columns": columns,
            "inherited_second_order_Ward_counts": totals,
            "fresh_required_five_slot_Ward_counts": fresh["counts"],
            "remaining_source_lengths_in_this_chain": [7, 8, 9],
            "source_lengths_13_and_14_previously_decided_zero": True,
            "projection_constructed": False, "positive_second_differential_claimed": False,
            "score_change": 0,
            "input_sha256": {str(path.relative_to(ROOT)): digest(path) for path in names}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    result = calculate()
    arguments.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"terminal_dimensions": [row["classical_and_permanent_dimension"] for row in result["terminal_exact_recovery"]],
                      "complete_zero_columns": [[row["source_length"], row["target_length"]] for row in result["complete_zero_second_differential_columns"]],
                      "remaining_source_lengths": result["remaining_source_lengths_in_this_chain"], "score_change": 0}))
