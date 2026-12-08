"""Check the Taylor multiplicities and all outgoing orders of the four-colour rectangle."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

from degree_ten_census import digest, read
from review_orbit_level import THEOREM_SHA256
from review_schur_census import coefficients
from schur_characters import branching, partitions


def calculate(repository, data):
    names = ("su4-pure-family.json", "nine-letter-classification.json", "four-colour-five-slot-ward.json",
             "su4-pure-rational-cycle-review.json", "su4-degree10-census.json")
    family, rank, ward, primitive, ten = (read(data / name) for name in names)
    shape = tuple(rank["diagram"])
    length = rank["length"]
    degree = sum(shape)
    if (shape != (6, 6) or length != 9 or rank["colours"]["4"]["primitive"] != 1
            or rank["primitive_family_sha256"] != digest(data / names[0])
            or family["inputs_sha256"][names[3]] != digest(data / names[3])
            or primitive["diagonal_coefficients"] == 0 or ten["colours"] != 4
            or primitive["lower_sha256"][names[4]] != digest(data / names[4])):
        raise ValueError("The primitive or its lower-degree input differs")
    if (ward["colours"] != 4 or ward["basis_dimension"] != 15 or ward["ordered_colour_pairs"] != 225
            or ward["maximum_input_slots"] < degree - (length - 2)
            or len(ward["equations_by_first_colour"]) != 15 or min(ward["equations_by_first_colour"]) <= 0
            or sum(ward["equations_by_first_colour"]) != ward["equations"]
            or ward["coefficients_sha256"] != digest(data / "reverse-ward-nine.json")):
        raise ValueError("The complete two-input Ward check is missing")
    theorem = repository / "algorithms/perturbative_cartan_targets.md"
    if digest(theorem) != THEOREM_SHA256 or ten["cartan_theorem_sha256"] != THEOREM_SHA256:
        raise ValueError("The pagewise Cartan theorem differs")

    # The six odd lowering operators each transfer one dotted slot into one flavour.
    weights = Counter()
    for mask in product((0, 1), repeat=6):
        weight = [*shape, 0, 0, 0]
        for (spin, flavour), selected in zip(product(range(2), range(3)), mask, strict=True):
            weight[spin] -= selected
            weight[2 + flavour] += selected
        weights[tuple(weight)] += 1
    diagrams, table = coefficients(degree, repository)
    position = diagrams.index(shape)
    if weights != {w: row[position] for w, row in table.items() if row[position]}:
        raise ArithmeticError("The odd lowering character differs from the signed cycle character")
    levels = Counter()
    possible = defaultdict(Counter)
    second_targets = set()
    for w, count in sorted(weights.items()):
        if branching(w).get(shape) != count:
            raise ArithmeticError(("The signed tableau multiplicity differs", w))
        level = 2 * degree + sum(w[:2])
        levels[level] += count
        for order in range(1, min(w[2:]) + 1):
            possible[order][level] += count
            if order > 1:
                target = (w[0] + order, w[1] + order, *(k - order for k in w[2:]))
                second_targets.add((order, target, length + 1 - order))
    if dict(levels) != {int(k): v for k, v in family["component_dimensions"].items()}:
        raise ArithmeticError("The primitive multiplicities differ from the discovery table")
    if second_targets != {(2, (5, 5, 0, 0, 0), 8)}:
        raise ArithmeticError("An additional higher target requires a Cartan calculation")
    detected = {tuple(row["diagram"]): row for row in ten["degree_ten"]["detected"]}
    if set(detected) != set(partitions(10)):
        raise ArithmeticError("Degree-ten Cartan detection is incomplete")
    target_shapes = branching((5, 5, 0, 0, 0))
    target_dimensions = {p: sum(m * detected[s][p] for s, m in target_shapes.items())
                         for p in ("negative_parity", "positive_parity")}
    return dict(colours=4, diagram=shape, length=length, input_sha256={n: digest(data / n) for n in names},
                theorem_sha256=THEOREM_SHA256, ordinary_charges=len(weights), ward_equations=ward["equations"],
                maximum_two_input_slots=degree - (length - 2), permanent_by_level=dict(sorted(levels.items())),
                kinematically_allowed_by_order={r: dict(sorted(counts.items())) for r, counts in sorted(possible.items())},
                second_target=dict(charge=[5, 5, 0, 0, 0], length=8,
                                   all_lengths=target_dimensions, cartan_kernel=0),
                permanent=sum(levels.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The survival certificate differs")
    print(result["permanent_by_level"], result["kinematically_allowed_by_order"])
