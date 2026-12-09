"""Classify the entire known-degree quotient by its full native Casimir.

All possible coordinate diagrams and every exact eigenspace are retained.
This solves complete linear equations; no idempotent or highest projector
is constructed.  The direct parent route does not require companion
transport.  A full independent finite-quotient receipt is an input.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import math
import sys
import time

from flint import fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "algorithms/sp4_discovery_20261204"),
               str(ROOT / "algorithms/discovery_identity_20261205"),
               str(ROOT / "algorithms/native_solver_20261204")]
import casimir_omega
import super_transport
from sp3_verify import canonical_literal, q_literal, raising_literal
from universal_cartan import cartan


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    path = Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_text())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decode(rows):
    result = {}
    for coefficient, traces in rows:
        word = tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in traces)
        require(canonical_literal(word) == (1, word) and word not in result, "Noncanonical or repeated complete coordinate.")
        coefficient = Fraction(coefficient)
        require(coefficient != 0, "A stored coefficient is zero.")
        result[word] = coefficient
    return result


def encode(row):
    return [[str(coefficient), word] for word, coefficient in sorted(row.items())]


def possible_modules(rank, role):
    require(type(rank) is int and rank >= 3, "The generic symplectic domain starts at rank three.")
    flavour = 2 * rank - 1
    if role == "parent":
        diagrams = [(4, 4) + (1,) * (flavour - 2),
                    (4, 3, 2) + (1,) * (flavour - 3),
                    (4, 3) + (1,) * (flavour - 1),
                    (3, 3, 2, 2) + (1,) * (flavour - 4),
                    (3, 3, 2) + (1,) * (flavour - 2),
                    (3, 3) + (1,) * flavour]
        expected = [12 - flavour**2, 6 - flavour**2, 8 - flavour**2 - 2 * flavour,
                    -4 - flavour**2, -flavour**2 - 2 * flavour, -flavour**2 - 4 * flavour]
        weight = (1, 1, flavour, 2, 2)
    elif role == "companion":
        diagrams = [(3, 3) + (1,) * flavour, (4, 3) + (1,) * (flavour - 1),
                    (4, 4) + (1,) * (flavour - 2)]
        expected = [-flavour**2 - 4 * flavour, 8 - flavour**2 - 2 * flavour, 12 - flavour**2]
        weight = (3, 3, flavour, 0, 0)
    else:
        raise ValueError("Only the complete parent or its published companion branching is supported.")
    values = [casimir_omega.casimir_eigenvalue(diagram) for diagram in diagrams]
    require(values == expected and len(set(values)) == len(values), "The complete Casimir inventory is inconsistent.")
    return weight, 2 * rank + 3, diagrams, values


def independent_highest_casimir(polynomial, weight):
    """Full highest-weight identity using the separately defined native A/B.

    The six reversed odd actions are all retained.  The compact even Casimir
    is evaluated algebraically on a vector satisfying every raising equation.
    """
    require(all(not raising_literal(polynomial, direction) for direction in (1, 2, 3)),
            "The complete input does not satisfy every even raising equation.")
    plus, minus, first, second, third = weight
    scalar = (plus * plus + minus * minus + plus - minus
              - first * first - second * second - third * third - 2 * first + 2 * third
              - 3 * (plus + minus) - 2 * (first + second + third))
    result = Counter({word: scalar * coefficient for word, coefficient in polynomial.items()})
    for flavour in range(3):
        for dotted in (0, 1):
            reversed_action = super_transport.apply(polynomial, flavour, dotted, reverse=True)
            returned = super_transport.apply(reversed_action, flavour, dotted)
            for word, coefficient in returned.items():
                result[word] -= 2 * coefficient
    return {word: value for word, value in result.items() if value}


def run(quotient_directory, independent_review, role):
    started = time.monotonic_ns()
    quotient_directory, independent_review = Path(quotient_directory), Path(independent_review)
    receipt = load(quotient_directory / "receipt.json")
    packet = load(quotient_directory / "quotient_packet.json.gz")
    review = load(independent_review)
    require(receipt["status"] == "proved-relation-quotient" and receipt["fortuitous_dimension"] > 0,
            "A complete positive relation quotient is required.")
    require(review.get("schema") == "independent-complete-identity-quotient-review-v2"
            and review.get("passed") is True and review.get("complete_even_highest_weight_sector_all_fermion_degrees") is True,
            "A complete independent finite-quotient review is required.")
    require(isinstance(review.get("source_files"), list) and bool(review["source_files"]),
            "The complete quotient review has no source bindings.")
    for entry in review["source_files"]:
        require(digest(ROOT / entry["path"]) == entry["sha256"],
                "An independently reviewed quotient implementation changed.")
    require(review.get("reviewer_sha256") == digest(ROOT / "algorithms/pro_budget_independent_20261209/full_identity_review_v2.py")
            and review.get("literal_kernel_sha256") == digest(ROOT / "algorithms/native_solver_20261204/sp3_verify.py"),
            "The complete quotient review is bound to another exact implementation.")
    require(digest(quotient_directory / "quotient_packet.json.gz") == receipt["packet_sha256"]
            == review["packet_sha256"]["quotient"], "The quotient packet is not independently bound.")
    require(receipt.get("source_packet_sha256") == review["packet_sha256"]["source"]
            and receipt.get("target_packet_sha256") == review["packet_sha256"]["target"],
            "The two complete identity-input bindings differ from the independent review.")
    weight, length, diagrams, eigenvalues = possible_modules(receipt["rank"], role)
    require(tuple(receipt["weight"]) == weight and receipt["source_length"] == length,
            "The complete quotient is outside the declared branching domain.")
    require(all(review[key] == receipt[key] for key in ("rank", "weight", "source_length"))
            and review["fortuitous_relation_quotient_dimension"] == receipt["fortuitous_dimension"],
            "The independent complete quotient scope differs.")
    relations = list(map(decode, packet["fortuitous_relation_representatives"]))
    detectors = list(map(decode, packet["identity_boundary_separating_functionals"]))
    dimension = receipt["fortuitous_dimension"]
    require(len(relations) == len(detectors) == dimension, "A complete quotient direction is missing.")

    def pairing(detector, polynomial):
        return sum((value * detector.get(word, 0) for word, value in polynomial.items()), Fraction(0))

    require([[pairing(detector, relation) for relation in relations] for detector in detectors]
            == [[int(i == j) for j in range(dimension)] for i in range(dimension)], "The full quotient pairing is not the identity.")
    images = []
    for relation in relations:
        require(not q_literal(relation) and not cartan(relation), "A complete relation is not a stable boundary.")
        image = casimir_omega.casimir(relation)
        require(image == independent_highest_casimir(relation, weight),
                "The full25-term native Casimir differs coefficientwise from the independent six-pair formula.")
        require(not q_literal(image) and not cartan(image)
                and all(not raising_literal(image, direction) for direction in (1, 2, 3)),
                "A complete Casimir image violates the joint or raising equations.")
        images.append(image)
    matrix = fmpq_mat(dimension, dimension,
        [str(pairing(detector, image)) for detector in detectors for image in images])
    complete_columns, modules = [], []
    for diagram, value in zip(diagrams, eigenvalues):
        equations = [[Fraction(str(matrix[i, j])) - (value if i == j else 0)
                      for j in range(dimension)] for i in range(dimension)]
        denominator = math.lcm(*(entry.denominator for row in equations for entry in row))
        integer = fmpz_mat(dimension, dimension,
                           [int(entry * denominator) for row in equations for entry in row])
        kernel, count = integer.nullspace()
        recipes = []
        for column in range(count):
            vector = [int(kernel[row, column]) for row in range(dimension)]
            divisor = math.gcd(*vector)
            vector = [entry // divisor for entry in vector]
            require(integer * fmpz_mat([[entry] for entry in vector]) == fmpz_mat(dimension, 1),
                    "A complete Casimir equation is nonzero.")
            recipes.append(vector)
            complete_columns.append(vector)
        modules.append({"coordinate_diagram": diagram, "native_Casimir": value,
                        "complete_multiplicity": count, "quotient_basis_recipes": recipes})
    require(len(complete_columns) == dimension and fmpz_mat(complete_columns).rank() == dimension,
            "The full six/three-diagram inventory does not span the complete quotient.")
    desired = (4, 4) + (1,) * (2 * receipt["rank"] - 3)
    desired_count = next(entry["complete_multiplicity"] for entry in modules
                         if entry["coordinate_diagram"] == desired)
    return {"schema": "complete-native-covariant-module-certificate-v1", "passed": True,
        "rank": receipt["rank"], "weight": weight, "source_length": length, "role": role,
        "complete_classical_dimension": dimension,
        "full_25_term_Casimir_matrix": [[str(matrix[i, j]) for j in range(dimension)] for i in range(dimension)],
        "full_native_Casimir_images": [encode(image) for image in images],
        "all_possible_modules": modules, "desired_lowest_energy_parent_multiplicity": desired_count,
        "independent_six_pair_Casimir_equal_coefficientwise": True,
        "all_complete_eigenspaces_retained": True,
        "parent_positive_linear_descendants_excluded": role == "parent" and desired_count > 0,
        "translation_predecessors_still_required": [[1, 0, 2 * receipt["rank"] - 1, 2, 2],
                                                     [1, 1, 2 * receipt["rank"] - 2, 2, 2]],
        "linear_descendant_exclusion_scope": "Only the desired lowest-energy parent module; all other modules remain recorded without that assertion.",
        "quotient_packet_sha256": receipt["packet_sha256"], "independent_quotient_review_sha256": digest(independent_review),
        "source_sha256": {str(path.relative_to(ROOT)): digest(path) for path in
                          [Path(__file__).resolve(), Path(casimir_omega.__file__).resolve(), Path(super_transport.__file__).resolve(),
                           ROOT / "algorithms/native_solver_20261204/sp3_native.py",
                           ROOT / "algorithms/native_solver_20261204/sp3_verify.py",
                           ROOT / "algorithms/discovery_identity_20261205/universal_cartan.py"]},
        "wall_ns": time.monotonic_ns() - started,
        "proper_product_and_translation_quotient_complete": False, "novelty_claim": False,
        "quantum_lift_claim": False, "Pro_budget_trial_claim": False, "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quotient", type=Path, required=True)
    parser.add_argument("--independent-review", type=Path, required=True)
    parser.add_argument("--role", choices=("parent", "companion"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Preserve every earlier module calculation.")
    try:
        result = run(args.quotient, args.independent_review, args.role)
    except Exception as error:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps({"passed": False, "error_type": type(error).__name__, "error": str(error),
                                      "source_sha256": digest(__file__), "score_claim": 0}, indent=2) + "\n")
        raise
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "complete_classical_dimension": result["complete_classical_dimension"],
                      "desired_multiplicity": result["desired_lowest_energy_parent_multiplicity"]}))
