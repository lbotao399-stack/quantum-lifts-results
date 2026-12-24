#!/usr/bin/env python3
"""Independent complete joint-span check for a primitive classical packet.

Every complete native complex has already undergone the decisive native
frame/literal-Q0 check in classical_verify.  This checker authenticates those
receipts and all their inputs/outputs, rechecks their exact kernel/dual data,
rebuilds every product and descendant with the independent canonicalizer,
and compares every column in ONE joint span.  Exact rational ranks and every
native separating-dual pairing determine the final quotient.

Historical family coverage is an explicit, separately reviewed input.  No
nonempty string or missing family vector is treated as proof of novelty.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
import argparse
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import time

from flint import fmpq_mat

from classical_verify import check_cohomology
from native_space import native
from sp3_verify import canonical_literal, odd, raising_literal


def load(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if Path(path).suffix == ".gz" else raw)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def vectors(encoded):
    answer = []
    for column in encoded:
        result = {}
        for index, value in column:
            assert isinstance(index, int) and index >= 0 and index not in result
            coefficient = Fraction(value)
            assert coefficient
            result[index] = coefficient
        answer.append(result)
    return answer


def polynomials(encoded):
    result = []
    for row in encoded:
        value = {}
        for coefficient, words in row:
            multi = tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                          for trace in words)
            assert canonical_literal(multi) == (1, multi)
            assert multi not in value and Fraction(coefficient)
            value[multi] = Fraction(coefficient)
        result.append(value)
    return result


def linear_combination(columns, vector):
    result = Counter()
    for index, value in vector.items():
        assert 0 <= index < len(columns)
        for coordinate, coefficient in columns[index].items():
            result[coordinate] += value * coefficient
    return {coordinate: value for coordinate, value in result.items() if value}


def dot(left, right):
    return sum((value * right.get(index, 0) for index, value in left.items()), Fraction())


def exact_rank(columns, dimension):
    if not columns or not dimension:
        assert all(not column for column in columns) if not dimension else True
        return 0
    matrix = fmpq_mat(dimension, len(columns))
    for j, column in enumerate(columns):
        for i, coefficient in column.items():
            assert 0 <= i < dimension
            matrix[i, j] = str(coefficient)
    return matrix.rref()[1]


def product_literal(left, right):
    result = Counter()
    for first, a in left.items():
        for second, b in right.items():
            orientation, multi = canonical_literal(first + second)
            if orientation:
                result[multi] += a * b * orientation
    return {multi: value for multi, value in result.items() if value}


def descendant_literal(row, operator):
    """Independent ordered-slot action, without descendants.on_letter/apply."""
    kind, axis, flavour = operator
    assert kind in ("z_translation", "theta_translation", "odd_linear")
    result = Counter()
    for multi, value in row.items():
        parity_prefix = 0
        for trace_index, trace in enumerate(multi):
            for slot, (a, b, theta) in enumerate(trace):
                if kind == "z_translation":
                    factor = (a, b)[axis] + 1
                    image = a + int(axis == 0), b + int(axis == 1), theta
                elif kind == "theta_translation":
                    if flavour in theta:
                        factor, image = 0, None
                    else:
                        inserted = tuple(sorted(theta + (flavour,)))
                        factor = (-1) ** (len(theta) - inserted.index(flavour) + parity_prefix)
                        image = a, b, inserted
                elif flavour not in theta:
                    factor, image = 0, None
                else:
                    factor = ((a, b)[axis] + 1) * (-1) ** (
                        len(theta) - 1 - theta.index(flavour) + parity_prefix)
                    image = (a + int(axis == 0), b + int(axis == 1),
                             tuple(i for i in theta if i != flavour))
                if factor:
                    changed = (multi[:trace_index]
                               + (trace[:slot] + (image,) + trace[slot + 1:],)
                               + multi[trace_index + 1:])
                    sign, word = canonical_literal(changed)
                    if sign:
                        result[word] += value * factor * sign
                parity_prefix += odd((a, b, theta))
    return {word: value for word, value in result.items() if value}


def all_predecessors(weight):
    result = []
    specifications = ([("z_translation", a, None) for a in (0, 1)]
                      + [("theta_translation", None, i) for i in range(3)]
                      + [("odd_linear", a, i) for a in (0, 1) for i in range(3)])
    for kind, axis, flavour in specifications:
        before = list(weight)
        if kind == "theta_translation":
            before[2 + flavour] -= 1
        else:
            before[axis] -= 1
            if kind == "odd_linear":
                before[2 + flavour] += 1
        if min(before) >= 0:
            result.append(((kind, axis, flavour), tuple(before)))
    return result


def all_proper_pairs(weight, length, rank, reduced):
    if reduced:
        assert length == 2 * rank + 3 and rank >= 2
    answer = []
    for left_length in range(2, length // 2 + 1):
        right_length = length - left_length
        if reduced and left_length != 2:
            continue
        for left in product(*(range(v + 1) for v in weight)):
            right = tuple(v - u for v, u in zip(weight, left, strict=True))
            if sum(left) < left_length or sum(right) < right_length:
                continue
            if left_length == right_length and left > right:
                continue
            if reduced and sum(right) == right_length:
                continue
            answer.append(((left, left_length), (right, right_length)))
    return answer


class CheckedComplex:
    def __init__(self, directory, record, rank):
        self.directory = directory
        receipt = load(directory / "receipt.json")
        assert sha(directory / "receipt.json") == record["receipt_sha256"]
        assert sha(directory / "verification.json") == record["verification_sha256"]
        verification = load(directory / "verification.json")
        assert verification == record["verification"] and verification["passed"]
        assert receipt["passed"] and receipt["rank"] == rank == verification["rank"]
        assert tuple(receipt["weight"]) == tuple(record["weight"]) == tuple(verification["weight"])
        assert receipt["length"] == record["length"] == verification["length"]
        assert bool(receipt["full_weight_space"]) == (not record["highest_weight"])
        assert bool(verification["full_weight_space"]) == (not record["highest_weight"])
        assert not receipt["stable_acyclicity_assumed"]
        assert verification["all_three_finite_relation_spaces_verified"]
        assert verification["all_classical_homogeneous_cycles_verified"]
        for name, expected in receipt["output_sha256"].items():
            path = (directory / name).resolve()
            assert path.parent == directory and sha(path) == expected
        for source in receipt["source_only_inputs"]:
            path = (native.ROOT / source["path"]).resolve()
            assert path.is_relative_to(native.ROOT) and sha(path) == source["sha256"]
        self.weight, self.length = tuple(receipt["weight"]), receipt["length"]
        self.receipt = receipt
        centre = load(directory / f"space_{self.length}.json.gz")
        self.formal_rows = polynomials(centre["formal_rows"])
        self.finite_rows = [self.formal_rows[i] for i in centre["finite_basis_indices"]]
        self.projection = vectors(centre["projection"])
        self.dimension = centre["dimension"]
        maps = load(directory / "differentials.json.gz")
        formal = {int(k): vectors(value) for k, value in maps["formal"].items()}
        finite = {int(k): vectors(value) for k, value in maps["finite"].items()}
        self.incoming, self.outgoing = finite[self.length - 1], finite[self.length]
        cohom = load(directory / "cohomology.json.gz")
        formal_rep, _ = check_cohomology(
            cohom["formal"], formal[self.length - 1], formal[self.length],
            len(self.formal_rows), receipt["formal_dimensions"][str(self.length + 1)])
        finite_rep, self.duals = check_cohomology(
            cohom["finite"], self.incoming, self.outgoing, self.dimension,
            receipt["finite_dimensions"][str(self.length + 1)])
        self.h_dimension = len(finite_rep)
        self.all = [linear_combination(self.finite_rows, vector) for vector in finite_rep]
        self.formal = [linear_combination(self.formal_rows, vector) for vector in formal_rep]
        assert polynomials(cohom["native_cohomology_representatives"]) == self.all
        images = [linear_combination(self.projection, vector) for vector in formal_rep]
        image_classes = [{i: value for i, dual in enumerate(self.duals) if (value := dot(dual, vector))}
                         for vector in images]
        fortuity = cohom["fortuity"]
        assert vectors(fortuity["formal_image_vectors"]) == images
        assert vectors(fortuity["formal_image_classes"]) == image_classes
        image_rank = exact_rank(image_classes, self.h_dimension)
        assert image_rank == fortuity["formal_image_dimension"]
        extra, detectors = vectors(fortuity["representatives"]), vectors(fortuity["duals"])
        assert len(extra) == len(detectors) == self.h_dimension - image_rank == fortuity["dimension"]
        assert all(not linear_combination(self.outgoing, value) for value in extra)
        for i, dual in enumerate(detectors):
            assert all(not dot(dual, value) for value in self.incoming + images)
            assert [dot(dual, value) for value in extra] == [int(i == j) for j in range(len(extra))]
        self.fortuitous = [linear_combination(self.finite_rows, value) for value in extra]
        assert polynomials(cohom["native_fortuitous_representatives"]) == self.fortuitous
        self.words = None
        if receipt["full_weight_space"]:
            assert all(len(row) == 1 and next(iter(row.values())) == 1 for row in self.formal_rows)
            self.words = {next(iter(row)): i for i, row in enumerate(self.formal_rows)}
            assert len(self.words) == len(self.formal_rows)

    def cochain(self, polynomial):
        assert self.words is not None, "Projection needs the complete monomial weight space"
        coordinates = {self.words[word]: value for word, value in polynomial.items()}
        return linear_combination(self.projection, coordinates)

    def classes(self, polynomial):
        vector = self.cochain(polynomial)
        assert not linear_combination(self.outgoing, vector)
        return {i: value for i, dual in enumerate(self.duals) if (value := dot(dual, vector))}


def verify(workdir, reviewed_family_coverage, family_provider=None):
    """Check a packet against a separately supplied complete family declaration.

    Nonempty applicable family images additionally require a source-only
    provider to regenerate them.  An empty image list is accepted only as the
    mathematical input of the reviewed declaration, never as its own proof.
    This function awards no historical novelty or quantum milestone.
    """
    started = time.monotonic_ns()
    workdir = Path(workdir).resolve()
    packet = load(workdir / "primitive.json.gz")
    rank, weight, length = packet["rank"], tuple(packet["weight"]), packet["length"]
    assert rank >= 2 and reviewed_family_coverage
    assert packet["family_coverage"] == reviewed_family_coverage
    if packet["first_identity_reduction"]:
        assert packet["first_identity_proof_sha256"] == sha(Path(__file__).with_name("SFT_WINDOW.md"))
    by_key, used, checked = {}, set(), []
    for record in packet["complete_complexes"]:
        key = tuple(record["weight"]), record["length"], bool(record["highest_weight"])
        assert key not in by_key
        directory = (workdir / "classical" / record["directory"]).resolve()
        assert directory.parent == workdir / "classical"
        by_key[key] = (directory, record)

    def get(w, size, highest=False):
        key = tuple(w), size, highest
        assert key in by_key, ("Missing complete classical complex", key)
        used.add(key)
        directory, record = by_key[key]
        item = CheckedComplex(directory, record, rank)
        checked.append({"directory": record["directory"], "receipt_sha256": record["receipt_sha256"],
                        "verification_sha256": record["verification_sha256"]})
        return item

    target, highest = get(weight, length), get(weight, length, True)
    assert target.h_dimension == packet["full_weight_H_dimension"]
    assert highest.h_dimension == packet["complete_highest_weight_H_dimension"]
    joint, descriptions = [], []

    def add_image(polynomial, description):
        joint.append(target.classes(polynomial))
        descriptions.append(description)

    for index, row in enumerate(target.formal):
        add_image(row, {"kind": "formal", "index": index})
    cache = {}

    def representatives(w, size):
        key = tuple(w), size
        if key not in cache:
            item = get(w, size)
            cache[key] = item.all, item.fortuitous
        return cache[key]

    expected_pairs = all_proper_pairs(weight, length, rank, packet["first_identity_reduction"])
    assert len(expected_pairs) == len(packet["proper_factor_pairs"])
    for pair_index, ((left, right), record) in enumerate(zip(expected_pairs, packet["proper_factor_pairs"], strict=True)):
        assert tuple(record["left"][0]) == left[0] and record["left"][1] == left[1]
        assert tuple(record["right"][0]) == right[0] and record["right"][1] == right[1]
        left_rows, _ = representatives(*left)
        assert len(left_rows) == record["left_H"]
        if not left_rows:
            assert record["right_computation_not_required"]
            continue
        all_right, extra_right = representatives(*right)
        right_rows = extra_right if packet["first_identity_reduction"] else all_right
        assert len(right_rows) == record["right_classes"]
        assert record["right_formal_image_already_in_joint_span"] == packet["first_identity_reduction"]
        for a, left_row in enumerate(left_rows):
            for b, right_row in enumerate(right_rows):
                add_image(product_literal(left_row, right_row),
                          {"kind": "proper_product", "pair": pair_index, "left": a, "right": b})

    expected_predecessors = all_predecessors(weight)
    assert len(expected_predecessors) == len(packet["predecessors"])
    for (operator, predecessor), record in zip(expected_predecessors, packet["predecessors"], strict=True):
        assert tuple(record["operator"]) == operator and tuple(record["weight"]) == predecessor
        assert record["length_change"] == 0 and record["requires_complete_weight_space"]
        assert record["formal_images_already_in_joint_span"]
        _, rows = representatives(predecessor, length)
        assert len(rows) == record["fortuitous_classes"]
        for index, row in enumerate(rows):
            add_image(descendant_literal(row, operator),
                      {"kind": "descendant", "operator": list(operator),
                       "predecessor_weight": list(predecessor), "index": index})

    family_rows = polynomials(packet["family_images"])
    if family_rows:
        assert family_provider is not None, "Applicable frozen families require native reconstruction"
    if family_provider is not None:
        generated = family_provider(rank, weight, length)
        assert generated["coverage"] == reviewed_family_coverage and generated["images"] == family_rows
    for index, row in enumerate(family_rows):
        add_image(row, {"kind": "frozen_family", "index": index})
    assert joint == vectors(packet["all_joint_span_columns"])
    assert descriptions == packet["joint_span_sources"]
    assert used == set(by_key), "Unaccounted complete-complex inputs in the packet"

    highest_columns = [target.classes(row) for row in highest.all]
    assert highest_columns == vectors(packet["highest_weight_columns"])
    assert exact_rank(highest_columns, target.h_dimension) == highest.h_dimension
    for row in highest.all:
        assert all(not raising_literal(row, i) for i in (1, 2, 3))
    rank_joint = exact_rank(joint, target.h_dimension)
    rank_augmented = exact_rank(joint + highest_columns, target.h_dimension)
    dimension = rank_augmented - rank_joint
    assert rank_joint == packet["joint_span_rank"]
    assert dimension == packet["primitive_fortuity_dimension_given_family_coverage"]
    selected = packet["selected_highest_weight_columns"]
    assert len(selected) == len(set(selected)) == dimension
    assert all(isinstance(i, int) and 0 <= i < len(highest.all) for i in selected)
    chosen_columns = [highest_columns[i] for i in selected]
    assert exact_rank(joint + chosen_columns, target.h_dimension) == rank_augmented
    selected_rows = [highest.all[i] for i in selected]
    assert polynomials(packet["native_representatives"]) == selected_rows
    duals = vectors(packet["native_duals"])
    assert len(duals) == dimension
    for i, dual in enumerate(duals):
        assert all(index < target.dimension for index in dual)
        assert all(not dot(dual, vector) for vector in target.incoming)
        values = [dot(dual, target.cochain(row)) for row in target.all]
        assert all(not sum((values[j] * c for j, c in column.items()), Fraction()) for column in joint)
        assert [dot(dual, target.cochain(row)) for row in selected_rows] == [
            int(i == j) for j in range(dimension)]
    result = {
        "passed": True, "group": "Sp", "rank": rank, "weight": weight, "length": length,
        "primitive_packet_sha256": sha(workdir / "primitive.json.gz"),
        "complete_complexes_authenticated_and_algebraically_rechecked": len(used),
        "proper_factor_charge_channels": len(expected_pairs),
        "complete_positive_generator_predecessors": len(expected_predecessors),
        "all_joint_span_columns_reconstructed": len(joint),
        "all_highest_weight_columns_reconstructed": len(highest_columns),
        "joint_span_exact_QQ_rank": rank_joint, "augmented_exact_QQ_rank": rank_augmented,
        "primitive_fortuity_dimension_given_reviewed_coverage": dimension,
        "all_native_detectors_checked": len(duals),
        "native_complex_frames_replayed_again": False,
        "native_complex_verification_receipts_authenticated": checked,
        "family_coverage_is_separately_reviewed_input": True,
        "novelty_or_quantum_gate_awarded": False,
        "independent_components": "Product canonicalization, ordered-slot descendant actions, charge-pair/predecessor enumeration, full-weight monomial projection, exact joint-span QQ ranks and all detector pairings.",
        "shared_components": "Previously executed complete native-complex verifier and its mathematical inputs; its rank/kernel checks are rerun, but costly full native frame evaluation is authenticated rather than repeated.",
        "wall_ns": time.monotonic_ns() - started,
        "verifier_sha256": sha(Path(__file__)),
    }
    native.save_json(workdir / "primitive-verification.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--reviewed-family-coverage", type=Path, required=True)
    args = parser.parse_args()
    result = verify(args.workdir, load(args.reviewed_family_coverage))
    print(json.dumps(result, sort_keys=True), flush=True)
