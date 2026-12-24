"""Complete primitive quotient from full native classical complexes.

All proper products, all eleven elementary positive-symmetry descendant
images, the full formal-cohomology image and all supplied frozen-family
images enter ONE span in the full weight-space cohomology.  Only then is
the complete highest-weight cohomology mapped to that quotient.

This is an algebraic constructor.  It does not decide whether a family
coverage declaration is historically complete, nor does it award novelty
or a quantum-lift result.  Those require separately pinned review.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

from classical import run_complete
import descendants
from exact_linear import (ExactSpan, add_scaled, apply, cohomology,
                          export_vectors, matrix, pairing, row_entries)
from native_space import NativeSpace, native
from weight_space import NativeWeightSpace


def literal_product(left, right):
    result = Counter()
    for a, ac in left.items():
        for b, bc in right.items():
            sign, word = native.canonical(a + b)
            if sign:
                result[word] += ac * bc * sign
    return {word: value for word, value in result.items() if value}


def cohomology_coordinates(polynomial, target):
    space = target["spaces"][target["receipt"]["length"]]
    vector = space.project(polynomial)
    assert not apply(target["finite_maps"][space.length], vector)
    return {i: value for i, dual in enumerate(target["finite_cohomology"]["duals"])
            if (value := pairing(dual, vector))}


def native_representatives(result, fortuity_only=False):
    length = result["receipt"]["length"]
    key = "fortuity" if fortuity_only else "finite_cohomology"
    return [native.combine(result["spaces"][length].finite_rows, vector)
            for vector in result[key]["representatives"]]


def proper_factor_pairs(weight, length, rank=None, first_identity_reduction=False):
    """All charge/parity channels of the required two-factor partitions.

    Every nonconstant trace polynomial has length at least two.  Grouping
    any proper product into two nonempty parts therefore loses no products.
    When L=2N+3, the proved first identity degree2N+2 implies that every
    factor of length at most2N has finite H equal to formal H.  Products
    involving only those factors are already in the complete formal image.
    Only2+(2N+1) remains.  No statement of formal acyclicity is used.
    """
    if first_identity_reduction:
        assert isinstance(rank, int) and rank >= 2 and length == 2 * rank + 3
        lengths = [(2, length - 2)]
    else:
        lengths = [(left, length - left) for left in range(2, length // 2 + 1)]
    for left_length, right_length in lengths:
        for left in product(*(range(value + 1) for value in weight)):
            right = tuple(value - part for value, part in zip(weight, left, strict=True))
            if sum(left) < left_length or sum(right) < right_length:
                continue
            if left_length == right_length and left > right:
                continue
            # In the reduced partition, excess zero in the large factor
            # leaves no outgoing Q0 term and no incoming/central identities.
            # Thus its complete cohomology is formal and its products are
            # already included in the target formal-H image.
            if first_identity_reduction and sum(right) == right_length:
                continue
            yield (left, left_length), (right, right_length)


def quotient_image(incoming, output, dimension):
    """Exact image of output in Q^dimension/span(incoming), with duals."""
    quotient = cohomology(incoming, [{} for _ in range(dimension)], dimension, 0)
    images = [{i: value for i, dual in enumerate(quotient["duals"])
               if (value := pairing(dual, vector))} for vector in output]
    span = ExactSpan()
    selected = [i for i, vector in enumerate(images) if span.append(vector, i)]
    residuals = [images[i] for i in selected]
    duals = []
    if residuals:
        reduced, rank = matrix(residuals, quotient["dimension"]).transpose().rref()
        assert rank == len(selected)
        coordinates = [min(row) for row in row_entries(reduced, rank)]
        square = matrix(residuals, quotient["dimension"])
        from flint import fmpq_mat
        minor = fmpq_mat([[square[index, column] for index in coordinates]
                         for column in range(len(selected))])
        inverse = minor.inv()
        for j in range(len(selected)):
            dual = {}
            for k, index in enumerate(coordinates):
                add_scaled(dual, quotient["duals"][index], Fraction(str(inverse[k, j])))
            assert all(not pairing(dual, vector) for vector in incoming)
            assert [pairing(dual, output[index]) for index in selected] == [
                int(i == j) for i in range(len(selected))]
            duals.append(dual)
    return {"dimension": len(selected), "joint_span_rank": quotient["incoming_rank"],
            "selected_output_columns": selected, "duals": duals,
            "all_output_coordinates_in_quotient": images,
            "full_weight_quotient_dimension": quotient["dimension"]}


class CompleteClassicalCache:
    """Source-only computations; compact extracted classes are cached.

    Full construction/verification packets remain on disk.  The cache never
    imports a prior task's results and must begin in an empty directory.
    """

    def __init__(self, rank, workdir, cohomology_method="direct"):
        self.rank = rank
        self.cohomology_method = cohomology_method
        self.workdir = Path(workdir)
        self.workdir.mkdir(parents=True, exist_ok=True)
        assert not any(self.workdir.iterdir())
        self.classes = {}
        self.records = []

    def compute(self, weight, length, highest=False):
        index = len(self.records)
        directory = self.workdir / f"complex-{index:04d}"
        result = run_complete(self.rank, tuple(weight), length, directory,
                              space_factory=NativeSpace if highest else NativeWeightSpace,
                              cohomology_method=self.cohomology_method)
        record = {"weight": tuple(weight), "length": length,
                  "highest_weight": highest, "directory": directory.name,
                  "receipt_sha256": native.sha256(directory / "receipt.json"),
                  "verification_sha256": native.sha256(directory / "verification.json"),
                  "verification": result["verification"]}
        self.records.append(record)
        return result

    def representatives(self, weight, length):
        key = tuple(weight), length
        if key not in self.classes:
            result = self.compute(weight, length)
            self.classes[key] = {
                "all": native_representatives(result),
                "fortuitous": native_representatives(result, fortuity_only=True),
            }
        return self.classes[key]


def construct(rank, weight, length, workdir, family_provider, *,
              first_identity_reduction=False, cohomology_method="direct", live_context=None):
    """Construct the full classical primitive test, without a novelty award.

    ``family_provider`` must generate every applicable frozen-family image
    from public source-only recipes and return ``images`` plus a nonempty
    ``coverage`` declaration.  Missing coverage fails explicitly.  An empty
    image list is not independently sufficient evidence of novelty.
    """
    if family_provider is None:
        raise ValueError("A complete frozen-family coverage provider is required")
    weight = tuple(weight)
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    assert not any(workdir.iterdir())
    cache = CompleteClassicalCache(rank, workdir / "classical", cohomology_method)
    target = cache.compute(weight, length)
    highest = cache.compute(weight, length, highest=True)
    if live_context is not None:
        if live_context:
            raise ValueError("Live context must initially be empty")
        live_context.update(target=target, highest=highest)
    centre = target["spaces"][length]
    joint, sources = [], []

    def include(polynomial, source):
        coordinates = cohomology_coordinates(polynomial, target)
        joint.append(coordinates)
        sources.append(source)

    for index, vector in enumerate(target["formal_cohomology"]["representatives"]):
        include(native.combine(centre.rows, vector), {"kind": "formal", "index": index})

    pairs = []
    for left, right in proper_factor_pairs(weight, length, rank, first_identity_reduction):
        left_classes = cache.representatives(*left)["all"]
        if not left_classes:
            pairs.append({"left": left, "right": right, "left_H": 0,
                          "right_computation_not_required": True})
            continue
        right_classes = cache.representatives(*right)[
            "fortuitous" if first_identity_reduction else "all"]
        pair_index = len(pairs)
        pairs.append({"left": left, "right": right, "left_H": len(left_classes),
                      "right_classes": len(right_classes),
                      "right_formal_image_already_in_joint_span": first_identity_reduction})
        for a, left_row in enumerate(left_classes):
            for b, right_row in enumerate(right_classes):
                include(literal_product(left_row, right_row),
                        {"kind": "proper_product", "pair": pair_index, "left": a, "right": b})

    predecessor_records = []
    for predecessor in descendants.immediate_predecessors(weight):
        classes = cache.representatives(predecessor["weight"], length)["fortuitous"]
        # A native symmetry derivation maps every formal class to a formal
        # class.  Those images already belong to the complete formal span.
        predecessor_records.append({**predecessor, "fortuitous_classes": len(classes),
                                    "formal_images_already_in_joint_span": True})
        for index, polynomial in enumerate(classes):
            include(descendants.apply(polynomial, predecessor["operator"], native.canonical),
                    {"kind": "descendant", "operator": predecessor["operator"],
                     "predecessor_weight": predecessor["weight"], "index": index})

    families = family_provider(rank, weight, length)
    if not isinstance(families, dict) or not families.get("coverage") or "images" not in families:
        raise ValueError("Missing complete pinned frozen-family scope declaration")
    for index, polynomial in enumerate(families["images"]):
        include(polynomial, {"kind": "frozen_family", "index": index})

    highest_polynomials = native_representatives(highest)
    highest_columns = [cohomology_coordinates(row, target) for row in highest_polynomials]
    injection = ExactSpan()
    assert all(injection.append(vector, i) for i, vector in enumerate(highest_columns))
    primitive = quotient_image(joint, highest_columns, target["finite_cohomology"]["dimension"])
    native_duals = [apply(target["finite_cohomology"]["duals"], dual)
                    for dual in primitive["duals"]]
    selected = [highest_polynomials[i] for i in primitive["selected_output_columns"]]
    for i, dual in enumerate(native_duals):
        assert all(not pairing(dual, column) for column in target["finite_maps"][length - 1])
        assert [pairing(dual, centre.project(row)) for row in selected] == [
            int(i == j) for j in range(len(selected))]

    packet = {
        "rank": rank, "weight": weight, "length": length,
        "full_weight_H_dimension": target["finite_cohomology"]["dimension"],
        "complete_highest_weight_H_dimension": highest["finite_cohomology"]["dimension"],
        "primitive_fortuity_dimension_given_family_coverage": primitive["dimension"],
        "joint_span_rank": primitive["joint_span_rank"],
        "all_joint_span_columns": export_vectors(joint), "joint_span_sources": sources,
        "highest_weight_columns": export_vectors(highest_columns),
        "selected_highest_weight_columns": primitive["selected_output_columns"],
        "native_representatives": native.export_rows(selected),
        "native_duals": export_vectors(native_duals),
        "proper_factor_pairs": pairs, "predecessors": predecessor_records,
        "first_identity_reduction": first_identity_reduction,
        "cohomology_method": cohomology_method,
        "first_identity_proof_sha256": native.sha256(Path(__file__).with_name("SFT_WINDOW.md"))
            if first_identity_reduction else None,
        "family_coverage": families["coverage"],
        "family_images": native.export_rows(families["images"]),
        "complete_complexes": cache.records,
        "novelty_claim": False, "quantum_lift_claim": False,
        "independent_primitive_verification_required": True,
    }
    native.save_json(workdir / "primitive.json.gz", packet)
    return packet
