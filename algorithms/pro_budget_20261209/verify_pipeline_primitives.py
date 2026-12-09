"""Independent literal primitives and complete formal homogeneous freedom.

The kernel dimension is recomputed from complete independent cochain and
stable-cohomology characters at every preceding length.  This avoids copying
the producer's elimination rank.  Every saved homogeneous vector is checked
against the full independent differential and raising maps, and a modular
coefficient minor proves their independence.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "algorithms/pro_budget_independent_20261209"),
               str(ROOT / "algorithms/discovery_identity_20261205")]
import full_identity_review_v2 as independent
from verify_quantum_inventory import stable_dimension


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    path = Path(path)
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def formal_kernel_dimension(weight, length):
    stable_rank = max(3, length + 1)
    incoming, rows = 0, []
    for current in range(length + 1):
        cochains = independent.highest_dimension(stable_rank, weight, current)
        stable = ({"dimension": int(not any(weight)), "meaning": "The unit at length zero only."}
                  if current == 0 else stable_dimension(weight, current))
        cohomology = stable["dimension"]
        outgoing = cochains - cohomology - incoming
        require(outgoing >= 0, "The complete stable rank recurrence is negative.")
        rows.append({"length": current, "complete_highest_cochains": cochains,
            "complete_stable_cohomology": cohomology, "incoming_rank": incoming,
            "outgoing_rank": outgoing, "complete_kernel_dimension": cohomology + incoming,
            "independent_stable_character": stable})
        incoming = outgoing
    return rows[-1]["complete_kernel_dimension"], rows


def vector(encoded, size):
    result = {}
    for index, value in encoded:
        require(type(index) is int and 0 <= index < size and index not in result,
                "A formal coefficient index is invalid or repeated.")
        require(type(value) in (str, int), "A formal coefficient must be an exact rational string or integer.")
        value = Fraction(value)
        require(value != 0, "A stored formal coefficient is zero.")
        result[index] = value
    return result


def polynomial(coefficients, words):
    return {words[index]: value for index, value in coefficients.items()}


def independent_vectors(vectors, prime):
    require(type(prime) is int and independent.fmpz(prime).is_prime(),
            "The coefficient-independence modulus is not prime.")
    pivots, selected, scales = {}, [], []
    for original in vectors:
        row = {index: independent.field(value, prime) for index, value in original.items()
               if independent.field(value, prime)}
        while row:
            key = min(row)
            if key not in pivots:
                value = row[key]
                inverse = pow(value, -1, prime)
                pivots[key] = {coordinate: coefficient * inverse % prime
                               for coordinate, coefficient in row.items()}
                selected.append(key)
                scales.append(value)
                break
            factor = row[key]
            for coordinate, coefficient in pivots[key].items():
                changed = (row.get(coordinate, 0) - factor * coefficient) % prime
                if changed:
                    row[coordinate] = changed
                else:
                    row.pop(coordinate, None)
        require(bool(row), "Homogeneous directions are dependent at the registered prime.")
    determinant = 1
    for scale in scales:
        determinant = determinant * scale % prime
    require(len(pivots) == len(vectors) and determinant != 0, "The complete homogeneous minor is singular.")
    # Reconstruct the entire selected square from the original coefficients.
    # This determinant does not reuse the sparse elimination arithmetic.
    square = independent.nmod_mat(len(vectors), len(vectors),
        [independent.field(row.get(coordinate, 0), prime)
         for row in vectors for coordinate in selected], prime)
    actual = int(square.det()) if vectors else 1
    require(actual == determinant and actual != 0,
            "The original-coefficient homogeneous minor differs from elimination.")
    return {"prime": prime, "rank": len(pivots), "ordered_pivot_coordinates": selected,
            "ordered_pivot_values": scales, "nonzero_elimination_pivot_product": determinant,
            "full_original_minor_entries": len(vectors) ** 2,
            "independent_FLINT_determinant": actual}


@lru_cache(maxsize=300000)
def raised_word(word, direction):
    return tuple(independent.literal.raising_literal({word: 1}, direction).items())


def raising(polynomial, direction):
    result = Counter()
    for word, coefficient in polynomial.items():
        for changed, factor in raised_word(word, direction):
            result[changed] += coefficient * factor
    return {word: value for word, value in result.items() if value}


def verify(directory, quotient_review, prime=1000003):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    directory, quotient_review = Path(directory), Path(quotient_review)
    receipt = load(directory / "pipeline-receipt.json")
    review = load(quotient_review)
    require(receipt["schema"] == "complete-full-identity-fortuity-and-primitives-v1" and receipt["passed"] is True,
            "The complete classical producer did not finish.")
    require(review.get("schema") == "independent-complete-identity-quotient-review-v2"
            and review.get("passed") is True
            and review.get("complete_even_highest_weight_sector_all_fermion_degrees") is True,
            "An independent complete quotient review is required.")
    for key in ("rank", "weight", "source_length"):
        require(receipt[key] == review[key], "Primitive and independent quotient domains differ.")
    dimension = receipt["fortuitous_dimension"]
    require(type(dimension) is int and dimension >= 0
            and receipt["literal_representatives"] == dimension,
            "The complete representative count is invalid.")
    require(dimension == review["fortuitous_relation_quotient_dimension"], "The complete quotient dimensions differ.")
    quotient_path = directory / "quotient/quotient_packet.json.gz"
    require(digest(quotient_path) == receipt["quotient_packet_sha256"]
            == review["packet_sha256"]["quotient"], "The independent quotient review is bound to another packet.")
    for key, subdirectory in (("source", "source-identities"), ("target", "target-identities")):
        require(digest(directory / subdirectory / "identity_packet.json.gz") == review["packet_sha256"][key],
                "The independent quotient review is bound to another full identity packet.")
    require(review["reviewer_sha256"] == digest(independent.__file__)
            and review["literal_kernel_sha256"] == digest(independent.literal.__file__)
            and review["independent_character_sha256"] == digest(independent.CHARACTER_PATH),
            "The complete quotient review uses a different independent implementation.")
    required_artifacts = {"classical-representatives.json.gz"}
    if dimension:
        required_artifacts.add("complete-formal-homogeneous-family.json.gz")
    require(required_artifacts <= set(receipt["artifacts"]), "A complete primitive artifact has no hash binding.")
    for name, pins in receipt["artifacts"].items():
        path = directory / name
        require(Path(name).name == name, "A primitive artifact must be a direct child of the task directory.")
        raw = path.read_bytes()
        require(hashlib.sha256(raw).hexdigest() == pins["sha256"] and len(raw) == pins["bytes"],
                "A full primitive artifact changed.")
        unpacked = gzip.decompress(raw) if path.suffix == ".gz" else raw
        require(hashlib.sha256(unpacked).hexdigest() == pins["uncompressed_sha256"]
                and len(unpacked) == pins["uncompressed_bytes"], "A complete uncompressed primitive artifact differs.")
    rows = load(directory / "classical-representatives.json.gz")
    require(len(rows) == dimension, "Not every quotient direction has a primitive.")
    quotient = load(quotient_path)
    checks = Counter()
    character_rows, independence = [], None
    if dimension:
        family = load(directory / "complete-formal-homogeneous-family.json.gz")
        words = list(map(independent.word, family["source_words"]))
        require(len(words) == len(set(words)) == family["source_columns"], "The full formal source is repeated or incomplete.")
        weight, length = tuple(receipt["weight"]), receipt["source_length"]
        require(len(weight) == 5 and all(type(value) is int and value >= 0 for value in weight)
                and weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
                and type(length) is int and length >= 0,
                "The full primitive sector is not a nonnegative dominant native degree.")
        contents = Counter()
        for word in words:
            require(independent.literal.canonical_literal(word) == (1, word), "A full formal source word is noncanonical.")
            content = tuple(sorted(letter for trace in word for letter in trace))
            actual = (sum(x[0] for x in content), sum(x[1] for x in content)) + tuple(
                sum(index in x[2] for x in content) for index in range(3))
            require(actual == weight and len(content) == length, "A source word has the wrong complete degree.")
            contents[content] += 1
        complete_contents = independent.complete_contents(weight, length)
        require(set(contents) <= complete_contents, "A source content is not admissible.")
        for content in complete_contents:
            require(contents[content] == independent.content_dimension(content, max(3, length + 1)),
                    "A full formal content does not saturate the independent stable character.")
        expected, character_rows = formal_kernel_dimension(weight, length)
        homogeneous = [vector(row, len(words)) for row in family["homogeneous_coefficients"]]
        require(expected == len(homogeneous) == family["homogeneous_dimension"],
                "The independent complete kernel character differs from the saved family.")
        require(family["complete_joint_rank"] + expected == len(words), "The complete joint rank and nullity disagree.")
        independence = independent_vectors(homogeneous, prime)
        for index, coefficients in enumerate(homogeneous):
            value = polynomial(coefficients, words)
            require(not independent.literal.q_literal(value), "A full homogeneous differential equation is nonzero.")
            require(all(not raising(value, direction) for direction in (1, 2, 3)),
                    "A full homogeneous raising equation is nonzero.")
            checks["homogeneous_polynomials"] += 1
            checks["homogeneous_native_terms"] += len(value)
            if (index + 1) % 100 == 0:
                print(json.dumps({"stage": "independent-full-homogeneous-equations", "checked": index + 1,
                                  "total": len(homogeneous)}), flush=True)
        for index, entry in enumerate(rows):
            require(entry["relation_index"] == index, "A quotient class index changed.")
            native = independent.decode(entry["native_primitive"])
            relation = independent.decode(entry["native_relation"])
            detector = independent.decode(entry["complete_relation_detector"])
            require(relation == independent.decode(quotient["fortuitous_relation_representatives"][index])
                    and detector == independent.decode(quotient["identity_boundary_separating_functionals"][index]),
                    "A primitive has a different complete relation or detector.")
            require(native == polynomial(vector(entry["particular_coefficients"], len(words)), words),
                    "The full native primitive differs from its exact source combination.")
            require(independent.literal.q_literal(native) == relation
                    and all(not raising(native, direction) for direction in (1, 2, 3)),
                    "A full literal primitive or raising equation differs.")
            value = sum((coefficient * detector.get(word, 0) for word, coefficient in relation.items()), Fraction(0))
            require(value == 1, "The complete fortuity pairing is not the exact unit.")
            checks["literal_primitives"] += 1
            checks["primitive_native_terms"] += len(native)
    else:
        require(not rows, "A proved-zero quotient carries unexpected representatives.")
    paths = [Path(__file__).resolve(), Path(independent.__file__).resolve(),
             Path(independent.literal.__file__).resolve(),
             ROOT / "algorithms/discovery_identity_20261205/verify_quantum_inventory.py",
             independent.CHARACTER_PATH]
    return {"schema": "independent-complete-native-primitives-and-homogeneous-family-v1", "passed": True,
        "rank": receipt["rank"], "weight": receipt["weight"], "source_length": receipt["source_length"],
        "fortuitous_dimension": dimension, "checks": dict(checks),
        "complete_stable_length_inventory": character_rows, "homogeneous_independence": independence,
        "complete_formal_kernel_dimension_independently_recomputed": bool(dimension),
        "formal_kernel_scope": ("Complete formal kernel for every printed primitive."
            if dimension else "Not applicable: the independently certified quotient is zero and has no primitives."),
        "all_literal_primitive_and_homogeneous_equations_checked": True,
        "pipeline_receipt_sha256": digest(directory / "pipeline-receipt.json"),
        "complete_quotient_review_sha256": digest(quotient_review),
        "source_files": [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in paths],
        "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
        "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
        "assumptions": "Exact stable symplectic invariant characters and the pinned complete stable connected-cohomology theorem, with every length retained.",
        "primitive_descendant_or_product_independence_claim": False, "novelty_claim": False,
        "quantum_lift_claim": False, "Pro_budget_trial_claim": False, "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--quotient-review", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--prime", type=int, default=1000003)
    args = parser.parse_args()
    require(not args.out.exists(), "Preserve every earlier independent review.")
    try:
        result = verify(args.directory, args.quotient_review, args.prime)
    except Exception as error:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps({"passed": False, "error_type": type(error).__name__,
            "error": str(error), "reviewer_sha256": digest(__file__), "score_claim": 0}, indent=2) + "\n")
        raise
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "checks": result["checks"], "wall_ns": result["wall_ns"]}))
