"""Independent full rational scalar/dotted frame audit; no producer imports."""

import argparse
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import resource
import time

from flint import nmod_mat


PRIME = 1000033


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def normalize(factors):
    """Insertion ordering, with an exterior sign only for odd trace factors."""
    ordered, keys, parities = [], [], []
    sign = 1
    for factor in factors:
        key = (sum(factor), factor)
        parity = (factor[0] + factor[1]) % 2
        position = bisect_left(keys, key)
        if parity and position < len(keys) and keys[position] == key:
            return 0, ()
        if parity and sum(parities[position:]) % 2:
            sign = -sign
        ordered.insert(position, factor)
        keys.insert(position, key)
        parities.insert(position, parity)
    return sign, tuple(ordered)


@lru_cache(None)
def raise_word(word, original, replacement):
    result = defaultdict(int)
    for position, trace in enumerate(word):
        multiplicity = trace[original]
        if not multiplicity:
            continue
        # Both dotted first jets are odd. Two identical ones in one ordered
        # trace are exactly zero, including in the dotted raising image.
        if replacement < 2 and trace[replacement]:
            continue
        changed = list(trace)
        changed[original] -= 1
        changed[replacement] += 1
        sign, target = normalize(word[:position] + (tuple(changed),) + word[position + 1:])
        if sign:
            result[target] += sign * multiplicity
    return tuple((key, value) for key, value in result.items() if value)


def raise_vector(column, basis, original, replacement):
    image = defaultdict(Fraction)
    for index, value in column:
        coefficient = Fraction(value)
        for word, integer in raise_word(basis[index], original, replacement):
            image[word] += coefficient * integer
    return {word: value for word, value in image.items() if value}


def character_coefficients():
    """One exact graded generating-function multiplication, no basis enumeration."""
    targets = [
        ((7, 5, 4, 4, 4), 1), ((7, 5, 5, 3, 4), -1),
        ((7, 5, 4, 5, 3), -1), ((7, 5, 6, 3, 3), 1),
        ((7, 5, 5, 5, 2), 1), ((7, 5, 6, 4, 2), -1),
    ]
    maximum = tuple(max(weight[i] for weight, _ in targets) for i in range(5))
    strides = [1] * 5
    for i in range(3, -1, -1):
        strides[i] = strides[i + 1] * (maximum[i + 1] + 1)
    size = strides[0] * (maximum[0] + 1)
    coefficients = [0] * size
    coefficients[0] = 1
    generators = [weight for weight in product(range(2), range(2),
                  range(maximum[2] + 1), range(maximum[3] + 1), range(maximum[4] + 1))
                  if sum(weight) > 0 and sum(weight) % 2 == 0]
    for weight in generators:
        offset = sum(x * stride for x, stride in zip(weight, strides))
        positions = [sum(x * stride for x, stride in zip(exponents, strides))
                     for exponents in product(*(range(x, bound + 1)
                          for x, bound in zip(weight, maximum)))]
        # An odd generator occurs at most once; an even generator has all
        # nonnegative powers. These opposite traversal orders implement the
        # two generating factors without truncating their permitted powers.
        if (weight[0] + weight[1]) % 2:
            positions.reverse()
        for index in positions:
            coefficients[index] += coefficients[index - offset]
    rows = []
    for weight, sign in targets:
        index = sum(x * stride for x, stride in zip(weight, strides))
        rows.append(dict(weight=weight, sign=sign, coefficient=coefficients[index]))
    return rows


def calculate(flavour_path, joint_path, prerequisite_path, prerequisite_code):
    start_cpu, start_wall = time.process_time_ns(), time.monotonic_ns()
    prerequisite = read(prerequisite_path)
    assert prerequisite["passed"] is True
    assert prerequisite["packet_sha256"] == digest(flavour_path)
    assert prerequisite["reviewer_sha256"] == digest(prerequisite_code)
    assert prerequisite["complete_ordered_coordinates"] == 59169
    assert prerequisite["exact_flavour_singlet_dimension"] == 211
    assert prerequisite["complete_free_coordinate_identity"] is True
    flavour, joint = read(flavour_path), read(joint_path)
    assert joint["source_flavour_frame_sha256"] == digest(flavour_path)
    assert joint["full_basis"] == flavour["full_basis"]
    assert joint["status"] == "complete_exact_flavour_and_dotted_frame"
    basis = tuple(tuple(map(tuple, word)) for word in joint["full_basis"])
    assert len(basis) == len(set(basis)) == 59169
    assert len(joint["blocks"]) == len(flavour["blocks"]) == 234
    assert joint["native_weight_dotted_first"] == [6, 6, 4, 4, 4]
    all_indices, coordinates, columns = [], [], []
    residual_equations = 0
    rank_sum = 0
    block_records = []
    for original, new in zip(flavour["blocks"], joint["blocks"]):
        assert original["signature"] == new["signature"]
        assert original["input_indices"] == new["input_indices"]
        all_indices.extend(new["input_indices"])
        allowed = set(new["input_indices"])
        assert len(new["kernel"]) == len(new["free_coordinates"])
        assert len(new["kernel"]) == new["expected_kernel_dimension"]
        coordinates.extend(new["free_coordinates"])
        for vector in new["kernel"]:
            assert len({index for index, _ in vector}) == len(vector)
            assert all(index in allowed and Fraction(value) for index, value in vector)
            columns.append(vector)
            for original_slot, target_slot in ((3, 2), (4, 3), (1, 0)):
                support = set()
                for index, value in vector:
                    support.update(word for word, _ in raise_word(
                        basis[index], original_slot, target_slot))
                residual_equations += len(support)
                assert not raise_vector(vector, basis, original_slot, target_slot), (
                    "A full native raising residual is nonzero", original_slot, new["signature"])
        images = [raise_vector(vector, basis, 1, 0) for vector in original["kernel"]]
        support = sorted(set().union(*(set(image) for image in images))) if images else []
        rank = 0
        if support:
            entries = []
            for word in support:
                row = []
                for image in images:
                    value = image.get(word, Fraction())
                    assert value.denominator % PRIME
                    row.append(value.numerator * pow(value.denominator, -1, PRIME) % PRIME)
                entries.append(row)
            rank = nmod_mat(entries, PRIME).rank()
        assert rank == len(original["kernel"]) - len(new["kernel"])
        rank_sum += rank
        block_records.append(dict(signature=new["signature"],
                                  original_kernel_dimension=len(original["kernel"]),
                                  dotted_rank_mod_prime=rank,
                                  joint_dimension=len(new["kernel"])))
    assert sorted(all_indices) == list(range(len(basis)))
    assert coordinates == joint["frame_coordinates"]
    assert len(set(coordinates)) == len(coordinates) == len(columns) == 152
    for number, vector in enumerate(columns):
        coefficients = {index: Fraction(value) for index, value in vector}
        assert all(coefficients.get(coordinate, 0) == int(number == other)
                   for other, coordinate in enumerate(coordinates))
    characters = character_coefficients()
    shifted_dimension = sum(row["sign"] * row["coefficient"] for row in characters)
    assert shifted_dimension == rank_sum == 59
    assert 211 - shifted_dimension == len(columns)
    return dict(
        schema="independent-complete-scalar-dotted-frame-v1", passed=True,
        flavour_packet_sha256=digest(flavour_path), joint_packet_sha256=digest(joint_path),
        prerequisite_review_sha256=digest(prerequisite_path),
        prerequisite_code_sha256=digest(prerequisite_code),
        reviewer_sha256=digest(Path(__file__)),
        complete_ordered_coordinates=len(basis), complete_signature_blocks=len(block_records),
        scalar_kernel_dimension=211, dotted_rank=rank_sum, joint_kernel_dimension=len(columns),
        exact_rational_raising_equations_checked=residual_equations,
        all_three_raising_residuals_zero=True, complete_152_coordinate_identity=True,
        independent_shifted_character_coefficients=characters,
        shifted_scalar_kernel_dimension=shifted_dimension, rank_prime=PRIME,
        complete_block_rank_checks=block_records,
        producer_code_imported=False, target_source_or_finite_relation_evaluated=False,
        scope="Full simultaneous invariant frame only; not a first-image or later-page decision.",
        processor_nanoseconds=time.process_time_ns() - start_cpu,
        elapsed_nanoseconds=time.monotonic_ns() - start_wall,
        peak_rss_kib_before_serialization=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[4]
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--flavour", type=Path, default=root / "algorithms/higher_lifts_20261211/so19-flavour-frame.json.gz")
    parser.add_argument("--joint", type=Path, default=root / "algorithms/higher_lifts_20261211/so19-joint-frame.json.gz")
    parser.add_argument("--prerequisite", type=Path, default=here / "flavour-frame-review.json")
    parser.add_argument("--prerequisite-code", type=Path, default=here / "verify_flavour_frame.py")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = calculate(args.flavour, args.joint, args.prerequisite, args.prerequisite_code)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in (
        "passed", "complete_ordered_coordinates", "joint_kernel_dimension", "dotted_rank",
        "exact_rational_raising_equations_checked", "processor_nanoseconds"
    )}))
