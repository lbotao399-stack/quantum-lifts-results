#!/usr/bin/env python3
"""Exact entire conserved-charge-line character and index; standard library only.

The calculation uses the original C2 adjoint and native letter convention.
Character coefficient extraction counts multiplicities; it does not construct
states or act on any state by a projection. No differential rank is inferred.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import argparse
import hashlib
import json
import math
import time

HERE = Path(__file__).resolve().parent
ROOTS = ((1, 1), (1, -1), (-1, 1), (-1, -1),
         (2, 0), (-2, 0), (0, 2), (0, -2))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def authenticate_sources():
    directory = HERE / "vendored_index"
    manifest = json.loads((directory / "MANIFEST.json").read_text())
    for record in manifest["files"]:
        source = directory / record["path"]
        assert len(source.read_bytes()) == record["bytes"]
        assert sha256(source) == record["sha256"]
    return {record["path"]: record["sha256"] for record in manifest["files"]}


@lru_cache(None)
def contents(weight, length):
    """Original public native.py content enumeration, with names made explicit."""
    if min(weight) < 0 or length < 0 or sum(weight) < length:
        return ()
    alphabet = []
    for a, b in product(range(weight[0] + 1), range(weight[1] + 1)):
        for bits in product((0, 1), repeat=3):
            degree = (a, b) + bits
            if (1 <= sum(degree) <= sum(weight) - length + 1
                    and all(x <= y for x, y in zip(degree, weight))):
                letter = (a, b, tuple(i for i, value in enumerate(bits) if value))
                alphabet.append((degree, letter))
    alphabet.sort(reverse=True)
    answer = []

    def visit(start, remaining, left, word):
        if not left:
            if not any(remaining):
                answer.append(tuple(sorted(word)))
            return
        for position in range(start, len(alphabet)):
            degree, letter = alphabet[position]
            maximum = min([left] + [remaining[k] // degree[k]
                                   for k in range(5) if degree[k]])
            for count in range(1, maximum + 1):
                visit(position + 1,
                      tuple(remaining[k] - count * degree[k] for k in range(5)),
                      left - count, word + (letter,) * count)

    visit(0, weight, length, ())
    return tuple(answer)


@lru_cache(None)
def partitions(number, largest=None):
    if not number:
        return ((),)
    if largest is None:
        largest = number
    return tuple((first,) + rest
                 for first in range(min(number, largest), 0, -1)
                 for rest in partitions(number - first, first))


@lru_cache(None)
def weyl_denominator():
    coefficients = {(0, 0): 1}
    for a, b in ROOTS:
        updated = Counter(coefficients)
        for (u, v), coefficient in coefficients.items():
            updated[u + a, v + b] -= coefficient
        coefficients = {weight: n for weight, n in updated.items() if n}
    assert coefficients[0, 0] == 8
    return coefficients


@lru_cache(None)
def invariant_cycles(cycles):
    character = {(0, 0): 1}
    for length in cycles:
        updated = Counter()
        for (u, v), coefficient in character.items():
            updated[u, v] += 2 * coefficient
            for a, b in ROOTS:
                updated[u + length * a, v + length * b] += coefficient
        character = dict(updated)
    numerator = sum(n * character.get((-a, -b), 0)
                    for (a, b), n in weyl_denominator().items())
    assert numerator % 8 == 0
    return numerator // 8


@lru_cache(None)
def invariant_content(bosons, fermions):
    coefficients = {(): Fraction(1)}
    for count, odd in ([(n, False) for n in bosons]
                       + [(n, True) for n in fermions]):
        updated = defaultdict(Fraction)
        for parts in partitions(count):
            denominator = math.prod(k ** n * math.factorial(n)
                                    for k, n in Counter(parts).items())
            factor = Fraction((-1) ** (count - len(parts)) if odd else 1,
                              denominator)
            for previous, coefficient in coefficients.items():
                updated[tuple(sorted(previous + parts, reverse=True))] += (
                    coefficient * factor)
        coefficients = {parts: n for parts, n in updated.items() if n}
    value = sum(n * invariant_cycles(parts)
                for parts, n in coefficients.items())
    assert value.denominator == 1 and value >= 0
    return int(value)


def multiplicity(weight, length):
    counts = Counter()
    rho = (2, 1, 0)
    for shift, dotted_sign in ((0, 1), (1, -1)):
        for permutation in permutations(range(3)):
            flavour_sign = (-1) ** sum(
                permutation[i] > permutation[j]
                for i in range(3) for j in range(i + 1, 3))
            moved = (weight[0] + shift, weight[1] - shift) + tuple(
                weight[i + 2] + rho[i] - rho[permutation[i]] for i in range(3))
            for word in contents(moved, length):
                occupancy = Counter(word)
                bosons = tuple(sorted((n for letter, n in occupancy.items()
                                       if len(letter[2]) % 2 == 1), reverse=True))
                fermions = tuple(sorted((n for letter, n in occupancy.items()
                                         if len(letter[2]) % 2 == 0), reverse=True))
                counts[sum(fermions)] += (flavour_sign * dotted_sign
                                         * invariant_content(bosons, fermions))
    assert all(n >= 0 for n in counts.values())
    return {str(k): n for k, n in sorted(counts.items()) if n}


def calculate():
    records = []
    for t in range(4):
        weight = (t, t, 4 - t, 3 - t, 3 - t)
        lengths = []
        for length in range(sum(weight) + 1):
            values = multiplicity(weight, length)
            lengths.append({
                "native_length": length,
                "dimension_by_fermion_number": values,
                "dimension": sum(values.values()),
                "signed_dimension": sum((-1) ** int(k) * n
                                        for k, n in values.items()),
            })
        records.append({
            "t": t, "native_weight": list(weight),
            "all_native_lengths": lengths,
            "signed_sum": sum(row["signed_dimension"] for row in lengths),
            "E9_native_length": 8 - t,
        })
    total = sum(record["signed_sum"] for record in records)
    assert [record["signed_sum"] for record in records] == [2, -28, 31, -2]
    assert total == 3
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=HERE / "index.json")
    args = parser.parse_args()
    started = time.process_time()
    source_hashes = authenticate_sources()
    records = calculate()
    result = {
        "base_commit": "f211a54107d2d44128538bf445f293837640762a",
        "method": "Exact symmetric/exterior cycle index and full C2 Weyl denominator.",
        "source_snapshot_sha256": source_hashes,
        "code_sha256": sha256(Path(__file__)),
        "gauge_group": "USp(4)", "adjoint_dimension": 10,
        "adjoint_root_weights": [list(root) for root in ROOTS],
        "adjoint_zero_weight_multiplicity": 2,
        "Weyl_group_order": 8,
        "conserved_physical_charges": {
            "R_i_plus_J_L": [4, 3, 3], "J_R": 0,
            "flavour_Dynkin": [1, 0], "dotted_spin": 0,
        },
        "native_fermion_parity": "1 minus the number of flavour indices, modulo two.",
        "records": records,
        "length_sectors_checked_including_zeros": 38,
        "nonzero_length_sectors": sum(row["dimension"] != 0
                                      for record in records
                                      for row in record["all_native_lengths"]),
        "nonzero_fermion_refined_character_values": sum(
            len(row["dimension_by_fermion_number"])
            for record in records for row in record["all_native_lengths"]),
        "total_signed_index": sum(record["signed_sum"] for record in records),
        "physical_survival_of_all_23_states_proved": False,
        "scope": "Complete cochain characters and conserved-charge-line Euler coefficient; no new differential rank, cohomology dimension, or lifting decision.",
        "naive_index_saturation_conclusion": "The full index coefficient is 3, so absolute-index-equals-23 saturation cannot prove survival of the entire E9 harmonic block. This does not prove any of its states lifts.",
        "score_change": 0,
    }
    assert result["nonzero_length_sectors"] == 27
    assert result["nonzero_fermion_refined_character_values"] == 51
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"passed": True, "index": 3,
                      "all_length_sectors": 38,
                      "output_sha256": sha256(args.output),
                      "cpu_seconds": time.process_time() - started}))


if __name__ == "__main__":
    main()
