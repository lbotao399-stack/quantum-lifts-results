#!/usr/bin/env python3
"""Independent direct-weight verification of every conserved-line character.

Does not import index.py, the original cycle-index implementation, or any
historical mathematical runtime. Uses only Python standard-library integers.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import product, permutations
from pathlib import Path
import argparse
import hashlib
import json
import math
import time

HERE = Path(__file__).resolve().parent
# Native C2 adjoint weights, including the two independent zero weights.
WEIGHTS = ((0, 0), (0, 0), (2, 0), (-2, 0), (0, 2), (0, -2),
           (1, 1), (1, -1), (-1, 1), (-1, -1))
POSITIVE_ROOTS = ((2, 0), (0, 2), (1, -1), (1, 1))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(first, second):
    answer = defaultdict(int)
    for (u, v), left in first.items():
        for (a, b), right in second.items():
            answer[u + a, v + b] += left * right
    return dict(answer)


@lru_cache(None)
def adjoint_power(number, exterior):
    """Multiply ten one-weight factors; no partitions or Adams operations."""
    layers = [{} for _ in range(number + 1)]
    layers[0] = {(0, 0): 1}
    for u, v in WEIGHTS:
        updated = [defaultdict(int) for _ in range(number + 1)]
        for previous, layer in enumerate(layers):
            limit = min(1, number - previous) if exterior else number - previous
            for copies in range(limit + 1):
                for (a, b), value in layer.items():
                    updated[previous + copies][a + copies * u, b + copies * v] += value
        layers = [dict(layer) for layer in updated]
    character = layers[number]
    expected = math.comb(10, number) if exterior and number <= 10 else (
        0 if exterior else math.comb(9 + number, number))
    assert sum(character.values()) == expected
    return character


@lru_cache(None)
def positive_denominator():
    result = {(0, 0): 1}
    for a, b in POSITIVE_ROOTS:
        updated = defaultdict(int, result)
        for (u, v), value in result.items():
            updated[u - a, v - b] -= value
        result = {weight: value for weight, value in updated.items() if value}
    return result


@lru_cache(None)
def invariant_multiplicity(boson_occupancies, fermion_occupancies):
    character = {(0, 0): 1}
    for number in boson_occupancies:
        character = multiply(character, adjoint_power(number, False))
    for number in fermion_occupancies:
        character = multiply(character, adjoint_power(number, True))
    # A single positive-root Weyl denominator, instead of the construction's
    # all-root denominator divided by the Weyl-group order.
    return sum(coefficient * character.get((-u, -v), 0)
               for (u, v), coefficient in positive_denominator().items())


@lru_cache(None)
def count_weight(weight, length):
    if min(weight) < 0 or length < 0 or sum(weight) < length:
        return ()
    alphabet = []
    for a in range(weight[0] + 1):
        for b in range(weight[1] + 1):
            for bits in product((0, 1), repeat=3):
                degree = (a, b) + bits
                if any(degree) and all(x <= y for x, y in zip(degree, weight)):
                    alphabet.append((degree, sum(bits) % 2 == 0))
    alphabet.sort(reverse=True)
    result = defaultdict(int)

    def visit(start, left, remaining, bosons, fermions):
        if left == 0:
            if not any(remaining):
                value = invariant_multiplicity(tuple(sorted(bosons, reverse=True)),
                                               tuple(sorted(fermions, reverse=True)))
                result[sum(fermions)] += value
            return
        if sum(remaining) < left:
            return
        for position in range(start, len(alphabet)):
            degree, odd = alphabet[position]
            available = min([left] + [remaining[k] // degree[k]
                                     for k in range(5) if degree[k]])
            for copies in range(1, available + 1):
                next_remaining = tuple(remaining[k] - copies * degree[k]
                                       for k in range(5))
                visit(position + 1, left - copies, next_remaining,
                      bosons if odd else bosons + (copies,),
                      fermions + (copies,) if odd else fermions)

    visit(0, length, weight, (), ())
    return tuple(sorted(result.items()))


def highest_multiplicities(weight, length):
    answer = defaultdict(int)
    rho = (2, 1, 0)
    for moved_rho in permutations(rho):
        inversions = sum(moved_rho[i] < moved_rho[j]
                         for i in range(3) for j in range(i + 1, 3))
        flavour_degree = tuple(weight[i + 2] + rho[i] - moved_rho[i]
                               for i in range(3))
        for dotted_shift in (0, 1):
            moved = (weight[0] + dotted_shift, weight[1] - dotted_shift) + flavour_degree
            for fermions, value in count_weight(moved, length):
                answer[fermions] += (-1) ** (inversions + dotted_shift) * value
    assert all(value >= 0 for value in answer.values())
    return {str(key): value for key, value in sorted(answer.items()) if value}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", type=Path, default=HERE / "index.json")
    parser.add_argument("--output", type=Path, default=HERE / "index-independent.json")
    args = parser.parse_args()
    started = time.process_time()
    reference = json.loads(args.reference.read_text())
    records = []
    for t in range(4):
        weight = (t, t, 4 - t, 3 - t, 3 - t)
        lengths = []
        for length in range(11 - t):
            values = highest_multiplicities(weight, length)
            lengths.append({
                "native_length": length, "dimension_by_fermion_number": values,
                "dimension": sum(values.values()),
                "signed_dimension": sum((-1) ** int(k) * n for k, n in values.items()),
            })
        records.append({"t": t, "native_weight": list(weight),
                        "all_native_lengths": lengths,
                        "signed_sum": sum(row["signed_dimension"] for row in lengths),
                        "E9_native_length": 8 - t})
    assert records == reference["records"], "A complete native character differs."
    total = sum(record["signed_sum"] for record in records)
    assert total == reference["total_signed_index"] == 3
    receipt = {
        "passed": True,
        "method": "Direct ten-weight symmetric/exterior generating products and positive-root C2 Weyl coefficient; no cycle-index construction imported.",
        "reference_sha256": digest(args.reference),
        "code_sha256": digest(Path(__file__)),
        "all_native_length_sectors_checked": 38,
        "nonzero_fermion_refined_character_values_checked": 51,
        "complete_records": records,
        "total_signed_index": total,
        "score_change": 0,
        "scope": "Independent exact cochain-character and Euler verification; no physical survival or lift assertion.",
    }
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"passed": True, "index": total,
                      "output_sha256": digest(args.output),
                      "cpu_seconds": time.process_time() - started}))


if __name__ == "__main__":
    main()
