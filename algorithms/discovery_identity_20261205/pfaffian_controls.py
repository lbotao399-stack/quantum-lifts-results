#!/usr/bin/env python3
"""Generic exact controls for graded Pfaffian trace identities.

These are universal multilinear identity controls, not discovery tasks.
They use native Sp ranks three/four and no cohomology answer data.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "algorithms/native_solver_20261204"),
                str(ROOT / "algorithms/sp4_discovery_20261204")]
import sp3_native as native
import minimal_relation_witness as previous
import pfaffian


def matrices(rank, letters, seed):
    rng = random.Random(seed)
    size = 2 * rank
    form = np.zeros((size, size), dtype=object)
    for i in range(rank):
        form[i, rank + i] = 1
        form[rank + i, i] = -1
    result = {}
    for letter in sorted(set(letters)):
        raw = np.asarray([[rng.randrange(-2, 3) for _ in range(size)]
                          for _ in range(size)], dtype=object)
        value = -form @ (raw + raw.T)
        assert not any((value.T @ form + form @ value).flat)
        result[letter] = value
    return result


def evaluate(row, values, letters):
    """Exact coefficient of the ordered independent odd slot generators."""
    odd_ids = {letter: i for i, letter in enumerate(letters) if native.is_ferm(letter)}
    cache, total = {}, 0
    size = len(next(iter(values.values())))
    for word, coefficient in row.items():
        odd = [odd_ids[letter] for trace in word for letter in trace if letter in odd_ids]
        if len(odd) != len(set(odd)):
            continue
        coefficient *= (-1) ** sum(a > b for i, a in enumerate(odd) for b in odd[i + 1:])
        for trace in word:
            if trace not in cache:
                product = np.eye(size, dtype=object)
                for letter in trace:
                    product = product @ values[letter]
                cache[trace] = int(sum(product[i, i] for i in range(size)))
            coefficient *= cache[trace]
        total += coefficient
    return total


def native_row(rank, letters, recipe):
    return pfaffian.relation(rank, letters, recipe["selected_vertices"],
        recipe["remaining_matching"], native.canonical, native.is_ferm)


def run(output):
    start, records, comparisons = time.monotonic_ns(), [], []
    for rank in (3, 4):
        length = 2 * rank + 2
        patterns = [0, 1, 2, length - 1, length]
        for odd_count in patterns:
            letters = tuple((i + 1, 0, () if i < odd_count else (0,)) for i in range(length))
            recipe = next(pfaffian.recipes(rank, letters, 2026120500 + rank, 1))
            row = native_row(rank, letters, recipe)
            assert row
            for seed in (31571, 31583):
                value = evaluate(row, matrices(rank, letters, seed), letters)
                assert value == 0
                records.append({"rank": rank, "length": length, "odd_slots": odd_count,
                                "seed": seed, "terms": len(row), "exact_integer_value": value})
            pair_word = tuple((letters[i], letters[i + 1]) for i in range(0, length, 2))
            old = dict(previous.pfaffian_relation(pair_word))
            orientation = (-1) ** (rank + 1)
            assert row == {word: orientation * coefficient for word, coefficient in old.items()}
            comparisons.append({"rank": rank, "odd_slots": odd_count,
                "native_old_relation_orientation": orientation, "all_coefficients_equal": True})
    # Existing defining-trace Newton identity: no rescaling of the matrices.
    letter = (0, 0, (0,))
    letters = (letter,) * 8
    row = native_row(3, letters, next(pfaffian.recipes(3, letters, 11, 1)))
    by_lengths = {tuple(sorted(map(len, word))): int(value) for word, value in row.items()}
    expected = {(2, 2, 2, 2): 1, (2, 2, 4): -12, (4, 4): 12, (2, 6): 32, (8,): -48}
    assert by_lengths == expected, by_lengths
    for seed in (55301, 55313):
        assert evaluate(row, matrices(3, letters, seed), letters) == 0
    # The same nonzero polynomial is not a universal stable trace identity.
    higher_rank_value = evaluate(row, matrices(4, letters, 55331), letters)
    assert higher_rank_value != 0
    # Arbitrary complementary matchings, including an unselected extra slot.
    letters = tuple((i + 1, 0, () if i in (0, 2, 5, 8) else (0,)) for i in range(9))
    arbitrary = []
    for recipe in list(pfaffian.recipes(3, letters, 2026120591, 28))[-12:]:
        row = native_row(3, letters, recipe)
        value = evaluate(row, matrices(3, letters, 62611), letters)
        assert value == 0
        arbitrary.append({"recipe": recipe, "terms": len(row), "exact_integer_value": value})
    assert any(item["terms"] for item in arbitrary)
    rejected = []
    for name, args in [
        ("low rank", (2, letters, list(range(6)), [])),
        ("duplicate selected vertex", (3, letters, [0] * 8, [])),
        ("missing complementary matching", (3, letters, list(range(8)), [])),
    ]:
        try:
            pfaffian.relation(*args, native.canonical, native.is_ferm)
        except ValueError:
            rejected.append(name)
        else:
            raise AssertionError("Accepted malformed recipe")
    result = {"passed": True, "scope": "Generic graded defining-matrix identities only; no target cohomology calculation",
        "exact_integer_controls": records, "independent_existing_diagram_comparisons": comparisons,
        "scalar_degree_eight_identity_by_trace_lengths": [[list(k), v] for k, v in sorted(by_lengths.items())],
        "rank_four_nonzero_control_for_rank_three_identity": str(higher_rank_value),
        "arbitrary_complementary_matching_controls": arbitrary, "rejected_inputs": rejected,
        "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in (HERE / "pfaffian.py", Path(__file__), ROOT / "algorithms/sp4_discovery_20261204/minimal_relation_witness.py")},
        "wall_ns": time.monotonic_ns() - start}
    native.save_json(output, result)
    print(json.dumps({"passed": True, "exact_controls": len(records) + len(arbitrary) + 3,
                      "native_diagram_comparisons": len(comparisons), "wall_ns": result["wall_ns"]}), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "PFAFFIAN_CONTROLS.json")
    run(parser.parse_args().output)
