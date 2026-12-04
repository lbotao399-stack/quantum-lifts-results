"""Freeze a finite literal terminal trace bank before native evaluation.

Formal trace characters set sampling quotas, not F4 spanning assertions.
Only original epsilon slots and full native trace products are constructed.
"""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "algorithms/f4_action_completion_20261204"))
import trace_partition_bounds as characters

HEIGHTS = (4, 4, 3, 3)
OFFSETS = (0, 4, 8, 11)
SEED = 202612047001


def terminal_bound(lengths):
    index = {(): 1}
    for length, count in Counter(lengths).items():
        index = characters.multiply(index, characters.symmetric_trace_factors(length, count))
    value = sum(coefficient * characters.symmetric_character((4, 4, 4, 2), cycles)
                for cycles, coefficient in index.items())
    assert value.denominator == 1 and value >= 0
    return int(value)


def canonical_word(word):
    possibilities = {}
    size = len(word)
    for reverse in (False, True):
        original = tuple(reversed(range(size))) if reverse else tuple(range(size))
        for shift in range(size):
            order = original[shift:] + original[:shift]
            chosen = tuple(word[i] for i in order)
            epsilon = sum(a > b and word[a] == word[b]
                          for position, a in enumerate(order) for b in order[position + 1:])
            sign = (-1) ** (epsilon + (size if reverse else 0))
            possibilities.setdefault(chosen, set()).add(sign)
    key = min(possibilities)
    # A literal cyclic/transpose automorphism with opposite epsilon signs
    # proves the entire corresponding alternated trace zero.
    if len(possibilities[key]) != 1:
        return None
    return key


def canonical_product(words):
    result = []
    for word in words:
        word = canonical_word(tuple(word))
        if word is None:
            return None
        result.append(word)
    multiplicities = Counter(result)
    # Interchanging two identical odd-length trace factors crosses an odd
    # number of pairs within the original epsilon columns. The ordinary
    # scalar trace product is symmetric, so the alternating polynomial is zero.
    if any(len(word) % 2 and count > 1 for word, count in multiplicities.items()):
        return None
    return tuple(sorted(result))


def labelled_recipe(words):
    positions = list(OFFSETS)
    result = []
    for word in words:
        target = []
        for group in word:
            target.append([positions[group]])
            positions[group] += 1
        result.append(target)
    assert positions == [start + height for start, height in zip(OFFSETS, HEIGHTS)]
    assert sorted(token[0] for word in result for token in word) == list(range(14))
    return result


def main():
    rng = random.Random(SEED)
    rows, report = [], []
    for lengths in characters.partitions(14):
        if min(lengths) < 2:
            continue
        bound = terminal_bound(lengths)
        quota = 3 * bound
        seen = set()
        draws = zero_rejections = duplicate_rejections = 0
        while len(seen) < quota:
            draws += 1
            if draws > max(10000, 500 * quota):
                raise RuntimeError("finite candidate quota cannot be filled under the declared draw cap")
            labels = [group for group, height in enumerate(HEIGHTS) for _ in range(height)]
            rng.shuffle(labels)
            words, start = [], 0
            for length in lengths:
                words.append(labels[start:start + length])
                start += length
            candidate = canonical_product(words)
            if candidate is None:
                zero_rejections += 1
                continue
            if candidate in seen:
                duplicate_rejections += 1
                continue
            seen.add(candidate)
            rows.append({"id": len(rows), "kind": "trace", "trace_lengths": list(lengths),
                         "partition_candidate": len(seen) - 1, "traces": labelled_recipe(candidate)})
        report.append({"trace_lengths": list(lengths), "formal_trace_upper_bound": bound,
                       "candidate_quota": quota, "draws": draws,
                       "literal_symmetry_zero_rejections": zero_rejections,
                       "literal_duplicate_rejections": duplicate_rejections})
    assert len(report) == 34 and sum(row["formal_trace_upper_bound"] for row in report) == 1663
    assert len(rows) == 4989
    rows.append({"id": len(rows), "kind": "gram_determinant_product", "sizes": [3, 4],
                 "definition": "det(Tr26(X_i X_j)) for i,j=0,1,2 times det(Tr26(X_i X_j)) for i,j=0,1,2,3; coefficient exactly1"})
    output = {"schema": "f4-terminal-literal-candidate-bank-v1", "generator_seed": SEED,
              "native_Taylor_weight": [4, 4, 4, 2], "epsilon_column_heights": list(HEIGHTS),
              "complete_F4_character_dimension": 704, "formal_trace_upper_bound_sum": 1663,
              "candidate_count": len(rows), "partitions": report, "candidates": rows,
              "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "character_sources": {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                  for path in (Path(characters.__file__), ROOT / "algorithms/symplectic_independent_20261204/characters.py")},
              "native_evaluations_performed": False,
              "scope": "Finite independently selected literal trace bank plus the original Gram product. Quotas and formal characters do not prove F4 trace spanning or exclude Albert networks.",
              "points_claimed": 0}
    (HERE / "candidates.json").write_text(json.dumps(output, separators=(",", ":"), sort_keys=True) + "\n")
    print(json.dumps({"candidate_count": len(rows), "formal_trace_upper_bound_sum": 1663,
                      "partition_count": len(report), "total_draws": sum(row["draws"] for row in report),
                      "candidate_sha256": sha256((HERE / "candidates.json").read_bytes()).hexdigest()}), flush=True)


if __name__ == "__main__":
    main()
