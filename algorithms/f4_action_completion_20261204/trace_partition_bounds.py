"""Exact universal trace-bank multiplicities for the fixed F4 middle sector.

This computes only representation-theoretic upper bounds. It generates no
candidate invariant, evaluates no F4 tensor and claims no completeness.
All matrix letters retain the existing self-dual transpose convention.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import factorial, gcd
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "symplectic_independent_20261204"))
from characters import partitions, symmetric_character


def multiply(left, right):
    answer = Counter()
    for a, x in left.items():
        for b, y in right.items():
            answer[tuple(sorted(a + b, reverse=True))] += x * y
    return {key: value for key, value in answer.items() if value}


@cache
def trace_cycle_index(length):
    """Dihedral rotations and transpose-signed reflections of an even trace."""
    answer = Counter()
    for shift in range(length):
        count = gcd(length, shift)
        answer[(length // count,) * count] += Fraction(1, 2 * length)
    for shift in range(length):
        unseen = set(range(length))
        cycles = []
        while unseen:
            start = next(iter(unseen))
            item = start
            size = 0
            while item in unseen:
                unseen.remove(item)
                size += 1
                item = (shift - item) % length
            cycles.append(size)
        answer[tuple(sorted(cycles, reverse=True))] += Fraction((-1) ** length, 2 * length)
    return {key: value for key, value in answer.items() if value}


@cache
def symmetric_trace_factors(length, count):
    """The exact cycle index of an unordered product of count identical traces."""
    answer = Counter()
    for outer in partitions(count):
        denominator = 1
        for size, multiplicity in Counter(outer).items():
            denominator *= size ** multiplicity * factorial(multiplicity)
        term = {(): Fraction(1, denominator)}
        for size in outer:
            inner = {tuple(size * x for x in cycles): value
                     for cycles, value in trace_cycle_index(length).items()}
            term = multiply(term, inner)
        for cycles, value in term.items():
            answer[cycles] += value
    return {key: value for key, value in answer.items() if value}


def marked_trace_cycle_index(first_jets):
    """Cyclicity fixes the sole odd second jet first; reversal acts on the rest."""
    answer = Counter()
    answer[(1,) * first_jets] += Fraction(1, 2)
    answer[(2,) * (first_jets // 2) + (1,) * (first_jets % 2)] += Fraction((-1) ** (first_jets + 1), 2)
    return {key: value for key, value in answer.items() if value}


def bound(lengths, marked):
    term = marked_trace_cycle_index(marked - 1)
    remaining = Counter(lengths)
    remaining[marked] -= 1
    for length, count in remaining.items():
        term = multiply(term, symmetric_trace_factors(length, count))
    if any(sum(cycles) != 12 for cycles in term):
        raise ArithmeticError("the full twelve-even-letter slot space was not retained")
    result = []
    for shape in ((4, 4, 3, 1), (4, 3, 3, 2)):
        value = sum(coefficient * symmetric_character(shape, cycles)
                    for cycles, coefficient in term.items())
        if value.denominator != 1 or value < 0:
            raise ArithmeticError((lengths, marked, shape, value))
        result.append(int(value))
    return result


def main():
    rows = []
    for lengths in partitions(13):
        if min(lengths) < 2:
            continue
        marked_rows = []
        for marked in sorted(set(lengths)):
            values = bound(lengths, marked)
            marked_rows.append({"marked_trace_length": marked,
                                "Pieri_multiplicities": values,
                                "upper_bound": sum(values)})
        rows.append({"trace_lengths": list(lengths), "marked_cases": marked_rows,
                     "upper_bound": sum(row["upper_bound"] for row in marked_rows)})
    connected = next(row for row in rows if row["trace_lengths"] == [13])
    if connected["upper_bound"] != 3000:
        raise ArithmeticError("independent connected-bound comparison failed")
    # Small matrix words give the familiar symmetric length-two and alternating
    # length-three modules. These controls also test the nonfaithful D2 action.
    for length, shape, expected in ((2, (2,), 1), (2, (1, 1), 0),
                                    (3, (3,), 0), (3, (1, 1, 1), 1)):
        value = sum(c * symmetric_character(shape, cycles)
                    for cycles, c in trace_cycle_index(length).items())
        if value != expected:
            raise ArithmeticError((length, shape, value, expected))
    output = {"schema": "f4-universal-multitrace-upper-bounds-v1", "passed": True,
              "ordinary_Taylor_highest_weight": [4, 4, 4, 2],
              "Pieri_shapes": [[4, 4, 3, 1], [4, 3, 3, 2]],
              "source_length": 13, "second_jets": 1,
              "full_F4_middle_dimension": 3720,
              "formal_upper_bound_sum": sum(row["upper_bound"] for row in rows),
              "rows": rows,
              "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "character_code_sha256": sha256((HERE.parent / "symplectic_independent_20261204" / "characters.py").read_bytes()).hexdigest(),
              "scope": "Universal trace-word upper bounds before F4 identities; no native basis or invariant-spanning assertion.",
              "points_claimed": 0}
    (HERE / "trace-partition-bounds.json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"formal_upper_bound_sum": output["formal_upper_bound_sum"],
                      "rows": [{"trace_lengths": row["trace_lengths"], "upper_bound": row["upper_bound"]}
                               for row in rows]}, indent=2))


if __name__ == "__main__":
    main()
