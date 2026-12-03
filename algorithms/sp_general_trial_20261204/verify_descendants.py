#!/usr/bin/env python3
"""Generic exact symmetry checks; no group-specific cohomology is evaluated."""
from __future__ import annotations

from collections import Counter
import argparse
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

import descendants as subject

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "native_solver_20261204"))
from sp3_verify import canonical_literal, q_literal
import sp3_native as native


def clean(row):
    return {word: value for word, value in row.items() if value}


def add(left, right, scale=1):
    result = Counter(left)
    for word, value in right.items():
        result[word] += scale * value
    return clean(result)


def odd(letter):
    return int(len(letter[2]) % 2 == 0)


def split_letter(letter):
    """Independent literal superfield coefficient of Q0, before taking traces."""
    a, b, theta = letter
    row = Counter()
    for left_a in range(a + 1):
        for left_b in range(b + 1):
            for bits in product((0, 1), repeat=len(theta)):
                left_theta = tuple(t for t, bit in zip(theta, bits) if bit)
                right_theta = tuple(t for t, bit in zip(theta, bits) if not bit)
                left = left_a, left_b, left_theta
                right = a - left_a, b - left_b, right_theta
                if not sum(left[:2]) + len(left_theta) or not sum(right[:2]) + len(right_theta):
                    continue
                inversions = sum(i > j for i in left_theta for j in right_theta)
                exponent = len(theta) + odd(left) * len(right_theta) + inversions
                row[left, right] += (-1) ** exponent
    return clean(row)


def free_q(row):
    answer = Counter()
    for word, value in row.items():
        preceding = 0
        for position, letter in enumerate(word):
            for split, coefficient in split_letter(letter).items():
                answer[word[:position] + split + word[position + 1:]] += (
                    value * coefficient * (-1) ** preceding)
            preceding += odd(letter)
    return clean(answer)


def free_action(row, operator):
    answer = Counter()
    degree = subject.operator_parity(operator)
    for word, value in row.items():
        preceding = 0
        for position, letter in enumerate(word):
            coefficient, image = subject.on_letter(letter, operator)
            if coefficient:
                answer[word[:position] + (image,) + word[position + 1:]] += (
                    value * coefficient * (-1) ** (degree * preceding))
            preceding += odd(letter)
    return clean(answer)


def verify(output):
    start = time.monotonic_ns()
    letters = [(a, b, tuple(theta)) for a in range(4) for b in range(4 - a)
               for count in range(4) for theta in combinations(range(3), count)
               if a + b + count]
    positive = subject.operators()
    reverse = [("odd_linear_reverse", spin, flavour) for spin in (0, 1)
               for flavour in range(3)]
    checked, defects = 0, 0
    for letter, operator in product(letters, positive + reverse):
        row = {(letter,): 1}
        degree = subject.operator_parity(operator)
        residual = add(free_q(free_action(row, operator)),
                       free_action(free_q(row), operator), -(-1) ** degree)
        kind, spin, flavour = operator
        if kind == "z_translation":
            first = int(spin == 0), int(spin == 1), ()
        elif kind == "theta_translation":
            first = 0, 0, (flavour,)
        else:
            first = None
        expected = {}
        if first is not None:
            expected = add({(first, letter): (-1) ** degree},
                           {(letter, first): -(-1) ** (degree + odd(first) * odd(letter))})
            defects += 1
        assert residual == expected, ("Q0 chain identity", letter, operator, residual, expected)
        checked += 1

    odd_generators = positive[2:]
    anticommutators = 0
    for letter, left, right in product(letters, odd_generators, odd_generators):
        row = {(letter,): 1}
        value = add(free_action(free_action(row, right), left),
                    free_action(free_action(row, left), right))
        first, second = (left, right) if left[0] == "theta_translation" else (right, left)
        expected = {}
        if (first[0] == "theta_translation" and second[0] == "odd_linear"
                and first[2] == second[2]):
            expected = free_action(row, ("z_translation", second[1], None))
        assert value == expected, ("positive symmetry algebra", letter, left, right)
        anticommutators += 1

    short = [letter for letter in letters if sum(letter[:2]) + len(letter[2]) <= 2]
    traces = set()
    for count in (2, 3):
        for trace in product(short, repeat=count):
            sign, multi = canonical_literal((trace,))
            if sign:
                traces.add(multi)
    # Multitraces test the sign across a trace boundary, including two odd factors.
    pairs = sorted(multi[0] for multi in traces if len(multi[0]) == 2)
    for left, right in product(pairs[:19], pairs[:19]):
        sign, multi = canonical_literal((left, right))
        if sign:
            traces.add(multi)
    trace_checks = 0
    for multi in sorted(traces):
        assert native.canonical(multi) == (1, multi)
        row = {multi: 1}
        for operator in positive + reverse:
            image = subject.apply(row, operator, native.canonical)
            assert image == subject.apply(row, operator, canonical_literal)
            residual = add(q_literal(image),
                           subject.apply(q_literal(row), operator, canonical_literal),
                           -(-1) ** subject.operator_parity(operator))
            assert not residual, ("invariant trace chain identity", multi, operator, residual)
            trace_checks += 1
    record = {
        "status": "passed", "scope": "generic native symmetry algebra only",
        "finite_colour_evaluations": 0, "target_sector_computations": 0,
        "admissible_letters": len(letters), "positive_generators": len(positive),
        "reverse_odd_generators": len(reverse), "free_letter_chain_identities": checked,
        "explicit_inner_derivation_defects": defects,
        "positive_odd_anticommutators": anticommutators,
        "distinct_canonical_trace_controls": len(traces), "invariant_trace_checks": trace_checks,
        "quantum_Ward_identity_claim": False,
        "complete_descendant_quotient_claim": False,
        "wall_ns": time.monotonic_ns() - start,
        "source_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in (Path(__file__), HERE / "descendants.py",
                                       HERE.parent / "native_solver_20261204/sp3_verify.py")},
        "shared_native_definitions": native.source_inputs(),
    }
    Path(output).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: value for key, value in record.items()
                      if key not in ("source_sha256", "shared_native_definitions")}), flush=True)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify(args.output)
