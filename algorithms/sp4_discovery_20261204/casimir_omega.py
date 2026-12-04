#!/usr/bin/env python3
"""Exact supermatrix-unit and Casimir checks for the registered Sp4 block.

Indices 0,1 are the two even Taylor coordinates and 2,3,4 the three odd
coordinates.  The letter action is independently specified below; comparison
with the previously registered suspended action is a check, not its definition.
The script never identifies a nonzero return with full primitive independence.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import canonical_literal, decode_rows, load, odd, q_literal
from super_transport import apply as registered_action, raw_q


def coordinate_odd(i):
    return int(i >= 2)


def unit_letter(letter, i, j):
    a, b, theta = letter
    exponent = 0
    if i == j:
        coefficient = (a, b)[i] if i < 2 else int(i - 2 in theta)
        return (letter, coefficient) if coefficient else None
    if j < 2:
        if not (a, b)[j]:
            return None
        powers = [a, b]
        powers[j] -= 1
        if i < 2:
            coefficient = powers[i] + 1
            powers[i] += 1
        else:
            if i - 2 in theta:
                return None
            exponent = len(theta) + sum(k < i - 2 for k in theta)
            theta = tuple(sorted(theta + (i - 2,)))
            coefficient = (-1) ** exponent
        return (powers[0], powers[1], theta), coefficient
    if j - 2 not in theta:
        return None
    position = theta.index(j - 2)
    old_count = len(theta)
    theta = tuple(k for k in theta if k != j - 2)
    if i < 2:
        powers = [a, b]
        coefficient = (powers[i] + 1) * (-1) ** (old_count + 1 + position)
        powers[i] += 1
        return (powers[0], powers[1], theta), coefficient
    if i - 2 in theta:
        return None
    exponent = position + sum(k < i - 2 for k in theta)
    return (a, b, tuple(sorted(theta + (i - 2,)))), (-1) ** exponent


def unit_raw(sequence, i, j):
    result, preceding = Counter(), 0
    op_odd = (coordinate_odd(i) + coordinate_odd(j)) % 2
    for position, letter in enumerate(sequence):
        action = unit_letter(letter, i, j)
        if action:
            changed, coefficient = action
            result[sequence[:position] + (changed,) + sequence[position + 1:]] += coefficient * (-1) ** (op_odd * preceding)
        preceding += odd(letter)
    return {word: c for word, c in result.items() if c}


def unit(row, i, j):
    result = Counter()
    op_odd = (coordinate_odd(i) + coordinate_odd(j)) % 2
    for word, coefficient in row.items():
        preceding = 0
        for trace_index, trace in enumerate(word):
            for position, letter in enumerate(trace):
                action = unit_letter(letter, i, j)
                if action:
                    changed, factor = action
                    raw = word[:trace_index] + (trace[:position] + (changed,) + trace[position + 1:],) + word[trace_index + 1:]
                    sign, canonical = canonical_literal(raw)
                    if sign:
                        result[canonical] += coefficient * factor * sign * (-1) ** (op_odd * preceding)
                preceding += odd(letter)
    return {word: c for word, c in result.items() if c}


def add_to(result, row, coefficient=1):
    for word, value in row.items():
        result[word] += coefficient * value


def casimir(row):
    result = Counter()
    for i, j in product(range(5), repeat=2):
        add_to(result, unit(unit(row, j, i), i, j), (-1) ** coordinate_odd(j))
    return {word: c for word, c in result.items() if c}


def casimir_eigenvalue(partition):
    degree = sum(partition)
    contents = sum(j - i for i, width in enumerate(partition) for j in range(width))
    return -degree + 2 * contents


def controls():
    letters = [(a, b, tuple(i for i, bit in enumerate(bits) if bit))
               for a, b, bits in product(range(4), range(4), product((0, 1), repeat=3))
               if a + b + sum(bits)]
    bracket_checks, q_checks = 0, 0
    for letter in letters:
        for i, j, k, l in product(range(5), repeat=4):
            residual = Counter()
            for middle, c in unit_raw((letter,), k, l).items():
                add_to(residual, unit_raw(middle, i, j), c)
            sign = (-1) ** ((coordinate_odd(i) + coordinate_odd(j)) *
                           (coordinate_odd(k) + coordinate_odd(l)))
            for middle, c in unit_raw((letter,), i, j).items():
                add_to(residual, unit_raw(middle, k, l), -sign * c)
            if j == k:
                add_to(residual, unit_raw((letter,), i, l), -1)
            if i == l:
                add_to(residual, unit_raw((letter,), k, j), sign)
            assert not any(residual.values()), (letter, i, j, k, l, residual)
            bracket_checks += 1
        for i, j in product(range(5), repeat=2):
            residual = Counter()
            for middle, c in unit_raw((letter,), i, j).items():
                add_to(residual, raw_q(middle), c)
            sign = (-1) ** (coordinate_odd(i) + coordinate_odd(j))
            for middle, c in raw_q((letter,)).items():
                add_to(residual, unit_raw(middle, i, j), -sign * c)
            assert not any(residual.values()), (letter, i, j, residual)
            q_checks += 1
    shapes = [(3, 3) + (1,) * 7, (4, 3) + (1,) * 6, (4, 4) + (1,) * 5]
    eigenvalues = [casimir_eigenvalue(shape) for shape in shapes]
    assert eigenvalues == [-77, -55, -37]
    return {"passed": True, "complete_letter_count": len(letters),
            "all_supermatrix_unit_brackets": bracket_checks,
            "all_native_Q0_supercommutators": q_checks,
            "candidate_covariant_shapes": [list(shape) for shape in shapes],
            "casimir_eigenvalues": eigenvalues,
            "independent_letter_formula": True,
            "extension": "Supercommutators of derivations are derivations. The checked complete letter domain contains every registered cochain letter and its Q0 splitting; trace ideals are preserved by every linear equivariant letter substitution."}


def class_pairing(workdir, direct=False):
    workdir = Path(workdir)
    quotient = load(workdir / "quotient.json.gz")
    representatives = decode_rows(quotient["representatives"])
    assert len(representatives) == len(quotient["detectors"]) == 1
    source = representatives[0]
    words = [native.decoded(word) for word in quotient["detector_coordinate_words"]]
    detector = {words[i]: Fraction(c) for i, c in quotient["detectors"][0]["coefficients"]}
    def pairing(row):
        return sum(detector.get(word, 0) * c for word, c in q_literal(row).items())
    assert pairing(source) == 1
    ab = Counter()
    for dotted in (0, 1):
        first = registered_action(source, 0, dotted, reverse=True)
        second = registered_action(first, 0, dotted, reverse=False)
        # The independently defined standard Ez,theta equals minus native B.
        assert unit(source, dotted, 2) == {w: -c for w, c in first.items()}
        assert unit(first, 2, dotted) == second
        add_to(ab, second)
    ab = {word: c for word, c in ab.items() if c}
    shortcut = Counter({word: -77 * c for word, c in source.items()})
    add_to(shortcut, ab, -2)
    shortcut = {word: c for word, c in shortcut.items() if c}
    if direct:
        assert casimir(source) == shortcut
    eigenvalue = pairing(shortcut)
    eigenvalues = [-77, -55, -37]
    assert eigenvalue in eigenvalues
    return {"passed": True, "omega_dimension": 1, "source_detector_pairing": "1",
            "sum_native_A_B_pairing": str(pairing(ab)), "casimir_pairing": str(eigenvalue),
            "selected_shape": controls_shapes()[eigenvalues.index(eigenvalue)],
            "full_25_term_casimir_checked": direct,
            "registered_parent_is_same_GL_primitive": eigenvalue == -37,
            "translation_or_product_exclusion_claim": False,
            "quotient_sha256": native.sha256(workdir / "quotient.json.gz")}


def controls_shapes():
    return [[3, 3] + [1] * 7, [4, 3] + [1] * 6, [4, 4] + [1] * 5]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--direct-casimir", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = {"operator_controls": controls(), "source_sha256": native.sha256(Path(__file__))}
    if args.workdir:
        result["class_pairing"] = class_pairing(args.workdir, args.direct_casimir)
    native.save_json(args.out, result)
    print(json.dumps(result, sort_keys=True), flush=True)
