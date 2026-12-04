#!/usr/bin/env python3
"""Decisive arbitrary-precision comparison of the bounded integer trace backend."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from exact_trace import ExactTraceEvaluator, checked_word_bound
from independent_exact import evaluate_words


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def independent_inputs(frame, words):
    ordered = sorted(frame.integer_letters)
    identifiers = {letter: i for i, letter in enumerate(ordered, 1)}
    parities = {identifiers[letter]: int(frame.integer_letters[letter][0])
                for letter in ordered}
    letters = {identifiers[letter]: frame.integer_letters[letter][1].tolist()
               for letter in ordered}
    encoded = [tuple(tuple(identifiers[letter] for letter in trace) for trace in word)
               for word in words]
    return letters, parities, encoded


def exact_expected(frame, words):
    return np.asarray(evaluate_words(*independent_inputs(frame, words),
                                    frame.k, frame.degrees[0]), dtype=np.int64)


def run(workdir):
    started = time.monotonic_ns()
    pins = {name: digest(HERE / name) for name in
            ("exact_trace.py", "integer_trace.cpp", "independent_exact.py", "independent_review.py")}
    even = [(0, 0, (i,)) for i in range(3)]
    odd = [(1, 0, ()), (0, 1, ()), (2, 0, ()), (1, 1, ()), (0, 2, ())]
    alphabet = even + odd
    cases = []
    coordinate_count = 0
    evaluator = ExactTraceEvaluator(workdir, cache_bytes=4 * 1024**2)
    for degree in range(6):
        if degree == 0:
            words = [((even[0], even[0]),), ((even[0], even[0], even[0]),),
                     ((even[0], even[0], even[0], even[0]),),
                     ((even[0], even[1]), (even[1], even[2]))]
        elif degree == 1:
            words = [((odd[0], even[0]),), ((odd[0], even[0], even[1]),),
                     ((odd[0], even[0], even[1], even[2]),),
                     ((odd[0], even[0]), (even[1], even[2]))]
        else:
            factors = tuple(odd[:degree])
            words = [(factors,), (factors + (even[0],),),
                     (factors + (even[0], even[1]),),
                     ((odd[0], even[0]), tuple(odd[1:degree]) + (even[1],)),
                     ((odd[0],) * degree + (even[2],),)]
        for points in (1, 2):
            frame = native.integer_frame(3, points, degree, alphabet,
                                         987100 + 17 * degree + points, 1000003)
            expected = exact_expected(frame, words)
            actual = evaluator.integer_values(words, frame)
            np.testing.assert_array_equal(actual, expected)
            assert np.max(np.abs(actual), initial=0) <= evaluator.statistics["maximum_word_bound"]
            coordinate_count += actual.size
            computed = evaluator.statistics["computed_words"]
            original = actual.copy()
            actual[:] = 123456789
            np.testing.assert_array_equal(evaluator.integer_values(words, frame), original)
            assert evaluator.statistics["computed_words"] == computed
            # The signed input frame is independent of the modular characteristic.
            for prime in (101, 1000033):
                alternative = native.integer_frame(3, points, degree, alphabet,
                    987100 + 17 * degree + points, prime)
                np.testing.assert_array_equal(evaluator.native_values(words, alternative, None),
                                              expected % prime)
                assert evaluator.statistics["computed_words"] == computed
                coordinate_count += expected.size
            # A changed actual matrix entry with the original seed must not hit
            # the old cache entry. Keep both signed and modular inputs coherent.
            changed_letter = even[0]
            frame.integer_letters[changed_letter][1][0, 0, 0, 0] += 1
            frame.L[changed_letter][1][0, 0, 0, 0] = (
                frame.integer_letters[changed_letter][1][0, 0, 0, 0] % frame.p)
            np.testing.assert_array_equal(evaluator.integer_values(words, frame),
                                          exact_expected(frame, words))
            assert evaluator.statistics["computed_words"] > computed
            coordinate_count += expected.size
            cases.append({"degree": degree, "points": points, "words": len(words),
                          "coordinates_per_comparison": int(expected.size),
                          "output_mutation_safe": True,
                          "prime_independent_cache_hit": True,
                          "changed_integer_matrix_forces_recomputation": True})

    frame = native.integer_frame(3, 1, 2, alphabet, 444, 1000003)
    good = ((odd[0], odd[1]),)
    bad_inputs = [([()], ValueError), ([((odd[0],),)], ValueError),
                  ([((even[0], even[1]),)], ValueError),
                  ([((odd[0], (9, 9, ())),)], ValueError)]
    # An empty batch is a valid complete zero-row evaluation, unlike an empty word.
    assert evaluator.integer_values([], frame).shape == (0, frame.ncols)
    rejected = 0
    for words, exception in bad_inputs:
        try:
            evaluator.integer_values(words, frame)
        except exception:
            rejected += 1
        else:
            raise AssertionError("Malformed word was accepted")
    for arguments in ((1, 0, 6, 2), (2, 3, 6, 2), (2, 0, 0, 2),
                      (2, 0, 6, -1), (100, 0, 6, 2), (2, 2, 6, 2**62)):
        try:
            checked_word_bound(*arguments)
        except (ValueError, OverflowError):
            rejected += 1
        else:
            raise AssertionError("Unsafe word bound was accepted")
    frame.L[even[0]][1][0, 0, 0, 0] += 1
    try:
        evaluator.integer_values([good], frame)
    except ValueError:
        rejected += 1
    else:
        raise AssertionError("Inconsistent signed/modular frame was accepted")
    frame.integer_letters[even[0]][1][0, 0, 0, 0] = -(2**63)
    frame.L[even[0]][1][0, 0, 0, 0] = -(2**63) % frame.p
    try:
        evaluator.integer_values([good], frame)
    except OverflowError:
        rejected += 1
    else:
        raise AssertionError("INT64_MIN absolute-value hazard was accepted")

    for name, value in pins.items():
        assert digest(HERE / name) == value, "Review source changed during execution"
    return {"passed": True, "schema": "independent-bounded-integer-trace-review-v1",
            "source_sha256": pins, "cases": cases,
            "exact_coordinate_comparisons": int(coordinate_count),
            "invalid_input_rejections": rejected,
            "integer_oracle": "Independent Python arbitrary-precision matrix and exterior products",
            "scope": "Arithmetic word evaluation and complete integer frame coordinates; no new cohomology or score claim",
            "statistics": evaluator.statistics, "wall_ns": time.monotonic_ns() - started}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="independent-integer-trace-") as work:
        result = run(work)
    arguments.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: result[key] for key in
                     ("passed", "exact_coordinate_comparisons", "invalid_input_rejections", "wall_ns")}))
