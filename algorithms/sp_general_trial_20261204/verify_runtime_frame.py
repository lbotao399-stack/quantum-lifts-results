#!/usr/bin/env python3
"""Full accepted-Sp3 native-frame comparison for the generic runtime backend.

Every literal word and every coordinate in every saved native sample is
compared with the original backend at every proof prime.  Independent dense
NumPy controls and arbitrary-integer wide-accumulator controls are included.
No new gauge rank, charge sector, cohomology or prospective answer is read.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import gzip
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import subprocess
import time

import numpy as np

from native_space import native
import runtime_frame


def load(path):
    raw = Path(path).read_bytes()
    return json.loads(gzip.decompress(raw) if str(path).endswith(".gz") else raw)


def rows_from(record):
    return [{native.decoded(word): Fraction(coefficient) for coefficient, word in row}
            for row in record["formal_rows"]]


def exterior_sign(left, right, k):
    inversions = sum(1 for i in range(k) for j in range(k)
                     if (left >> i) & 1 and (right >> j) & 1 and i > j)
    return -1 if inversions % 2 else 1


def literal_integer_reference(words, frame):
    """Separate arbitrary-integer matrix/exterior calculation, no C++ helper."""
    prime, size, degree = frame.p, 2 * frame.rank if hasattr(frame, "rank") else 6, frame.degrees[0]
    # These controls are deliberately restricted to the accepted Sp3 colour
    # space. Infer the actual matrix dimension from the supplied matrices.
    size = next(iter(frame.L.values()))[1].shape[-1]
    masks = [sum(1 << i for i in subset) for subset in combinations(range(frame.k), degree)]
    output = []
    for word in words:
        values = []
        for point in range(frame.P):
            traces = []
            for trace in word:
                polynomial = {0: np.eye(size, dtype=object)}
                for letter in trace:
                    odd, arrays = frame.L[letter]
                    arrays = arrays.reshape(frame.P, -1, size, size)
                    letter_values = {(1 << i) if odd else 0: arrays[point, i].astype(object)
                                     for i in range(frame.k if odd else 1)}
                    product = {}
                    for left, a in polynomial.items():
                        for right, b in letter_values.items():
                            if left & right:
                                continue
                            mask = left | right
                            value = exterior_sign(left, right, frame.k) * (a @ b)
                            product[mask] = (product.get(mask, np.zeros((size, size), dtype=object)) + value) % prime
                    polynomial = product
                traces.append({mask: int(np.trace(value)) % prime for mask, value in polynomial.items()})
            polynomial = {0: 1}
            for trace in traces:
                product = {}
                for left, a in polynomial.items():
                    for right, b in trace.items():
                        if left & right:
                            continue
                        mask = left | right
                        product[mask] = (product.get(mask, 0) + exterior_sign(left, right, frame.k) * a * b) % prime
                polynomial = product
            values.extend(polynomial.get(mask, 0) for mask in masks)
        output.append(values)
    return np.asarray(output, dtype=np.int64)


def invalid_controls(config):
    count = 0
    for colours, prime in ((0, 1000003), (-1, 1000003), (2**31, 1000003),
                           (6, 1), (6, 2**31), (6.0, 1000003)):
        try:
            runtime_frame.RuntimeFrame(colours, prime, config)
        except (ValueError, TypeError):
            count += 1
        else:
            raise AssertionError("Invalid constructor input reached ctypes")
    backend = runtime_frame.RuntimeFrame(6, 1000003, config)
    valid = [0, 1, 0, 1000003, 0, 0, 0, 0, 0, 0, 0, 0]
    assert backend.trace_frame_evaluate(*valid) == 0
    invalid = [(0, -1), (0, 15), (1, 0), (1, 2**31), (2, -1), (2, 10),
               (3, 1000033), (3, 2**31), (4, -1), (4, 256), (8, -1),
               (8, 2**31), (9, -1), (10, 2**100), (11, 1.5)]
    for index, value in invalid:
        args = list(valid)
        args[index] = value
        try:
            backend.trace_frame_evaluate(*args)
        except (ValueError, TypeError):
            count += 1
        else:
            raise AssertionError("Invalid frame input reached ctypes")
    expected = os.environ["SP_GENERAL_FRAME_SHA256"]
    os.environ["SP_GENERAL_FRAME_SHA256"] = "0" * 64
    try:
        try:
            runtime_frame.configuration()
        except RuntimeError:
            count += 1
        else:
            raise AssertionError("Mismatched generic binary was accepted")
    finally:
        os.environ["SP_GENERAL_FRAME_SHA256"] = expected
    library_path = os.environ.pop("SP_GENERAL_FRAME_LIBRARY")
    expected = os.environ.pop("SP_GENERAL_FRAME_SHA256")
    try:
        try:
            runtime_frame.configuration()
        except RuntimeError:
            count += 1
        else:
            raise AssertionError("Strict missing dependency did not fail closed")
    finally:
        os.environ["SP_GENERAL_FRAME_LIBRARY"] = library_path
        os.environ["SP_GENERAL_FRAME_SHA256"] = expected
    return count


def verify(workdir, library, sha256, output):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    workdir, output = Path(workdir).resolve(), Path(output).resolve()
    assert not output.exists()
    receipt = load(workdir / "receipt.json")
    assert receipt["rank"] == 3 and receipt["weight"] == [3, 3, 5, 0, 0] and receipt["length"] == 9
    assert load(workdir / "verification.json")["passed"]
    for name, expected in receipt["output_sha256"].items():
        assert hashlib.sha256((workdir / name).read_bytes()).hexdigest() == expected
    spaces = [load(workdir / f"space_{length}.json.gz") for length in (8, 9, 10)]
    proof_primes = sorted({int(item["prime"]) for space in spaces for item in space["relation_proof"]["checks"]}
                          | {1000003})
    os.environ["SP_GENERAL_FRAME_LIBRARY"] = str(Path(library).resolve())
    os.environ["SP_GENERAL_FRAME_SHA256"] = sha256
    os.environ["SP_GENERAL_REQUIRE_RUNTIME_FRAME"] = "1"
    config = runtime_frame.configuration()
    rejected = invalid_controls(config)
    original_libraries = {}
    reference_binary_hashes = {}
    for prime in proof_primes:
        path = workdir / f"frame_6_{prime}.so"
        assert path.is_file(), "Only the previously compiled accepted-Sp3 reference is used"
        original_libraries[prime] = native.library(workdir, 6, prime)
        reference_binary_hashes[str(prime)] = hashlib.sha256(path.read_bytes()).hexdigest()

    # All compilation was explicit generic preparation or the earlier accepted
    # control. This comparison cannot invoke a compiler or other subprocess.
    def forbidden(*args, **kwargs):
        raise AssertionError("A task-time subprocess was attempted")
    subprocess.run = forbidden
    subprocess.check_output = forbidden

    compared, dense_checks, samples, logical_coordinates = 0, 0, 0, 0
    stream_hash = hashlib.sha256()
    per_space = []
    all_words = {}
    for space in spaces:
        rows = rows_from(space)
        all_words[space["length"]] = sorted({word for row in rows for word in row})
        record = {"length": space["length"], "formal_dimension": len(rows),
                  "native_dimension": space["dimension"], "primes": []}
        for prime in proof_primes:
            old = original_libraries[prime]
            new = runtime_frame.library(6, prime)
            count = 0
            for block in space["frame"]["blocks"]:
                if not block["dimension"]:
                    continue
                words = sorted({word for index in block["source_indices"] for word in rows[index]})
                alphabet = [(a, b, tuple(theta)) for a, b, theta in block["alphabet"]]
                for points, seed, selected in block["samples"]:
                    frame = native.integer_frame(3, points, block["degree"], alphabet, seed, prime)
                    samples += 1
                    for begin in range(0, len(words), 3072):
                        chunk = words[begin:begin + 3072]
                        expected = native.native_values(chunk, frame, old)
                        actual = native.native_values(chunk, frame, new)
                        np.testing.assert_array_equal(actual, expected)
                        compared += int(actual.size)
                        count += int(actual.size)
                        stream_hash.update(actual.tobytes(order="C"))
                        if begin == 0:
                            indices = sorted(set(np.linspace(0, len(chunk) - 1, min(8, len(chunk)), dtype=int)))
                            independent = frame.eval_words([chunk[i] for i in indices], dtype=np.int64)
                            np.testing.assert_array_equal(actual[indices], independent)
                            dense_checks += int(independent.size)
            logical_coordinates += len(rows) * space["dimension"]
            record["primes"].append({"prime": prime, "literal_word_coordinates": count})
            print(json.dumps({"length": space["length"], "prime": prime,
                              "all_literal_word_coordinates_matched": count}), flush=True)
        per_space.append(record)

    # Use existing accepted-Sp3 words, but a large exact modulus, to force the
    # __int128 path. The old int64-only reference is not used at this modulus.
    prime = 2147483647
    candidates = all_words[8]
    selected_words = candidates[:3]
    for word in candidates:
        degrees = [sum(native.is_ferm(letter) for letter in trace) for trace in word]
        if sum(value > 0 for value in degrees) >= 2 and word not in selected_words:
            selected_words.append(word)
            break
    alphabet = sorted({letter for word in selected_words for trace in word for letter in trace})
    frame = native.integer_frame(3, 1, 3, alphabet, 2026120499, prime)
    assert 3 * 6 * (prime - 1)**2 > 2**63 - 1
    expected = literal_integer_reference(selected_words, frame)
    actual = native.native_values(selected_words, frame, runtime_frame.library(6, prime))
    np.testing.assert_array_equal(actual, expected)
    result = {"passed": True, "scope": "Generic backend verification on every sample of the accepted Sp3 control only; no new physical result or performance claim.",
              "rank": 3, "weight": receipt["weight"], "lengths": [8, 9, 10],
              "proof_primes": proof_primes, "all_literal_word_coordinates_compared": compared,
              "all_logical_formal_cochain_coordinates_covered": logical_coordinates,
              "independent_dense_numpy_coordinates": dense_checks,
              "native_samples": samples, "literal_value_stream_sha256": stream_hash.hexdigest(),
              "wide_accumulator_prime": prime, "wide_accumulator_words": len(selected_words),
              "wide_arbitrary_integer_coordinates": int(actual.size),
              "invalid_inputs_rejected_before_ctypes": rejected,
              "no_task_time_subprocess_calls": True, "backend": runtime_frame.information(),
              "reference_source_sha256": native.sha256(native.RT / "trace_frame_bmn_rank_threadsafe_v1.cpp"),
              "reference_binary_hashes": reference_binary_hashes,
              "input_output_hashes": receipt["output_sha256"], "per_space": per_space,
              "validator_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "wall_ns": time.monotonic_ns() - start_wall, "process_cpu_ns": time.process_time_ns() - start_cpu}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accepted-sp3-workdir", type=Path, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.accepted_sp3_workdir, args.library, args.sha256, args.output), sort_keys=True), flush=True)
