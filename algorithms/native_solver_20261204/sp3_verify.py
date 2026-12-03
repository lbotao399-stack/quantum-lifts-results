#!/usr/bin/env python3
"""Decisive complete certificate checks with an independent literal Q0.

The Taylor splitter and signed dihedral canonicalizer below do not call the
solver's differential, the upstream Q_letter/Q_word/Q_multi, or its trace
canonicalizer. Native finite-colour arithmetic is checked on every certified
frame coordinate; the separate NumPy evaluator controls the native backend.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import lru_cache
import argparse
import gzip
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import time

import numpy as np
from flint import fmpz, nmod_mat

import sp3_native as native


def load(path):
    data = Path(path).read_bytes()
    if Path(path).suffix == ".gz":
        data = gzip.decompress(data)
    return json.loads(data)


def odd(letter):
    return int(len(letter[2]) % 2 == 0)


@lru_cache(maxsize=200000)
def canonical_literal(word):
    coefficient, traces = 1, []
    for trace in word:
        if len(trace) < 2:
            return 0, ()
        fermions = sum(odd(letter) for letter in trace)
        options = {}
        for orient, initial in ((trace, 1), (trace[::-1], (-1) ** (len(trace) + fermions * (fermions - 1) // 2))):
            for shift in range(len(trace)):
                prefix = sum(odd(letter) for letter in orient[:shift])
                sign = initial * (-1) ** (prefix * (fermions - prefix))
                rotated = orient[shift:] + orient[:shift]
                if rotated in options and options[rotated] != sign:
                    return 0, ()
                options[rotated] = sign
        chosen = min(options)
        coefficient *= options[chosen]
        traces.append(chosen)
    for i, trace in enumerate(traces):
        if sum(map(odd, trace)) % 2:
            for earlier in traces[:i]:
                if sum(map(odd, earlier)) % 2:
                    if earlier == trace:
                        return 0, ()
                    if earlier > trace:
                        coefficient = -coefficient
    return coefficient, tuple(sorted(traces))


@lru_cache(maxsize=200000)
def q_word_literal(word):
    result, preceding = Counter(), 0
    for trace_index, trace in enumerate(word):
        for position, (a, b, theta) in enumerate(trace):
            for first_a in range(a + 1):
                for first_b in range(b + 1):
                    for count in range(len(theta) + 1):
                        for first_theta in combinations(theta, count):
                            second_theta = tuple(value for value in theta if value not in first_theta)
                            left = first_a, first_b, first_theta
                            right = a - first_a, b - first_b, second_theta
                            if not sum(left[:2]) + len(left[2]) or not sum(right[:2]) + len(right[2]):
                                continue
                            inversions = sum(x > y for x in first_theta for y in second_theta)
                            exponent = preceding + len(theta) + (len(first_theta) + 1) * len(second_theta) + inversions
                            changed = word[:trace_index] + (trace[:position] + (left, right) + trace[position + 1:],) + word[trace_index + 1:]
                            sign, value = canonical_literal(changed)
                            if sign:
                                result[value] += (-1) ** exponent * sign
            preceding += odd((a, b, theta))
    return tuple((word, coefficient) for word, coefficient in result.items() if coefficient)


def q_literal(row):
    result = Counter()
    for word, coefficient in row.items():
        for value, factor in q_word_literal(word):
            result[value] += coefficient * factor
    return {word: coefficient for word, coefficient in result.items() if coefficient}


def raising_literal(row, operator):
    result = Counter()
    for word, coefficient in row.items():
        for trace_index, trace in enumerate(word):
            for position, (a, b, theta) in enumerate(trace):
                if operator == 3:
                    if not b:
                        continue
                    factor, letter = a + 1, (a + 1, b - 1, theta)
                else:
                    before, after = (1, 0) if operator == 1 else (2, 1)
                    if before not in theta or after in theta:
                        continue
                    factor, letter = 1, (a, b, tuple(sorted(after if x == before else x for x in theta)))
                changed = word[:trace_index] + (trace[:position] + (letter,) + trace[position + 1:],) + word[trace_index + 1:]
                sign, value = canonical_literal(changed)
                if sign:
                    result[value] += coefficient * sign * factor
    return {word: coefficient for word, coefficient in result.items() if coefficient}


def decode_rows(rows):
    return [{native.decoded(word): Fraction(coefficient) for coefficient, word in row} for row in rows]


def frame_value(record):
    value = dict(record)
    value["alphabet"] = [(a, b, tuple(theta)) for a, b, theta in record["alphabet"]]
    return value


def check_bounded_zero(rows, proof, rank, length, degree, frame, workdir):
    integral, denominators = native.clear_rows(rows)
    bound = max((sum(abs(value) for value in row.values()) for row in integral), default=0)
    bound *= math.factorial(degree) * (4 * rank) ** length
    assert proof["passed"]
    assert bound == proof["integer_absolute_bound"]
    assert denominators == proof.get("denominators", []) or not denominators
    modulus = 1
    for check in proof["checks"]:
        prime = check["prime"]
        assert fmpz(prime).is_prime()
        lib = native.library(workdir, 2 * rank, prime)
        values = native.evaluate(integral, degree, frame["alphabet"], frame["samples"], rank, prime, lib,
                                 controls=True)
        assert not np.any(values)
        assert values.size == check["zero_coordinates"]
        modulus *= prime
    assert modulus == proof["crt_modulus"] and modulus > 2 * bound
    return sum(check["zero_coordinates"] for check in proof["checks"])


def verify(workdir):
    start = time.monotonic_ns()
    workdir = Path(workdir)
    receipt = load(workdir / "receipt.json")
    assert receipt["passed"] and receipt["group"] == "Sp" and receipt["rank"] >= 3
    assert receipt["weight"] == [3, 3, 5, 0, 0] and receipt["all_adjacent_lengths"] == [8, 9, 10]
    for name, expected in receipt["output_sha256"].items():
        assert (workdir / name).parent == workdir
        assert hashlib.sha256((workdir / name).read_bytes()).hexdigest() == expected
    for source in receipt["source_only_inputs"]:
        path = native.ROOT / source["path"]
        assert path.resolve().is_relative_to(native.ROOT)
        assert native.sha256(path) == source["sha256"]
        assert "sp3_omega" not in str(path) and "positive_sector" not in str(path)
    data = load(workdir / "formal_complex.json.gz")
    formal = {int(key): decode_rows(rows) for key, rows in data["bases"].items()}
    incoming, outgoing = decode_rows(data["incoming"]), decode_rows(data["outgoing"])
    assert len(incoming) == len(formal[8]) and len(outgoing) == len(formal[9])
    word_checks = 0
    for length, rows in formal.items():
        for row in rows:
            for word in row:
                assert canonical_literal(word) == (1, word)
                assert sum(map(len, word)) == length
                actual = [0] * 5
                for trace in word:
                    for a, b, theta in trace:
                        assert a >= 0 and b >= 0 and a + b + len(theta) > 0
                        actual[0] += a
                        actual[1] += b
                        for value in theta:
                            actual[2 + value] += 1
                assert actual == receipt["weight"]
                word_checks += 1
            assert all(not raising_literal(row, i) for i in (1, 2, 3))
        # The stable character upper bound and full independent formal-row
        # minor certify every universal highest-weight direction.
        stable_dimension = sum(native.dimensions(tuple(receipt["weight"]), length, 5).values())
        assert stable_dimension == len(rows)
        independence, _, _ = native.formal_rank(rows, 1000003)
        assert independence["rank"] == len(rows)
    for sources, expected in ((formal[8], incoming), (formal[9], outgoing)):
        for source, image in zip(sources, expected):
            assert q_literal(source) == image
            assert not q_literal(image)
    stable = load(workdir / "stable_certificate.json")
    rin, _, _ = native.formal_rank(incoming, 1000003)
    rout, _, _ = native.formal_rank(outgoing, 1000003)
    assert rin["rank"] == stable["incoming"]["rank"]
    assert rout["rank"] == stable["outgoing"]["rank"]
    assert rin["rank"] + rout["rank"] == len(formal[9])

    frames = {int(key): frame_value(value) for key, value in load(workdir / "native_frames.json.gz").items()}
    rank = receipt["native_evaluated_rank"]
    expected_rank = 5 if receipt["mode"] == "optimized" and receipt["rank"] >= 5 else receipt["rank"]
    assert rank == expected_rank
    lib = native.library(workdir, 2 * rank, 1000003)
    native_coordinates = 0
    for length, frame in frames.items():
        dims = native.dimensions(tuple(receipt["weight"]), length, rank)
        assert dims == {frame["degree"]: frame["dimension"]}
        values = native.evaluate(formal[length], frame["degree"], frame["alphabet"], frame["samples"],
                                 rank, 1000003, lib, controls=True)
        determinant = int(nmod_mat(values[frame["minor_rows"]].tolist(), 1000003).det())
        assert determinant and determinant == frame["determinant"]
        native_coordinates += int(values.size)
    finite = load(workdir / "finite_certificate.json")
    quotient = load(workdir / "quotient.json.gz")
    representative_coefficients = [{i: Fraction(c) for i, c in row} for row in quotient["representative_coefficients"]]
    representatives = decode_rows(quotient["representatives"])
    assert representatives == [native.combine(formal[9], row) for row in representative_coefficients]
    crt_zero_coordinates = 0
    if receipt["rank"] >= 5:
        # No array with a requested-rank-dependent axis is created here.
        assert 2 * receipt["rank"] >= max(formal)
        assert all(len(formal[length]) == frames[length]["dimension"] for length in formal)
        assert finite["cohomology_dimension"] == finite["fortuitous_quotient_dimension"] == 0
        assert not representatives and not quotient["detectors"] and not quotient["source_relation_coefficients"]
        assert finite["incoming_rank"] == rin["rank"] and finite["outgoing_rank"] == rout["rank"]
        # For any finite words A,B, diag(A,0)diag(B,0)=diag(AB,0),
        # tr(diag(A,0))=tr(A), and J_N restricts to J_5 after the fixed
        # symplectic ordering. Hence all native words and Q0 commute with
        # the embedding, in every external direction. Character stability
        # plus the complete frames proves injectivity and surjectivity.
    else:
        coefficients = [{i: Fraction(c) for i, c in row} for row in quotient["source_relation_coefficients"]]
        relations = [native.combine(formal[9], row) for row in coefficients]
        proof = load(workdir / "identity_proof.json")
        free = proof["independent_free_rows"]
        assert len(free) == len(formal[9]) - frames[9]["dimension"] == len(coefficients)
        assert all(coefficients[i].get(free[j], 0) == int(i == j) for i in range(len(free)) for j in range(len(free)))
        if relations:
            crt_zero_coordinates += check_bounded_zero(relations, proof, rank, 9, frames[9]["degree"], frames[9], workdir)
        images = [q_literal(row) for row in relations]
        defects = [q_literal(row) for row in representatives]
        if representatives:
            crt_zero_coordinates += check_bounded_zero(defects, load(workdir / "representative_proof.json"),
                rank, 10, frames[10]["degree"], frames[10], workdir)
        integer_images, _ = native.clear_rows(images)
        image_rank, _, _ = native.formal_rank(integer_images, 1000003)
        assert image_rank["rank"] == finite["finite_identity_image_rank"]
        detector_words = [native.decoded(word) for word in quotient["detector_coordinate_words"]]
        detector_rows = [{detector_words[index]: Fraction(coefficient) for index, coefficient in row["coefficients"]}
                         for row in quotient["detectors"]]
        assert len(detector_rows) == len(representatives)
        for i, detector in enumerate(detector_rows):
            assert all(sum(detector.get(word, 0) * value for word, value in row.items()) == 0 for row in images)
            assert [sum(detector.get(word, 0) * value for word, value in row.items()) for row in defects] == [int(i == j) for j in range(len(representatives))]
        selected = stable["outgoing"]["rows"]
        values = native.evaluate([outgoing[i] for i in selected], frames[10]["degree"], frames[10]["alphabet"],
                                 frames[10]["samples"], rank, 1000003, lib, controls=True)
        minor = finite["outgoing_minor"]
        determinant = int(nmod_mat(values[np.ix_(minor["rows"], minor["columns"])].tolist(), 1000003).det())
        assert determinant and determinant == minor["determinant"]
        # The rank of Q0(I) has an exact-rational independent check in the
        # generator. Here every rational annihilator and primal pairing is
        # rechecked, and its integer image rank is also recomputed exactly.
        from flint import fmpz_mat
        image_matrix, _ = native.sparse_matrix(integer_images)
        exact_rank = fmpz_mat(image_matrix.toarray().tolist()).rank() if images else 0
        assert exact_rank == finite["finite_identity_image_rank"]
        incoming_rank = rin["rank"] - (len(relations) - exact_rank)
        upper = frames[9]["dimension"] - incoming_rank - len(minor["rows"])
        assert upper == len(representatives) == finite["fortuitous_quotient_dimension"]
        assert finite["incoming_rank"] == incoming_rank and finite["universal_closed_image_dimension"] == 0
    result = {"passed": True, "rank": receipt["rank"], "native_evaluated_rank": rank,
        "independent_literal_Q0_inputs": len(incoming) + len(outgoing),
        "independent_literal_nilpotence_inputs": len(incoming) + len(outgoing),
        "all_highest_weight_word_checks": word_checks,
        "complete_native_frame_coordinates": native_coordinates,
        "complete_exact_CRT_zero_coordinates": crt_zero_coordinates,
        "all_finite_identities_and_dual_pairings_checked": True,
        "symbolic_block_embedding_for_all_requested_rank_directions": receipt["rank"] >= 5,
        "quotient_dimension": finite["fortuitous_quotient_dimension"],
        "wall_ns": time.monotonic_ns() - start,
        "scope": "Independent literal Q0/canonicalization and exact pairings; complete native frame/minor and bounded-CRT replay. Character arithmetic and the native C++ matrix/exterior backend are shared, with separate dense NumPy controls."}
    native.save_json(workdir / "verification.json", result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    args = parser.parse_args()
    verify(args.workdir)
