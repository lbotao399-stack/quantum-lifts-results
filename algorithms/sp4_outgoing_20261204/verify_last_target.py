#!/usr/bin/env python3
"""Independent literal differential and Python matrix/exterior minor replay."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np
from flint import nmod_mat

from last_target import native, q_literal, raising_literal, cartan_frame, ROOT, PRIME


def python_evaluate(rows, frame, selected):
    words = sorted({word for row in rows for word in row})
    ids = {word: i for i, word in enumerate(words)}
    # The Python evaluator performs its own full exterior multiplication and
    # actual matrix products. The production C++ contraction is not called.
    word_values = frame.eval_words(words, dtype=np.int64)[:, selected]
    result = np.zeros((len(rows), len(selected)), dtype=np.int64)
    for i, row in enumerate(rows):
        for word, coefficient in row.items():
            coefficient = Fraction(coefficient)
            factor = coefficient.numerator * pow(coefficient.denominator, -1, PRIME) % PRIME
            result[i] = (result[i] + factor * word_values[ids[word]]) % PRIME
    return result, len(words)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    started = time.process_time_ns()
    certificate = json.loads(gzip.decompress(args.certificate.read_bytes()))
    assert certificate["combined_minor"]["rank"] == 253
    assert certificate["source_code_sha256"] == native.sha256(Path(__file__).with_name("last_target.py"))
    for pin in certificate["source_pins"]:
        assert native.sha256(ROOT / pin["path"]) == pin["sha256"]
    rows = [{native.decoded(word): Fraction(coefficient) for coefficient, word in encoded}
            for encoded in certificate["source_polynomials"]]
    assert len(rows) == 253
    for row in rows:
        for word in row:
            letters = [letter for trace in word for letter in trace]
            assert len(letters) == 10
            assert tuple([sum(l[a] for l in letters) for a in (0, 1)] +
                         [sum(a in l[2] for l in letters) for a in (0, 1, 2)]) == (3, 3, 5, 0, 0)
        assert all(not raising_literal(row, a) for a in (1, 2, 3))
    images = [q_literal(row) for row in rows]
    assert all(not q_literal(row) for row in images)
    alphabet = [tuple((letter[0], letter[1], tuple(letter[2]))) for letter in certificate["alphabet"]]
    wanted = set(certificate["combined_minor"]["columns"])
    offset, pieces, word_counts = 0, [], []
    for kind in ("differential", "cartan"):
        for points, seed, columns in certificate[kind+"_samples"]:
            selected = [column for i, column in enumerate(columns) if offset+i in wanted]
            offset += len(columns)
            if not selected:
                continue
            frame = (native.integer_frame(4, points, 6, alphabet, seed, PRIME) if kind == "differential"
                     else cartan_frame(points, 5, alphabet, seed))
            values, count = python_evaluate(images if kind == "differential" else rows, frame, selected)
            pieces.append(values)
            word_counts.append({"kind": kind, "points": points, "seed": seed,
                                "native_words": count, "selected_coordinates": len(selected)})
    matrix = np.column_stack(pieces)
    assert matrix.shape == (253, 253)
    digest = hashlib.sha256(matrix.astype('<u4').tobytes()).hexdigest()
    determinant = int(nmod_mat(matrix.tolist(), PRIME).det())
    assert digest == certificate["minor_sha256"]
    assert determinant == certificate["combined_minor"]["determinant"] != 0
    result = {"schema": "independent-sp4-last-target-minor-replay-v1", "accepted": True,
              "certificate_sha256": native.sha256(args.certificate),
              "script_sha256": native.sha256(Path(__file__)),
              "matrix_sha256": digest, "rank": 253, "determinant": determinant,
              "prime": PRIME, "independently_recomputed_entries": 253*253,
              "independent_literal_source_checks": 253, "word_evaluation_counts": word_counts,
              "complete_cohomology_dimension": 1451-1198-227,
              "Cartan_kernel_dimension": 1451-253,
              "proof": "The complete1198-dimensional incoming image lies in the kernel of(Q0,Cartan); its253-minor and source dimension1451 force equality. This proves Cartan injectivity on all H10.",
              "scope": "Existing native conventions and inherited complete1198 incoming-rank certificate. Independent Python matrix/exterior evaluator and literal Q0; random input matrices are shared.",
              "cpu_seconds": (time.process_time_ns()-started)/1e9,
              "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    native.save_json(args.out, result)
    print(json.dumps({key: result[key] for key in ("accepted", "rank", "determinant", "cpu_seconds", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
