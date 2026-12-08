#!/usr/bin/env python3
"""Complete combined differential/Cartan rank for the Sp4 d2 residual target."""
from __future__ import annotations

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
import pickle
import resource
import sys
import time

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import q_literal, raising_literal

WEIGHT = (3, 3, 5, 0, 0)
PRIME = 1000003


def save(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_bytes(gzip.compress(pickle.dumps(value, protocol=5), mtime=0))
    temporary.replace(path)


def cartan_frame(points, degree, alphabet, seed):
    frame = native.Frame(4, points, degree + 1, [degree], alphabet,
                         seed=seed, p=PRIME, group="Sp")
    rng = np.random.default_rng(seed)
    for letter in sorted(frame.L):
        odd, template = frame.L[letter]
        values = np.zeros(template.shape, dtype=np.int64)
        for matrix in values.reshape(-1, 8, 8):
            diagonal = rng.integers(-3, 4, size=4, dtype=np.int64)
            matrix[np.arange(4), np.arange(4)] = diagonal
            matrix[np.arange(4, 8), np.arange(4, 8)] = -diagonal
        frame.L[letter] = odd, values % PRIME
    return frame


def evaluate_custom(rows, degree, alphabet, samples, lib):
    words = sorted({w for row in rows for w in row})
    ids = {w: i for i, w in enumerate(words)}
    entries, indices, starts = [], [], [0]
    for row in rows:
        for word, coefficient in row.items():
            value = Fraction(coefficient)
            entries.append(value.numerator * pow(value.denominator, -1, PRIME) % PRIME)
            indices.append(ids[word])
        starts.append(len(entries))
    assert max(np.diff(starts), default=0) * (PRIME - 1)**2 < 2**63
    coefficients = csr_matrix((np.asarray(entries, np.int64), indices, starts),
                              shape=(len(rows), len(words)))
    output = []
    for points, seed, keep in samples:
        frame = cartan_frame(points, degree, alphabet, seed)
        values = native.native_values(words, frame, lib)
        table = coefficients @ values[:, keep] % PRIME
        # Separate Python exterior/matrix evaluator, not the C++ word kernel.
        checks = sorted(set(np.linspace(0, len(words)-1, min(12, len(words)), dtype=int)))
        np.testing.assert_array_equal(values[checks], frame.eval_words([words[i] for i in checks], dtype=np.int64))
        output.append(table)
    return np.column_stack(output)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    args.work.mkdir(parents=True, exist_ok=True)
    started = time.process_time_ns()
    code = native.sha256(Path(__file__))
    pins = native.source_inputs()
    pins.append({"path": str(Path(__file__).relative_to(ROOT)), "sha256": code})
    native.save_json(args.work / "registration.json", {
        "schema": "known-sp4-residual-target-investigation-v1", "weight": WEIGHT,
        "rank": 4, "length": 10, "finite_dimension": 1451,
        "inherited_complete_incoming_rank": 1198,
        "required_combined_rank": 253, "prime": PRIME,
        "claim": "No resource or discovery gate. Prove Cartan injectivity only if combined rank reaches253.",
        "source_pins": pins})
    checkpoint = args.work / "highest.pkl.gz"
    if checkpoint.exists():
        packet = pickle.loads(gzip.decompress(checkpoint.read_bytes()))
        assert packet["code"] == code
        rows, totals = packet["rows"], packet["totals"]
    else:
        by_degree, totals = native.highest_weights(WEIGHT, 10)
        assert set(by_degree) == {5}
        rows = by_degree[5]
        save(checkpoint, {"code": code, "rows": rows, "totals": totals})
    print(json.dumps({"stage": "highest", "rows": len(rows), "cpu_seconds": (time.process_time_ns()-started)/1e9}), flush=True)
    assert native.dimensions(WEIGHT, 10, 4) == {5: 1451}
    assert native.dimensions(WEIGHT, 11, 4) == {6: 227}
    images = [native.q(row) for row in rows]
    assert all(not native.q(row) for row in images)
    for row, image in zip(rows, images):
        assert q_literal(row) == image
        assert all(not raising_literal(row, axis) for axis in (1, 2, 3))
    print(json.dumps({"stage": "all_literal_Q0_and_raising", "passed": True}), flush=True)
    alphabet = sorted({letter for row in rows+images for word in row for trace in word for letter in trace})
    lib = native.library(args.work, 8, PRIME)
    # 238 native target coordinates and192 Cartan coordinates, fixed here.
    differential_samples = [[min(8, 34-i), 2026120431 + 6151*i,
                             list(range(min(8, 34-i)*7))] for i in range(0, 34, 8)]
    cartan_samples = [[8, 2026120497 + 6151*i, list(range(48))] for i in range(4)]
    differential = native.evaluate(images, 6, alphabet, differential_samples, 4, PRIME, lib, controls=True)
    print(json.dumps({"stage": "native_differential_frame", "shape": list(differential.shape)}), flush=True)
    cartan = evaluate_custom(rows, 5, alphabet, cartan_samples, lib)
    combined = np.column_stack([differential, cartan])
    minor = native.rank_minor(combined, PRIME)
    dminor = native.rank_minor(differential, PRIME)
    cminor = native.rank_minor(cartan, PRIME)
    assert minor["rank"] <= 253
    selected = combined[np.ix_(minor["rows"], minor["columns"])]
    certificate = {"schema": "complete-sp4-last-residual-cartan-injectivity-v1",
        "source_code_sha256": code, "weight": WEIGHT, "rank": 4, "length": 10,
        "source_character_dimension": 1451, "incoming_rank": 1198,
        "target_character_dimension": 227, "formal_highest_rows": len(rows),
        "differential_rank_lower_bound": dminor["rank"], "cartan_rank_lower_bound": cminor["rank"],
        "combined_minor": minor, "cartan_injectivity_proved": minor["rank"] == 253,
        "minor_sha256": hashlib.sha256(selected.astype('<u4').tobytes()).hexdigest(),
        "differential_samples": differential_samples, "cartan_samples": cartan_samples,
        "alphabet": native.encoded((tuple(alphabet),))[0],
        "source_polynomials": [[[str(c), native.encoded(w)] for w, c in sorted(rows[i].items())]
                               for i in minor["rows"]],
        "exact_differential_and_raising_checks": len(rows),
        "cpu_seconds": (time.process_time_ns()-started)/1e9,
        "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "source_pins": pins}
    native.save_json(args.work / "certificate.json.gz", certificate)
    print(json.dumps({key: certificate[key] for key in ["formal_highest_rows", "differential_rank_lower_bound",
          "cartan_rank_lower_bound", "cartan_injectivity_proved", "cpu_seconds", "max_rss_kib"]}), flush=True)


if __name__ == "__main__":
    main()
