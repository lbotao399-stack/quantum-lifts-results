#!/usr/bin/env python3
"""Replay complete Q0 columns in exact highest-weight coordinates.

This verifier never calls native.q, native.combine, native.formal_rank, or
the production coordinate extractor. It uses the separately implemented
Taylor splitter and signed symplectic canonicalizer in sp3_verify. Every
coefficient of the full differentiated polynomial is reconstructed, not
only the private coordinates used to obtain the candidate coefficients.

The result certifies the coordinate compression and literal differential,
not finite-colour rank, classical cohomology, or Cartan injectivity.
"""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
if hasattr(os, "sched_getaffinity"):
    permitted = sorted(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {permitted[-1]})

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from math import lcm
from pathlib import Path
import pickle
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_verify as independent

WEIGHT = (2, 2, 6, 1, 1)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_packet(path):
    # Only task-generated local checkpoints, authenticated in the receipt,
    # are accepted. This is not a loader for external untrusted pickle data.
    with gzip.open(path, "rb") as stream:
        return pickle.load(stream)


def save(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def row_digest(rows):
    result = hashlib.sha256()
    for row in rows:
        encoded = [[int(i), str(Fraction(value))] for i, value in sorted(row.items())]
        result.update(json.dumps(encoded, separators=(",", ":")).encode())
        result.update(b"\n")
    return result.hexdigest()


def reconstruct(image, target, private):
    coordinates = {}
    for word, value in image.items():
        if word in private:
            index, divisor = private[word]
            coordinates[index] = Fraction(value, divisor)
    denominator = lcm(*(value.denominator for value in coordinates.values()))
    residual = {word: int(value) * denominator for word, value in image.items()}
    for index, coefficient in coordinates.items():
        multiplier = coefficient.numerator * (denominator // coefficient.denominator)
        for word, value in target[index].items():
            updated = residual.get(word, 0) - multiplier * int(value)
            if updated:
                residual[word] = updated
            else:
                residual.pop(word, None)
    if residual:
        raise AssertionError("private-coordinate reconstruction leaves a full polynomial residual")
    return coordinates


def check_weight(rows, length):
    checked = set()
    for row in rows:
        assert row
        for word in row:
            if word in checked:
                continue
            letters = [letter for trace in word for letter in trace]
            assert len(letters) == length
            assert tuple([sum(letter[a] for letter in letters) for a in (0, 1)] +
                         [sum(a in letter[2] for letter in letters) for a in (0, 1, 2)]) == WEIGHT
            assert all(a + b + len(theta) > 0 for a, b, theta in letters)
            checked.add(word)
    return len(checked)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--chunk-size", type=int, default=500)
    parser.add_argument("--max-new-chunks", type=int)
    parser.add_argument("--production", type=Path)
    args = parser.parse_args()
    assert args.chunk_size > 0
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    started = time.process_time_ns()
    source_path = args.work / "highest-Y10.pkl.gz"
    target_path = args.work / "highest-Y11.pkl.gz"
    pins = {"source_sha256": digest(source_path), "target_sha256": digest(target_path),
            "checker_sha256": digest(__file__),
            "independent_differential_sha256": digest(ROOT / "algorithms/native_solver_20261204/sp3_verify.py")}
    source, target = read_packet(source_path)["rows"], read_packet(target_path)["rows"]
    assert len(source) == 25890 and len(target) == 13191
    occurrences = Counter(word for row in target for word in row)
    private = {}
    private_coefficients = []
    for index, row in enumerate(target):
        candidates = [word for word in row if occurrences[word] == 1]
        assert candidates
        # Deliberately select by reverse lexical order, independently of the
        # production extractor's smallest-absolute-coefficient convention.
        word = max(candidates)
        divisor = int(row[word])
        assert divisor
        private[word] = index, divisor
        private_coefficients.append(divisor)
    assert len(private) == len(target)
    del occurrences
    word_counts = {"10": check_weight(source, 10), "11": check_weight(target, 11)}
    record = {"schema": "independent-sp4-first-target-coordinate-replay-v1", "pins": pins,
              "complete": False, "source_rows": len(source), "target_rows": len(target),
              "native_word_counts": word_counts, "chunk_size": args.chunk_size, "chunks": [],
              "private_coordinate_rank": len(target),
              "private_coordinate_proof": "Each target row has an actual nonzero native-word coordinate absent from every other row.",
              "finite_colour_rank_claim": False, "Cartan_injectivity_claim": False,
              "scope": "Complete literal Q0 image and exact full polynomial reconstruction; no dense raw-word matrix."}
    if args.output.exists():
        previous = json.loads(args.output.read_text())
        assert previous["pins"] == pins
        assert previous["chunk_size"] == args.chunk_size
        record["chunks"] = previous["chunks"]
        assert all(chunk["begin"] == i * args.chunk_size and
                   chunk["end"] == min((i + 1) * args.chunk_size, len(source))
                   for i, chunk in enumerate(record["chunks"]))
    production_path = args.production or args.work / "exact-incoming-coordinates.pkl.gz"
    production = read_packet(production_path) if production_path.exists() else None
    if production:
        assert len(production["coordinates"]) <= len(source)
    produced_chunks = 0
    start_index = record["chunks"][-1]["end"] if record["chunks"] else 0
    for begin in range(start_index, len(source), args.chunk_size):
        if args.max_new_chunks is not None and produced_chunks >= args.max_new_chunks:
            break
        end = min(begin + args.chunk_size, len(source))
        chunk_cpu = time.process_time_ns()
        coordinates, coefficient_count, maximum_image_terms = [], 0, 0
        for index in range(begin, end):
            row = source[index]
            image = independent.q_literal(row)
            assert not independent.q_literal(image)
            assert all(not independent.raising_literal(row, operator) for operator in (1, 2, 3))
            coordinate = reconstruct(image, target, private)
            if production is not None and index < len(production["coordinates"]):
                assert coordinate == production["coordinates"][index]
            coordinates.append(coordinate)
            coefficient_count += len(image)
            maximum_image_terms = max(maximum_image_terms, len(image))
        chunk = {"begin": begin, "end": end, "independent_differential_columns": end - begin,
                 "all_three_raising_equations": True, "literal_nilpotence_columns": end - begin,
                 "full_image_nonzero_coefficients": coefficient_count,
                 "largest_image_support": maximum_image_terms,
                 "coordinate_sha256": row_digest(coordinates),
                 "cpu_seconds": (time.process_time_ns() - chunk_cpu) / 1e9}
        record["chunks"].append(chunk)
        record["verified_rows"] = end
        record["cpu_seconds_current_process"] = (time.process_time_ns() - started) / 1e9
        record["max_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        save(args.output, record)
        print(json.dumps({"verified_rows": end, "chunk_cpu_seconds": chunk["cpu_seconds"],
                          "max_rss_kib": record["max_rss_kib"]}), flush=True)
        # Caches accelerate local repeated words, while this bound prevents
        # a complete calculation from retaining every transient permutation.
        independent.q_word_literal.cache_clear()
        independent.canonical_literal.cache_clear()
        produced_chunks += 1
    record["all_source_rows_verified"] = record.get("verified_rows", start_index) == len(source)
    if production_path.exists() and record["all_source_rows_verified"]:
        production = read_packet(production_path)
        assert len(production["coordinates"]) == len(source)
        for chunk in record["chunks"]:
            assert row_digest(production["coordinates"][chunk["begin"]:chunk["end"]]) == chunk["coordinate_sha256"]
        record["production_sha256"] = digest(production_path)
        record["all_production_coordinates_match"] = True
    else:
        record["all_production_coordinates_match"] = False
    record["complete"] = record["all_source_rows_verified"] and record["all_production_coordinates_match"]
    record["cpu_seconds_current_process"] = (time.process_time_ns() - started) / 1e9
    record["max_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    save(args.output, record)
    print(json.dumps({key: record[key] for key in ("complete", "all_source_rows_verified",
                                                   "all_production_coordinates_match", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
