#!/usr/bin/env python3
"""Independently compare every coefficient of the complete I10 differential."""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/sp4_incoming_20261204"))
import relations as inputs


def polynomial_hash(row):
    data = [[int(coefficient), inputs.native.encoded(word)]
            for word, coefficient in sorted(row.items())]
    return sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


def determinant(matrix, prime):
    rows = [[int(value) % prime for value in row] for row in matrix]
    value = 1
    for column in range(len(rows)):
        pivot = next(i for i in range(column, len(rows)) if rows[i][column])
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            value = -value
        value = value * rows[column][column] % prime
        inverse = pow(rows[column][column], -1, prime)
        for i in range(column + 1, len(rows)):
            multiplier = rows[i][column] * inverse % prime
            rows[i] = [(a - multiplier * b) % prime for a, b in zip(rows[i], rows[column])]
    return value % prime


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (120, 130))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    started = time.process_time_ns()
    source = HERE / "i10-identities.json.gz"
    producer = HERE / "i10-differential.json"
    data = json.loads(gzip.decompress(source.read_bytes()))
    receipt = json.loads(producer.read_bytes())
    assert sha256(source.read_bytes()).hexdigest() == receipt["source_sha256"]
    assert data["source_pins"] == receipt["source_pins"] == inputs.pins()
    assert data["passed"] and data["length"] == 10 and data["rank"] == 4
    assert tuple(data["weight"]) == (0, 0, 8, 3, 3)
    assert data["formal_dimension"] - data["native_dimension"] == data["generated_relation_dimension"] == 16
    sources = [{inputs.native.decoded(word): int(coefficient) for coefficient, word in row}
               for row in data["relations"]]
    assert len(sources) == 16
    images, rows = [], []
    for index, source_row in enumerate(sources):
        native = {word: int(coefficient) for word, coefficient in inputs.native.q(source_row).items() if coefficient}
        literal = {word: int(coefficient) for word, coefficient in inputs.q_literal(source_row).items() if coefficient}
        assert native == literal, index
        assert not inputs.native.q(native)
        images.append(native)
        rows.append({"index": index, "source_terms": len(source_row), "image_terms": len(native),
                     "source_sha256": polynomial_hash(source_row), "image_sha256": polynomial_hash(native),
                     "every_native_coefficient_matches_literal": True, "full_native_nilpotence": True})
        print(json.dumps({"verified_rows": index + 1, "cpu_seconds": (time.process_time_ns() - started) / 10**9}), flush=True)
    coordinates = [inputs.native.decoded(word) for word in receipt["native_word_minor"]["coordinate_words"]]
    assert receipt["native_word_minor"]["rows"] == list(range(16)) and len(coordinates) == len(set(coordinates)) == 16
    prime = receipt["native_word_minor"]["prime"]
    assert prime == 1000003
    minor = [[image.get(word, 0) for word in coordinates] for image in images]
    value = determinant(minor, prime)
    assert value == receipt["native_word_minor"]["determinant"] == 372995
    gram = [[sum(value * right.get(word, 0) for word, value in left.items())
             for right in images] for left in images]
    assert gram == [[int(value) for value in row] for row in receipt["exact_coordinate_gram"]]
    assert sum(len(row) for row in sources) == receipt["complete_source_terms"] == 54659
    assert sum(len(row) for row in images) == receipt["complete_image_terms"] == 274429
    assert receipt["kernel_free_columns"] == receipt["exact_integer_image_dependencies"] == []
    assert receipt["exact_rational_rank"] == receipt["complete_source_dimension"] == 16
    result = {"schema": "independent-complete-Sp4-I10-differential-v1", "passed": True,
              "source_sha256": sha256(source.read_bytes()).hexdigest(),
              "producer_sha256": sha256(producer.read_bytes()).hexdigest(),
              "verifier_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "native_source_pins": inputs.pins(), "rows": rows,
              "complete_source_terms": 54659, "complete_image_terms_compared": 274429,
              "full_native_nilpotence_rows": 16, "exact_Gram_entries_compared": 256,
              "independent_minor_determinant": value, "prime": prime,
              "exact_rational_rank": 16, "bound_on_Q0_I11_rank": 116,
              "cpu_ns": time.process_time_ns() - started,
              "peak_resident_memory_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
              "scope": "Complete native I10 differential; Q0(I11) still has only a115 lower bound unless independently strengthened. No finite incoming vanishing or survival is inferred.",
              "points_claimed": 0}
    (HERE / "i10-independent.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps({k: result[k] for k in ("passed", "complete_image_terms_compared", "exact_rational_rank", "cpu_ns", "peak_resident_memory_bytes")}), flush=True)


if __name__ == "__main__":
    main()
