#!/usr/bin/env python3
"""Independent replay of the finite Sp4 terminal-identity image certificate.

The Pfaffian is expanded here from perfect matchings and crossing parity,
without importing pfaffian.relation or its contraction inventory. The raw
trace expansion uses the upstream native canonicalizer. The rational compact
projector independently checks the production integer recurrence. Finally
the upstream native Taylor differential checks the production literal one.
The selected small determinant uses standard-library modular elimination.

The standard invariant-theory statement and native representation conventions
are disclosed shared mathematical inputs; their dimensions are not inferred
from a sampled evaluation matrix.
"""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {max(os.sched_getaffinity(0))})

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
import sp3_verify as literal
sys.path.insert(0, str(ROOT / "algorithms/primitive_search_continuation_20261204"))
import general_highest_projector as rational

WEIGHT = (2, 2, 6, 1, 1)
PRIME = 1000003


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def matchings(unused):
    if not unused:
        yield ()
        return
    left = min(unused)
    rest = unused - {left}
    for right in sorted(rest):
        for remainder in matchings(rest - {right}):
            yield ((left, right),) + remainder


def contraction_inventory():
    # At degree 11, the single complementary open path through the extra
    # vertex is 0--10--1. Four other fixed paths are 2--3,4--5,6--7,8--9.
    # The ten free endpoints are the even half-edges 0,2,...,18.
    fixed = ((1, 20), (3, 21), (5, 7), (9, 11), (13, 15), (17, 19))
    result = []
    for pairs in matchings(set(range(10))):
        crossings = sum(a < c < b < d or c < a < d < b
                        for index, (a, b) in enumerate(pairs) for c, d in pairs[index + 1:])
        partner = {}
        for left, right in fixed + tuple((2 * a, 2 * b) for a, b in pairs):
            assert left not in partner and right not in partner
            partner[left], partner[right] = right, left
        assert set(partner) == set(range(22))
        remaining = set(range(11))
        cycles = []
        orientation = crossings
        while remaining:
            first = min(remaining)
            incoming = 2 * first
            cycle = []
            while True:
                vertex = incoming // 2
                assert vertex in remaining
                remaining.remove(vertex)
                cycle.append(vertex)
                outgoing = incoming ^ 1
                following = partner[outgoing]
                orientation += int(outgoing > following)
                incoming = following
                if incoming == 2 * first:
                    break
            cycles.append(tuple(cycle))
        order = tuple(vertex for cycle in cycles for vertex in cycle)
        result.append(((-1) ** orientation, tuple(cycles), order))
    assert len(result) == 945
    return tuple(result)


CONTRACTIONS = contraction_inventory()


def pfaffian_row(letters):
    assert len(letters) == 11
    parity = [int(len(theta) % 2 == 0) for a, b, theta in letters]
    result = Counter()
    for coefficient, cycles, order in CONTRACTIONS:
        koszul = sum(parity[left] * parity[right]
                     for i, left in enumerate(order) for right in order[i + 1:] if left > right)
        word = tuple(tuple(letters[vertex] for vertex in cycle) for cycle in cycles)
        sign, canonical = native.canonical(word)
        if sign:
            result[canonical] += coefficient * sign * (-1) ** koszul
    return {word: coefficient for word, coefficient in result.items() if coefficient}


def row_digest(row):
    return hashlib.sha256(json.dumps(native.export_rows([row])[0], separators=(",", ":")).encode()).hexdigest()


def determinant(matrix):
    rows = [[int(value) % PRIME for value in row] for row in matrix]
    answer = 1
    for column in range(len(rows)):
        pivot = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        assert pivot is not None
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            answer = -answer
        diagonal = rows[column][column]
        answer = answer * diagonal % PRIME
        inverse = pow(diagonal, -1, PRIME)
        for i in range(column + 1, len(rows)):
            factor = rows[i][column] * inverse % PRIME
            if factor:
                for j in range(column + 1, len(rows)):
                    rows[i][j] = (rows[i][j] - factor * rows[column][j]) % PRIME
            rows[i][column] = 0
    return answer % PRIME


def check_weight(row, length):
    for word in row:
        letters = [letter for trace in word for letter in trace]
        assert len(letters) == length
        assert tuple([sum(letter[a] for letter in letters) for a in (0, 1)] +
                     [sum(a in letter[2] for letter in letters) for a in (0, 1, 2)]) == WEIGHT
        assert all(a + b + len(theta) > 0 for a, b, theta in letters)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--soft-cpu", type=int, default=480)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    started = time.process_time_ns()
    checkpoint = args.work / "first-target-identity-images.pkl.gz"
    with gzip.open(checkpoint, "rb") as stream:
        data = pickle.load(stream)
    assert tuple(data["weight"]) == WEIGHT
    assert (data["rank"], data["source_length"], data["target_length"]) == (4, 11, 12)
    assert data["terminal_identity_dimension"] == 63
    assert len(data["sources"]) == len(data["images"]) == len(data["recipes"])
    for path, claimed in data["pins"].items():
        assert digest(ROOT / path) == claimed
    pins = {"checker": digest(__file__), "native": digest(native.__file__),
            "literal": digest(literal.__file__), "rational_projector": digest(rational.__file__)}
    result = {"schema": "independent-sp4-first-identity-images-v1", "pins": pins,
              "production_pins": data["pins"], "rows": [], "runs": [], "complete": False,
              "shared_inputs": "Native representation conventions and the rational compact-projector mathematical formula. Pfaffian enumeration, raw trace canonicalization, projector arithmetic, differential, and determinant arithmetic are separate implementations."}
    if args.output.exists():
        result = json.loads(args.output.read_text())
        assert result["pins"] == pins and result["production_pins"] == data["pins"]
        for index, row in enumerate(result["rows"]):
            assert row["source_sha256"] == row_digest(data["sources"][index])
            assert row["image_sha256"] == row_digest(data["images"][index])
            assert row["recipe"] == data["recipes"][index]
    for index in range(len(result["rows"]), len(data["sources"])):
        if time.process_time_ns() - started >= args.soft_cpu * 10**9:
            break
        before = time.process_time_ns()
        recipe = data["recipes"][index]
        assert recipe["pattern"] == 0
        letters = tuple((a, b, tuple(theta)) for a, b, theta in recipe["letters"])
        assert sum(a + b + len(theta) for a, b, theta in letters) == 12
        raw = pfaffian_row(letters)
        source = rational.highest(raw, WEIGHT)
        assert source == data["sources"][index], ("source", index)
        check_weight(source, 11)
        assert all(not literal.raising_literal(source, operator) for operator in (1, 2, 3))
        image = native.q(source)
        assert image == data["images"][index], ("image", index)
        check_weight(image, 12)
        assert all(a + b + len(theta) == 1 for word in image for trace in word for a, b, theta in trace)
        assert not native.q(image)
        result["rows"].append({"index": index, "recipe": recipe,
                               "source_sha256": row_digest(source), "image_sha256": row_digest(image),
                               "raw_pfaffian_terms": len(raw), "source_terms": len(source), "image_terms": len(image),
                               "all_coefficients_match": True,
                               "cpu_seconds": (time.process_time_ns() - before) / 1e9})
        save(args.output, result)
        print(json.dumps({"verified_rows": index + 1, "available_rows": len(data["sources"]),
                          "source_terms": len(source), "image_terms": len(image),
                          "cpu_seconds": (time.process_time_ns() - started) / 1e9}), flush=True)
        native.canonical.cache_clear()
        native.differential.cache_clear()
        literal.canonical_literal.cache_clear()
        literal.q_word_literal.cache_clear()
    final_path = args.work / "first-target-identity-images.json.gz"
    if final_path.exists() and len(result["rows"]) == len(data["sources"]):
        final = json.loads(gzip.decompress(final_path.read_bytes()))
        assert final["pins"] == data["pins"]
        assert final["sources"] == native.export_rows(data["sources"])
        assert final["images"] == native.export_rows(data["images"])
        assert final["recipes"] == data["recipes"]
        columns = [native.decoded(word) for word in final["native_coordinate_words"]]
        assert len(columns) == len(set(columns)) == len(result["rows"])
        minor = [[row.get(word, 0) for word in columns] for row in data["images"]]
        actual = determinant(minor)
        assert actual == final["determinant"] and actual
        result["independent_determinant"] = {"prime": PRIME, "order": len(columns), "determinant": actual,
                                             "method": "standard-library modular elimination"}
        result["portable_certificate_sha256"] = digest(final_path)
        result["checkpoint_sha256"] = digest(checkpoint)
        result["terminal_identity_dimension"] = 63
        result["terminal_identity_saturated"] = final["terminal_identity_saturated"] and len(columns) == 63
        result["complete"] = bool(result["terminal_identity_saturated"])
    result["verified_rows"] = len(result["rows"])
    result["full_source_coordinates"] = sum(row["source_terms"] for row in result["rows"])
    result["full_image_coordinates"] = sum(row["image_terms"] for row in result["rows"])
    result["runs"].append({"cpu_seconds": (time.process_time_ns() - started) / 1e9,
                           "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                           "rows_at_end": len(result["rows"])})
    save(args.output, result)
    print(json.dumps({"complete": result["complete"], "verified_rows": result["verified_rows"],
                      "max_rss_kib": result["runs"][-1]["max_rss_kib"]}), flush=True)


if __name__ == "__main__":
    main()
