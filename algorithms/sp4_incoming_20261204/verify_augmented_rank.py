#!/usr/bin/env python3
"""Independently replay the complete native Q0-plus-Cartan rank certificate.

No packed production arithmetic is imported. Every full native Pfaffian source
is reconstructed from an independent crossing-sign matching expansion, then
projected with the previously independent rational-projector implementation.
The upstream native differential supplies every image coefficient. Its 384
registered integer functionals are evaluated on the whole image polynomial.

Cartan restriction uses all twelve signed diagonal entries and dictionary
Grassmann multiplication on every complete source polynomial. There is no
even-trace shortcut. The frozen verify_packed_ranks helpers supply the native
projector, feature encoding and standard-library determinant; their hashes
and the shared native representation definitions are explicitly recorded.
"""
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {max(os.sched_getaffinity(0))})

import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import random
import resource
import time

import verify_packed_ranks as base

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
P = base.P
MONOMIALS = ((), (0,), (1,), (0, 1))
REGISTERED_CODE_SHA256 = "35217e4a28e538bb121d59a454ad78969d4ed35d7569b245efda6ff1b70f3802"
REGISTRATION_COMMIT = "c4d2dbae208112912c2b5e886931a4fede699db9"


def matchings(unused):
    if not unused:
        yield ()
        return
    left = min(unused)
    rest = unused - {left}
    for right in sorted(rest):
        for remainder in matchings(rest - {right}):
            yield ((left, right),) + remainder


@lru_cache(maxsize=3)
def contractions(pattern):
    # The three complementary degree-12 graphs for ten Pfaffian endpoints.
    fixed_by_pattern = {
        0: ((1, 20), (21, 22), (3, 23), (5, 7), (9, 11), (13, 15), (17, 19)),
        1: ((1, 20), (3, 21), (5, 22), (7, 23), (9, 11), (13, 15), (17, 19)),
        2: ((1, 3), (5, 7), (9, 11), (13, 15), (17, 19), (21, 22), (20, 23)),
    }
    result = []
    for pairs in matchings(set(range(10))):
        crossings = sum(a < c < b < d or c < a < d < b
                        for i, (a, b) in enumerate(pairs) for c, d in pairs[i + 1:])
        partner = {}
        for left, right in fixed_by_pattern[pattern] + tuple((2 * a, 2 * b) for a, b in pairs):
            assert left not in partner and right not in partner
            partner[left], partner[right] = right, left
        assert set(partner) == set(range(24))
        remaining, cycles, orientation = set(range(12)), [], crossings
        while remaining:
            first = min(remaining)
            incoming, cycle = 2 * first, []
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


def pfaffian(letters, pattern):
    parity = [int(len(theta) % 2 == 0) for a, b, theta in letters]
    result = Counter()
    for coefficient, cycles, order in contractions(pattern):
        koszul = sum(parity[left] * parity[right]
                     for i, left in enumerate(order) for right in order[i + 1:] if left > right)
        word = tuple(tuple(letters[vertex] for vertex in cycle) for cycle in cycles)
        sign, canonical = base.native_input.native.canonical(word)
        if sign:
            result[canonical] += coefficient * sign * (-1) ** koszul
    return base.reduce(result)


def exterior_multiply(left, right):
    result = Counter()
    for first, a in left.items():
        for second, b in right.items():
            if any(index in second for index in first):
                continue
            inversions = sum(i > j for i in first for j in second)
            monomial = tuple(sorted(first + second))
            result[monomial] += (-1) ** inversions * a * b
    return {monomial: value % P for monomial, value in result.items() if value % P}


def exterior_controls():
    # All basis products, including the two generator orders, use the general
    # dictionary operation; this checks its graded-commutativity convention.
    for first in MONOMIALS:
        for second in MONOMIALS:
            left = exterior_multiply({first: 1}, {second: 1})
            right = exterior_multiply({second: 1}, {first: 1})
            sign = (-1) ** (len(first) * len(second))
            assert left == {monomial: sign * coefficient % P for monomial, coefficient in right.items()}
    assert exterior_multiply({(0,): 1}, {(1,): 1}) == {(0, 1): 1}
    assert exterior_multiply({(1,): 1}, {(0,): 1}) == {(0, 1): P - 1}
    return 16


class Cartan:
    def __init__(self, assignments):
        assert len(assignments) == 4
        self.values = []
        for point in assignments:
            assert len(point) == len(base.SUBSETS) == 7
            colours = []
            for colour in range(12):
                sign = 1 if colour < 6 else -1
                entries = {}
                for code, subset in enumerate(base.SUBSETS):
                    assert len(point[code]) == 6 and len(point[code][colour % 6]) == 4
                    raw = point[code][colour % 6]
                    assert all(isinstance(value, int) and 0 <= value < P for value in raw)
                    entry = {monomial: sign * value % P for monomial, value in zip(MONOMIALS, raw) if value}
                    assert all(len(monomial) % 2 == (len(subset) + 1) % 2 for monomial in entry)
                    entries[(0, 0, subset)] = entry
                colours.append(entries)
            self.values.append(colours)

    @lru_cache(maxsize=80000)
    def trace(self, trace, point):
        total = Counter()
        for signed_colour in range(12):
            product = {(): 1}
            for letter in trace:
                product = exterior_multiply(product, self.values[point][signed_colour][letter])
            for monomial, coefficient in product.items():
                total[monomial] += coefficient
        return {monomial: value % P for monomial, value in total.items() if value % P}

    @lru_cache(maxsize=120000)
    def word(self, word):
        result = []
        for point in range(4):
            product = {(): 1}
            for trace in word:
                product = exterior_multiply(product, self.trace(trace, point))
            result.append(product.get((0, 1), 0))
        return tuple(result)

    def polynomial(self, row):
        result = [0] * 4
        for word, coefficient in row.items():
            for point, value in enumerate(self.word(word)):
                result[point] += coefficient * value
        return [value % P for value in result]


def assignments_from_plan(plan):
    result = []
    for seed in plan["Cartan_point_seeds"]:
        rng = random.Random(seed)
        point = []
        for subset in base.SUBSETS:
            colours = []
            for _ in range(plan["Cartan_positive_colours"]):
                if len(subset) == 1:
                    colours.append([rng.randrange(P), 0, 0, 0])
                elif len(subset) == 2:
                    colours.append([0, rng.randrange(P), rng.randrange(P), 0])
                else:
                    colours.append([0, 0, 0, rng.randrange(P)])
            point.append(colours)
        result.append(point)
    return result


def polynomial_digest(row):
    digest = hashlib.sha256(b"complete-native-modular-polynomial-v1\0")
    for word, coefficient in sorted(row.items()):
        payload = bytearray([len(word)])
        for trace in word:
            payload.append(len(trace))
            payload.extend(base.LETTER_CODES[letter] for letter in trace)
        digest.update(len(payload).to_bytes(4, "big"))
        digest.update(payload)
        digest.update((int(coefficient) % P).to_bytes(4, "big"))
    return digest.hexdigest()


def run(source, destination, soft_cpu):
    started, wall = time.process_time_ns(), time.monotonic_ns()
    data = json.loads(source.read_text())
    plan_path = HERE / "AUGMENTED_RANK_PLAN.json"
    plan = json.loads(plan_path.read_text())
    production_path = HERE / "augmented_identity_rank.py"
    assert base.native_input.sha(production_path) == data["source_sha256"] == plan["augmented_code_sha256"] == REGISTERED_CODE_SHA256
    assert base.native_input.sha(plan_path) == data["plan_sha256"]
    assert base.native_input.sha(HERE / "packed_rank.py") == data["frozen_packed_code_sha256"] == plan["frozen_packed_code_sha256"]
    assert data["prime"] == plan["prime"] == P
    assert data["complete_goal"] and data["goal"] == plan["combined_rank_goal"] == 196
    assert data["length"] == plan["length"] == 12
    assert tuple(data["weight"]) == tuple(plan["weight_dotted_first"]) == base.native_input.WEIGHT
    assert data["original_source_pins"] == base.native_input.pins()
    assert data["feature_domain_hex"] == base.DOMAIN.hex() and data["buckets"] == 384
    assert data["cartan_rank"] == plan["Cartan_positive_colours"] == 6
    assert data["cartan_assignments"] == assignments_from_plan(plan)
    assert len(data["rows"]) == len(data["selected_recipes"]) == 196
    assert all(len(row) == 388 and all(isinstance(value, int) and 0 <= value < P for value in row)
               for row in data["rows"])
    columns = data["minor"]["columns"]
    assert len(columns) == len(set(columns)) == data["minor"]["order"] == 196
    assert all(isinstance(index, int) and 0 <= index < 388 for index in columns)
    pins = {"source_sha256": base.native_input.sha(source), "verifier_sha256": base.native_input.sha(__file__),
            "shared_independent_helpers_sha256": base.native_input.sha(base.__file__),
            "original_source_pins": base.native_input.pins(),
            "native_definition_inputs": base.native_input.native.source_inputs(),
            "plan_sha256": base.native_input.sha(plan_path)}
    if destination.exists():
        result = json.loads(destination.read_text())
        assert result["pins"] == pins
    else:
        result = {"schema": "independent-complete-native-Q0-Cartan-rank-v1", "pins": pins,
                  "registration_commit": REGISTRATION_COMMIT, "rows": [], "runs": [], "passed": False,
                  "shared_verification_helpers": "verify_packed_ranks.py rational root projector, full-image feature encoding and standard-library determinant; upstream native representation and differential definitions.",
                  "independent_pfaffian_expansion": "945 perfect matchings with crossing parity, explicit complementary half-edge graphs, Koszul permutation signs and upstream native trace canonicalization.",
                  "Cartan_evaluation": "Four supplied points; all twelve signed diagonal entries; general dictionary Grassmann multiplication; all source coefficients retained.",
                  "native_polynomial_hash_encoding": "Sorted native words; four-byte payload length; trace count and per-trace lengths/native-letter indices as bytes; four-byte coefficient modulo1000003.",
                  "rational_scope": "The registered rational projector is evaluated at a prime where every denominator is invertible. Complete modular coefficient reconstruction and a nonzero minor prove characteristic-zero lower rank; modular zeros alone are never asserted to be rational polynomial identities."}
    assert all(row["index"] == index and row["recipe"] == data["selected_recipes"][index]
               for index, row in enumerate(result["rows"]))
    controls = exterior_controls()
    cartan = Cartan(data["cartan_assignments"])
    for index in range(len(result["rows"]), len(data["rows"])):
        if time.process_time_ns() - started >= soft_cpu * 10**9:
            break
        row_started = time.process_time_ns()
        recipe = data["selected_recipes"][index]
        assert recipe["pattern"] in (0, 1, 2)
        assert len(recipe["letters"]) == 12 and all(0 <= code < 7 for code in recipe["letters"])
        letters = tuple((0, 0, base.SUBSETS[code]) for code in recipe["letters"])
        assert tuple(sum(flavour in theta for _, _, theta in letters) for flavour in range(3)) == (8, 3, 3)
        source_row = base.project(pfaffian(letters, recipe["pattern"]))
        image = base.reduce(base.native_input.native.q(source_row))
        assert len(source_row) == recipe["source_terms_mod_prime"]
        assert len(image) == recipe["image_terms_mod_prime"]
        features = [0] * 384
        for word, coefficient in image.items():
            position, sign = base.functional(word)
            features[position] += coefficient * sign
        features = [value % P for value in features]
        cartan_values = cartan.polynomial(source_row)
        assert features + cartan_values == data["rows"][index], index
        result["rows"].append({"index": index, "recipe": recipe,
                               "source_terms": len(source_row), "image_terms": len(image),
                               "full_native_source_sha256": polynomial_digest(source_row),
                               "full_native_image_sha256": polynomial_digest(image),
                               "all_384_full_image_functionals_identical": True,
                               "all_four_Cartan_functionals_identical": True,
                               "Cartan_values": cartan_values,
                               "cpu_seconds": (time.process_time_ns() - row_started) / 1e9})
        base.native_input.write_json(destination, result)
        if (index + 1) % 5 == 0 or index + 1 == len(data["rows"]):
            print(json.dumps({"stage": "independent_complete_augmented_row", "verified": index + 1,
                              "total": len(data["rows"]), "cpu_seconds": (time.process_time_ns() - started) / 1e9,
                              "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
        if (index + 1) % 20 == 0:
            base.native_input.native.differential.cache_clear()
            base.native_input.native.canonical.cache_clear()
            base.native_input.canonical_literal.cache_clear()
    result["passed"] = len(result["rows"]) == len(data["rows"])
    result["verified_rows"] = len(result["rows"])
    result["full_native_source_coordinates"] = sum(row["source_terms"] for row in result["rows"])
    result["full_native_image_coordinates"] = sum(row["image_terms"] for row in result["rows"])
    result["Grassmann_basis_product_controls"] = controls
    if result["passed"]:
        actual = base.determinant([[row[column] for column in columns] for row in data["rows"]])
        assert actual == data["minor"]["determinant"] and actual
        result["certified_rank_lower_bound"] = 196
        result["minor"] = {"prime": P, "order": 196, "determinant": actual,
                           "method": "Independent standard-library modular Gaussian elimination"}
        result["full_image_functionals_checked"] = 196 * 384
        result["Cartan_functionals_checked"] = 196 * 4
    result["runs"].append({"cpu_ns": time.process_time_ns() - started,
                          "wall_ns": time.monotonic_ns() - wall,
                          "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          "rows_at_end": len(result["rows"])})
    base.native_input.write_json(destination, result)
    print(json.dumps({"passed": result["passed"], "verified_rows": result["verified_rows"],
                      "rank_lower_bound": result.get("certified_rank_lower_bound"),
                      "peak_rss_kib": result["runs"][-1]["peak_rss_kib"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--soft-cpu", type=int, default=525)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    run(args.source, args.out, args.soft_cpu)
