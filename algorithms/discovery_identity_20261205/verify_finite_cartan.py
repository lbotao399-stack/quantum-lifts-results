#!/usr/bin/env python3
"""Independent native-cycle and direct-colour replay of a Cartan minor.

This checker never calls the producer's connected generator, product-space,
raising-kernel, or finite set-partition routine. It constructs actual native
trace polynomials using the pre-existing translation action and literal
canonicalizer, and extracts each minor coefficient by direct colour
assignments. The exact determinant uses standard-library Bareiss elimination.
"""
from collections import Counter
from functools import lru_cache
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time


ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in word)


def decode_poly(row):
    return {decode_word(word): int(value) for value, word in row}


def clean(row):
    return {key: value for key, value in row.items() if value}


def odd(letter):
    return (1 + len(letter[2])) % 2


@lru_cache(maxsize=131072)
def direct_colour_coefficient(word, orbit):
    """Coefficient on fixed distinct colours, before taking any orbit sum."""
    if any(len(trace) % 2 for trace in word):
        return 0
    remaining = [Counter(monomial) for monomial in orbit]
    for monomial in orbit:
        fermions = [letter for letter in monomial if odd(letter)]
        if len(fermions) != len(set(fermions)):
            raise ValueError("An orbit coordinate contains a repeated odd colour variable.")
    trace_counts = [Counter(trace) for trace in word]
    possible = [[colour for colour, target in enumerate(remaining)
                 if all(count <= target[letter] for letter, count in content.items())]
                for content in trace_counts]
    assignment = []

    def visit(index):
        if index == len(word):
            if any(any(value for value in target.values()) for target in remaining):
                return 0
            fermions = [(colour, letter) for trace, colour in zip(word, assignment)
                        for letter in trace if odd(letter)]
            if len(fermions) != len(set(fermions)):
                return 0
            inversions = sum(first > second for i, first in enumerate(fermions)
                             for second in fermions[i + 1:])
            return (-1) ** inversions
        total = 0
        content = trace_counts[index]
        for colour in possible[index]:
            target = remaining[colour]
            if any(count > target[letter] for letter, count in content.items()):
                continue
            target.subtract(content)
            assignment.append(colour)
            total += visit(index + 1)
            assignment.pop()
            target.update(content)
        return total

    # The two literal diagonal entries of each native symplectic trace
    # contribute1+(-1)^Y=2 for the surviving even lengths.
    return 2 ** len(word) * visit(0)


def determinant_bareiss(values):
    matrix = [list(row) for row in values]
    size = len(matrix)
    if not size:
        return 1
    previous, sign = 1, 1
    for column in range(size - 1):
        pivot_row = next((row for row in range(column, size) if matrix[row][column]), None)
        if pivot_row is None:
            return 0
        if pivot_row != column:
            matrix[column], matrix[pivot_row] = matrix[pivot_row], matrix[column]
            sign = -sign
        pivot = matrix[column][column]
        for row in range(column + 1, size):
            for target in range(column + 1, size):
                numerator = matrix[row][target] * pivot - matrix[row][column] * matrix[column][target]
                if numerator % previous:
                    raise ArithmeticError("Nonexact Bareiss division.")
                matrix[row][target] = numerator // previous
            matrix[row][column] = 0
        previous = pivot
    return sign * matrix[-1][-1]


def run(certificate, registration):
    certificate, registration = Path(certificate), Path(registration)
    packet = json.loads(certificate.read_text())
    control = json.loads(registration.read_text())
    if packet["registration_sha256"] != digest(registration) or packet["passed"] is not True:
        raise ValueError("Wrong or nonpassing production certificate.")
    for entry in packet["source_files"]:
        if digest(ROOT / entry["path"]) != entry["sha256"]:
            raise ValueError(("Changed production source", entry["path"]))
    cap = control["resources"]
    resource.setrlimit(resource.RLIMIT_CPU, (cap["CPU_seconds"], cap["CPU_seconds"] + 1))
    resource.setrlimit(resource.RLIMIT_AS, (cap["address_space_bytes"], cap["address_space_bytes"]))
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
    sys.path.insert(0, str(ROOT / "algorithms/sp4_discovery_20261204"))
    from sp3_verify import canonical_literal, q_literal, raising_literal
    from translation_controls import translation_raw
    from universal_cartan import cartan

    def translated(row, direction):
        result = Counter()
        for word, coefficient in row.items():
            preceding = 0
            for index, trace in enumerate(word):
                for replacement, factor in translation_raw(trace, direction).items():
                    new_word = word[:index] + (replacement,) + word[index + 1:]
                    sign, key = canonical_literal(new_word)
                    if sign:
                        result[key] += coefficient * factor * sign * (-1) ** (preceding if direction >= 2 else 0)
                preceding += sum(odd(letter) for letter in trace)
        return clean(result)

    def product_polynomials(left, right):
        result = Counter()
        for first, a in left.items():
            for second, b in right.items():
                sign, key = canonical_literal(first + second)
                if sign:
                    result[key] += a * b * sign
        return clean(result)

    generators = {}
    for entry in packet["used_connected_generators"]:
        base = decode_word([entry["recipe"]["base_letters"]])
        sign, key = canonical_literal(base)
        row = {key: sign} if sign else {}
        for direction in entry["recipe"]["translations"]:
            row = translated(row, direction)
        if q_literal(row):
            raise ArithmeticError(("Native connected cycle is not closed", entry["index"]))
        if cartan(row) != decode_poly(entry["universal_Cartan"]):
            raise ArithmeticError(("Connected Cartan disagreement", entry["index"]))
        generators[entry["index"]] = row

    @lru_cache(None)
    def product_cycle(index):
        row = {(): 1}
        for generator in packet["product_recipes"][index]:
            row = product_polynomials(row, generators[generator])
        return row

    coordinates = [decode_word(word) for word in packet["finite_minor"]["coordinates"]]
    minor, controls = [], []
    for row_index in packet["finite_minor"]["rows"]:
        row = Counter()
        for coefficient, index in packet["highest_combinations"][row_index]:
            for word, value in product_cycle(index).items():
                row[word] += coefficient * value
        row = clean(row)
        if q_literal(row):
            raise ArithmeticError(("Native highest class is not closed", row_index))
        if cartan(row) != decode_poly(packet["highest_universal_Cartan"][row_index]):
            raise ArithmeticError(("Highest class Cartan disagreement", row_index))
        if any(cartan(raising_literal(row, axis)) for axis in (1, 2, 3)):
            raise ArithmeticError(("Class raising residual has nonzero stable Cartan restriction", row_index))
        values = [sum(coefficient * direct_colour_coefficient(word, orbit)
                      for word, coefficient in row.items()) for orbit in coordinates]
        minor.append(values)
        controls.append({"row": row_index, "native_terms": len(row),
                         "native_polynomial_sha256": hashlib.sha256(repr(sorted(row.items())).encode()).hexdigest(),
                         "exact_Q0_zero": True, "all_class_raising_Cartan_residuals_zero": True})
    if minor != packet["finite_minor"]["matrix"]:
        raise ArithmeticError("A direct-colour minor entry disagrees.")
    determinant = determinant_bareiss(minor)
    if determinant != int(packet["finite_minor"]["determinant_integer"]) or not determinant % packet["prime"]:
        raise ArithmeticError("Independent exact determinant disagrees or vanishes.")
    files = {Path(__file__).resolve(), HERE / "universal_cartan.py", registration.resolve()}
    for module in tuple(sys.modules.values()):
        source = getattr(module, "__file__", None)
        if source:
            path = Path(source).resolve()
            if path.is_relative_to(ROOT) and path.suffix == ".py":
                files.add(path)
    return {"passed": True, "certificate_sha256": digest(certificate),
            "registration_sha256": digest(registration), "rank": packet["rank"],
            "weight": packet["weight"], "length": packet["length"],
            "connected_native_cycles_checked": len(generators),
            "highest_native_cycles_checked": len(controls), "native_cycle_controls": controls,
            "direct_colour_minor_entries": len(minor) ** 2,
            "minor_order": len(minor), "determinant_integer": str(determinant),
            "determinant_mod_prime": determinant % packet["prime"],
            "resources": {"wall_ns": time.monotonic_ns() - wall,
                          "CPU_ns": time.process_time_ns() - cpu,
                          "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024},
            "source_files": [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in sorted(files)],
            "scope": "Independent finite Cartan lower bound from complete literal native cycles and class-highest-weight checks. Combining with a separately certified full finite cohomology upper bound is still required for Cartan faithfulness.",
            "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, required=True)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.certificate, args.registration)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "minor_order": result["minor_order"],
                      "native_cycles": result["highest_native_cycles_checked"], "resources": result["resources"]}))
