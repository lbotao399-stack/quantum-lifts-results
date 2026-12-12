"""Independent acceptance replay of the registered Schur product packet.

The upstream reviewer reconstructs native contractions and source columns.
This file adds separate polynomial, Hilbert-series, and full-matrix checks.
No production solver or ambient-state projection is imported or executed.
"""

import hashlib
import itertools
import json
import os
import resource
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
PACKET = HERE.parent / "schur_products_20261212"
ROOT = HERE.parent.parent
INPUTS = (
    "README.md", "REGISTRATION.md", "review.py", "review.json",
    "sectors.json", "products.json", "associativity.json", "receipt.json",
)


def add(left, right, scale=1):
    result = Counter(left)
    for powers, coefficient in right.items():
        result[powers] += scale * coefficient
    return {powers: coefficient for powers, coefficient in result.items() if coefficient}


def multiply(left, right):
    result = Counter()
    for powers1, coefficient1 in left.items():
        for powers2, coefficient2 in right.items():
            result[tuple(a + b for a, b in zip(powers1, powers2))] += coefficient1 * coefficient2
    return {powers: coefficient for powers, coefficient in result.items() if coefficient}


def power(polynomial, exponent):
    result = {(0, 0, 0): 1}
    for _ in range(exponent):
        result = multiply(result, polynomial)
    return result


def sign(permutation):
    return (-1) ** sum(permutation[i] > permutation[j]
                       for i in range(len(permutation))
                       for j in range(i + 1, len(permutation)))


def diagonal_identity():
    # The fourth eigenvalue is minus the sum of the first three. This
    # is exact arithmetic in the polynomial ring over the integers.
    eigenvalues = [{tuple(int(i == j) for j in range(3)): 1} for i in range(3)]
    eigenvalues.append({tuple(int(i == j) for j in range(3)): -1 for i in range(3)})
    matrix = [[add(power(eigenvalues[column], row + 1),
                   power(eigenvalues[3], row + 1), -1)
               for column in range(3)] for row in range(3)]
    determinant = {}
    for permutation in itertools.permutations(range(3)):
        term = {(0, 0, 0): sign(permutation)}
        for row, column in enumerate(permutation):
            term = multiply(term, matrix[row][column])
        determinant = add(determinant, term)
    vandermonde = {(0, 0, 0): 1}
    for i, j in itertools.combinations(range(4), 2):
        vandermonde = multiply(vandermonde, add(eigenvalues[i], eigenvalues[j], -1))
    if determinant != {powers: -coefficient for powers, coefficient in vandermonde.items()}:
        raise ValueError("The exact diagonal determinant identity failed")
    return {"vandermonde_sign": -1,
            "determinant_integer_terms": [[list(powers), coefficient]
                                           for powers, coefficient in sorted(determinant.items())]}


def hilbert_and_tables():
    # Expand the three polynomial factors and the three exterior factors.
    counts = Counter()
    words = {}
    for scalar2 in range(4):
        for scalar3 in range(3):
            for scalar4 in range(2):
                for bits in itertools.product(range(2), repeat=3):
                    a = sum(bits)
                    n = 2 * scalar2 + 3 * scalar3 + 4 * scalar4 + sum((i + 1) * b for i, b in enumerate(bits))
                    if n <= 6:
                        word = "2" * scalar2 + "3" * scalar3 + "4" * scalar4
                        word += "".join(letter for letter, bit in zip("ABC", bits) if bit)
                        words[word] = (a, n)
                        counts[a, n] += 1
    sectors = json.loads((PACKET / "sectors.json").read_text())
    for row in sectors:
        key = (row["a"], row["n"])
        expected = sorted(word for word, charge in words.items() if charge == key)
        if row["labels"] != expected:
            raise ValueError("The independently expanded Hilbert table differs")
    result = {"survivor_dimensions": [[counts[a, n] for n in range(7)] for a in range(4)]}
    for name, arity in (("products", 2), ("associativity", 3)):
        all_inputs = [entry for entry in itertools.product(sorted(words), repeat=arity)
                      if sum(words[word][0] for word in entry) <= 3
                      and sum(words[word][1] for word in entry) <= 6]
        expected = {}
        for entry in all_inputs:
            letters = "".join(entry)
            odd = [letter for letter in letters if letter in "ABC"]
            if len(odd) != len(set(odd)):
                expected[entry] = (0, "")
            else:
                coefficient = (-1) ** sum(odd[i] > odd[j] for i in range(len(odd)) for j in range(i + 1, len(odd)))
                expected[entry] = (coefficient, "".join(sorted(letters)))
        rows = json.loads((PACKET / (name + ".json")).read_text())
        actual = {tuple(row[:arity]): tuple(row[arity:]) for row in rows}
        if len(rows) != len(expected) or actual != expected:
            raise ValueError("The independently enumerated ordered table differs: " + name)
        result[name] = {"all": len(expected), "nonzero": sum(bool(row[0]) for row in expected.values())}
    row = next(row for row in sectors if (row["a"], row["n"]) == (2, 5))
    if row["labels"] != ["2AB", "BC"]:
        raise ValueError("Unexpected complete two-state physical basis")
    matrix = [[Fraction(value) for value in line] for line in row["gram"]]
    determinant = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    column = [Fraction(-12600), Fraction(9450)]
    coefficients = [(matrix[1][1] * column[0] - matrix[0][1] * column[1]) / determinant,
                    (-matrix[1][0] * column[0] + matrix[0][0] * column[1]) / determinant]
    if determinant != 127008000 or coefficients != [0, 1]:
        raise ValueError("The full mixed physical pairing check failed")
    result["physical_two_state_gram"] = [[str(value) for value in line] for line in matrix]
    result["physical_two_state_determinant"] = str(determinant)
    result["BC_product_coefficients"] = [str(value) for value in coefficients]
    return result


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled in the upstream reviewer")
    base = json.loads((PACKET / "receipt.json").read_text())
    for name, expected in base["sha256"].items():
        if hashlib.sha256((PACKET / name).read_bytes()).hexdigest() != expected:
            raise ValueError("The registered replay pin differs: " + name)
    start = time.monotonic_ns()
    used_before = resource.getrusage(resource.RUSAGE_CHILDREN)
    run = subprocess.run([sys.executable, "-B", str(PACKET / "review.py")],
                         cwd=ROOT, check=True, capture_output=True,
                         env=dict(os.environ, PYTHONOPTIMIZE="", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    used_after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if run.stdout != (PACKET / "review.json").read_bytes():
        raise ValueError("Fresh native review does not match the committed scientific output")
    (HERE / "native-review.json").write_bytes(run.stdout)
    result = {"native_reviewer_exit": run.returncode,
              "native_reviewer_elapsed_ns": time.monotonic_ns() - start,
              "native_reviewer_cpu_seconds": used_after.ru_utime + used_after.ru_stime - used_before.ru_utime - used_before.ru_stime,
              "native_reviewer_maxrss_linux_kib": used_after.ru_maxrss,
              "native_reviewer_stdout_sha256": hashlib.sha256(run.stdout).hexdigest(),
              "reviewed_packet_commit": "ee4585bc41bc4fd8e2e06567b2e6139b019ab47a",
              "registration_commit": "ca24e177ba511dc069f24ebbb59e200e9e6b4dca",
              "input_sha256": {name: hashlib.sha256((PACKET / name).read_bytes()).hexdigest() for name in INPUTS},
              "reviewer_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "separate_exact_checks": {**diagonal_identity(), **hilbert_and_tables()},
              "ancillary_positive_loss_prediction": "failed and retained",
              "scientific_acceptance": "L-F05 accepted for the registered complete SU4 Schur window only"}
    (HERE / "review.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
