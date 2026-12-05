#!/usr/bin/env python3
"""Exact native one-loop obstruction to uncorrected odd transport.

The archived Sp trace-dual contraction is compared with a separately built
matrix basis and its literal trace dual. No cohomology or lift rank is inferred.
"""
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/sp4_discovery_20261204"))
import super_transport as transport
sys.path.insert(0, str(HERE / "native_inputs"))
from q1d_sp_exact import Q1d_multi
from q1_sp import pair_rule


def add(*terms):
    out = Counter()
    for coefficient, matrix in terms:
        for position, value in matrix.items():
            out[position] += coefficient * value
    return {position: value for position, value in out.items() if value}


def multiply(left, right):
    out = Counter()
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            if j == k:
                out[i, l] += a * b
    return {position: value for position, value in out.items() if value}


def trace(matrix):
    return sum(value for (i, j), value in matrix.items() if i == j)


def commutator(left, right):
    return add((1, multiply(left, right)), (-1, multiply(right, left)))


def basis_and_dual(rank):
    """Literal [[A,B],[C,-A^t]] basis; B and C are symmetric."""
    rows = []
    for i in range(rank):
        for j in range(rank):
            rows.append(({(i, j): 1, (rank + j, rank + i): -1},
                         {(j, i): Fraction(1, 2),
                          (rank + i, rank + j): Fraction(-1, 2)}))
    for i in range(rank):
        for j in range(i, rank):
            upper = {(i, rank + j): 1, (j, rank + i): 1}
            lower = {(rank + j, i): 1, (rank + i, j): 1}
            divisor = 1 if i == j else 2
            rows.extend(((upper, {p: Fraction(v, divisor) for p, v in lower.items()}),
                         (lower, {p: Fraction(v, divisor) for p, v in upper.items()})))
    assert len(rows) == rank * (2 * rank + 1)
    for i, (left, _) in enumerate(rows):
        for j, (_, right) in enumerate(rows):
            assert trace(multiply(left, right)) == int(i == j)
    return rows


def quantum(row, rank):
    out = Counter()
    for word, coefficient in row.items():
        for changed, factor in Q1d_multi(word, 2 * rank, "Sp").items():
            sign, canonical = transport.canonical_literal(changed)
            if sign:
                out[canonical] += coefficient * factor * sign
    return {word: coefficient for word, coefficient in out.items() if coefficient}


def export(row):
    return [[transport.native.encoded(word), str(value)] for word, value in sorted(row.items())]


def main():
    manifest = json.loads((HERE / "native_inputs/MANIFEST.json").read_text())
    for record in manifest["files"]:
        local = HERE / "native_inputs" / Path(record["path"]).name
        assert hashlib.sha256(local.read_bytes()).hexdigest() == record["sha256"]
    input_word = (((0, 0, (0,)), (0, 0, (1, 2))),)
    image_word = (((0, 1, ()), (1, 0, ())),)
    residual_word = (((0, 0, (0,)), (0, 1, ())),)
    assert pair_rule((0,), (1, 2)) == (
        (-1, (1, 0, ()), (0, 1, ())),
        (1, (0, 1, ()), (1, 0, ())))
    assert not transport.apply({input_word: 1}, 0, 0)
    assert not transport.anticommutator(input_word[0], 0, 0)
    records = []
    for rank in (3, 4, 5, 6):
        basis = basis_and_dual(rank)
        diagonal = {(0, 0): 1, (rank, rank): -1}
        colour = sum(trace(multiply(commutator(left, diagonal),
                                    commutator(right, diagonal)))
                     for left, right in basis)
        assert trace(multiply(diagonal, diagonal)) == 2
        assert colour == -4 * (rank + 1)
        image = quantum({input_word: 1}, rank)
        residual = transport.apply(image, 0, 0)
        assert image == {image_word: -4 * (rank + 1)}
        assert residual == {residual_word: 4 * (rank + 1)}
        # Two pair-rule orientations give the same Grassmann-ordered trace.
        assert 2 * colour / 2 == image[image_word]
        records.append({"rank": rank, "fundamental_size": 2 * rank,
                        "adjoint_basis_size": len(basis),
                        "literal_trace_duality_checks": len(basis) ** 2,
                        "matrix_colour_trace": str(colour),
                        "quantum_image": export(image),
                        "odd_anticommutator": export(residual),
                        "nonzero_diagonal_Grassmann_evaluation": str(8 * (rank + 1))})
    pins = {}
    paths = [Path(__file__), ROOT / "algorithms/sp4_discovery_20261204/super_transport.py",
             ROOT / "algorithms/native_solver_20261204/sp3_verify.py"]
    paths += [HERE / "native_inputs" / Path(x["path"]).name for x in manifest["files"]]
    for path in paths:
        pins[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    result = {"schema": "symplectic-odd-transport-quantum-obstruction-v1",
              "passed": True, "field": "Q", "records": records,
              "input": export({input_word: 1}), "source_sha256": pins,
              "scope": "Uncorrected classical odd transport is not a literal Q1 chain map. No class lift is asserted or excluded.",
              "points_claimed": 0}
    (HERE / "transport-control.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"passed": True, "ranks": [r["rank"] for r in records],
                      "residual_coefficients": [4 * (r["rank"] + 1) for r in records]}))


if __name__ == "__main__":
    main()
