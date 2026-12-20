"""Independent route, inverse, isolation and normalization checks."""

import ast
import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "g2_d2_20261219"
P = 251


def get(f, digest):
    assert hashlib.sha256(f.read_bytes()).hexdigest() == digest
    return f.read_text()


def tree_bounds():
    for n in (1, 2, 3):
        routes = set()
        for r, t in product(range(1, n + 2), repeat=2):
            if r + t > n + 2 or (n - r - t) % 2:
                continue
            s = 1 + r - t
            if (s > 0 and t == 1) or (s < 0 and r == 1):
                continue
            routes.add((r, t, s))
        assert (
            routes
            == {1: {(1, 2, 0)}, 2: {(2, 2, 1)}, 3: {(1, 2, 0), (2, 3, 0), (3, 2, 2)}}[n]
        )
        print(
            "physical power", n, "inputs outputs and dot-pair increment", sorted(routes)
        )


def content(t):
    return sum(j - i for i, row in enumerate(t) for j in range(row))


def interlace(parent, t):
    return all(a >= b >= c for a, b, c in zip(t, parent + (0,), t[1:] + (0,)))


def off_diagrams():
    a = (5, 5, 5)
    table = {}
    for row in product(range(3), repeat=4):
        if sum(row) != 2:
            continue
        t = tuple(i + j for i, j in zip(a + (0,), row))
        if not interlace(a, t):
            continue
        v = 6 + content(t) - content(a) - content((2,))
        table[tuple(i for i in t if i)] = v
        if v:
            assert v * (23 - v) == 112
    assert table == {(5, 5, 5, 2): 0, (6, 5, 5, 1): 7, (7, 5, 5): 16}
    print("reverse and forward composition", table)


def recombination():
    receipt = get(
        SRC / "receipt.txt",
        "3dee60ec55f8f3782bb6cede473d334acafe0177a074e8eaafd33351d3c42090",
    )
    for line in receipt.splitlines():
        if line.startswith("independent tests on direct"):
            y = ast.literal_eval(line[line.index("[[") :])
        elif line.startswith("target pairing"):
            a, c = line.removeprefix("target pairing ").split(" coordinates ")
            product_rows, coordinates = map(ast.literal_eval, (a, c))
        elif line.startswith("action [["):
            a, c = line.removeprefix("action ").split(
                " characteristic (constant first) "
            )
            action, polynomial = map(ast.literal_eval, (a, c))
    X = fmpz_mat(action)
    assert [int(v) % P for v in X.charpoly().coeffs()] == polynomial
    assert X.det() % P == 53
    congruence = fmpz_mat(
        [
            [action[j // 4][i // 4] if i % 4 == j % 4 else 0 for j in range(24)]
            for i in range(24)
        ]
    )
    assert congruence.det() % P == pow(53, 4, P)
    print(
        "residual action constant",
        int(X.det() % P),
        "24 by 24 separating minor",
        int(congruence.det() % P),
    )
    assert all((u + v) % P == w for u, v, w in y)
    assert (-672 * pow(5, -1, P) * 29) % P == y[0][0]
    U = fmpz_mat(product_rows)
    assert U.det() % P
    values = list(U * fmpz_mat(4, 1, coordinates))
    assert [i % P for i in values] == [w for u, v, w in y]
    assert 44798 - 21437 - 23360 == 1 and 39069 - 23360 - 15709 == 0
    assert 239390 - 147710 - 91680 == 0 and 296789 - 147710 == 149060 + 19
    assert 262452 - 167213 - 95235 == 4 and 347938 - 180719 - 167213 == 6
    print("product minor", int(U.det() % P), "four direct iterated total values", y)
    calibration = json.loads(
        get(
            HERE.parent / "so7_recombination_20261204" / "calibration_receipt.json",
            "2f6eec344293f03f4fc76bbd021186da98f792e92396032a34a5b8ed18e49a88",
        )
    )
    assert calibration["target_rows"][1] == [[1, [[[0, 1, []], [1, 0, []]]]]]
    assert calibration["native_first_quantum"][1] == ["-10"] * 3
    assert calibration["physical_first_quantum_multiplier"] == "-i*g_YM**2/(32*pi**2)"
    # Strip pi and the appropriate explicit factors of i from the linear
    # and quadratic coefficients, then restore i^2 in the cubic.
    cubic = -(Fraction(1, 32) ** 2) / Fraction(1, 4)
    assert cubic == -Fraction(1, 256) and 2 * cubic**2 == Fraction(1, 32768)
    print("cubic times pi^3", cubic, "energy factor times pi^6", 2 * cubic**2)
    for s in (0, 1, 2):
        d = 18 - s
        print(
            "dot counts",
            s,
            s,
            "source and image data",
            [
                (d - m, Fraction(36 - m, 2), Fraction(12 - m, 2), Fraction(m, 2))
                for m in (5, 4)
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    tree_bounds()
    off_diagrams()
    recombination()
