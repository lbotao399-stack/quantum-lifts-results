"""Independent integer check of both reciprocal determinants and the leading minor."""

from fractions import Fraction
from math import comb, factorial, prod
from pathlib import Path
import argparse
import hashlib
import json

from upper import result

HERE = Path(__file__).resolve().parent
TESTS = [(35, 18), (40, 21), (47, 24)]


def binomial(n, j):
    return comb(n, j) if 0 <= j <= n else 0


def bareiss(A):
    B = [line.copy() for line in A]
    unit, sign = 1, 1
    if not B:
        return 1
    for k in range(len(B) - 1):
        j = next(i for i in range(k, len(B)) if B[i][k])
        if k != j:
            sign = -sign
            B[k], B[j] = B[j], B[k]
        for i in range(k + 1, len(B)):
            for h in range(k + 1, len(B)):
                q, r = divmod(B[k][k] * B[i][h] - B[i][k] * B[k][h], unit)
                assert not r
                B[i][h] = q
        unit = B[k][k]
    return sign * B[-1][-1]


def ordinary(c, d):
    a = (c + 1) // 2
    matrix = []
    for r in range(a, 2 * a):
        poly = [1]
        for v in [1] * (c + d - 1 - r) + [2] * (2 * r - c):
            poly = [j + v * i for i, j in zip([0] + poly, poly + [0])]
        poly.extend([0] * max(0, r + 1 - len(poly)))
        matrix.append([poly[r - 2 * k] if r >= 2 * k else 0 for k in range(a)])
    return matrix


def pair(a, d):
    det = {}
    for c in (2 * a, 2 * a - 1):
        A = ordinary(c, d)
        delta = bareiss(A)
        assert delta
        det[c] = delta
        if c % 2 != d % 2:
            assert delta % 2 == 1
        B = [
            [
                sum(binomial(d + h - 1, d + 2 * k - 1) for h in {r, c - r})
                for k in range(a)
            ]
            for r in range(a, 2 * a)
        ]
        assert bareiss(B) == delta
        for j, row in enumerate(A):
            for k, v in enumerate(row):
                assert v == sum(
                    comb(2 * (a + j) - c, j - h) * B[h][k] for h in range(j + 1)
                )
        b = d + a - 1
        E = [
            [binomial(b - i, d + 2 * k - 1 - 2 * i) for k in range(a)] for i in range(a)
        ]
        O = [
            [
                2 * binomial(b - i - 1, d + 2 * k - 1 - 2 * i)
                + binomial(b - i - 1, d + 2 * k - 2 - 2 * i)
                for k in range(a)
            ]
            for i in range(a)
        ]
        assert bareiss(O if c % 2 else E) == delta
        for i in range(a):
            for k in range(a):
                assert (b - i) * O[i][k] == (d + 2 * a - 1 - 2 * k) * E[i][k]
        last = bareiss([row[1:] for row in A[:-1]])
        assert last == (1 if a <= 2 else bareiss(ordinary(c - 4, d + 2)))
        assert last != 0
        p = c + d + 2
        N = p + c + 2
        if N >= 9:
            item = result(N, p)
            assert item["matrix"] == A and int(item["determinant"]) == delta
            weights = list(map(Fraction, item["native_relation_weights"]))
            for k in range(a):
                total = 0
                for i, w in enumerate(weights):
                    r, m = a + i, p - a - i - 3
                    factor = prod(factorial(j) for j in range(r, r + 3)) // 2
                    total += w * A[i][k] * Fraction(2**m * factor, factorial(m))
                assert total == int(k == 0)
            assert Fraction(item["combination"][-1]) * delta == (-1) ** (a - 1) * last
    assert det[2 * a - 1] * prod(range(d, d + a)) == det[2 * a] * prod(
        range(d + 1, d + 2 * a, 2)
    )


def check(record):
    for name in ["check_all_powers.py", "upper.py", "ALL_POWERS.md", "RESOLVENT.md"]:
        print(hashlib.sha256((HERE / name).read_bytes()).hexdigest(), name)
    for a in range(1, 13):
        for d in range(1, 25):
            pair(a, d)
    print("576 matrices, both parities, c and d from 1 through 24")
    rows = []
    for N, p in TESTS:
        data = result(N, p)
        data.pop("coefficient_for_unit_leading_row")
        data["scope"] = "Upper bound only. No earlier-image exclusion."
        rows.append(data)
        print(N, p, data["order_bound"], data["determinant"])
    path = HERE / "power_bounds.json"
    raw = (json.dumps(rows, indent=2, sort_keys=True) + "\n").encode()
    if record:
        path.write_bytes(raw)
    assert raw == path.read_bytes()
    print(hashlib.sha256(raw).hexdigest(), path.name)
    print("ALL POWER BOUNDS PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    check(parser.parse_args().record)
