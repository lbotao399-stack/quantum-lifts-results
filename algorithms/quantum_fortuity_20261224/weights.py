"""Finite flavour gauging from magnetic weights and an independent signed Jacobi-Trudi expansion."""

from collections import Counter
import csv
from functools import cache
import gzip
from itertools import permutations
import json
from math import comb, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
DATA = ALG / "so9_sp4_marked_20261221/data"


def table(name):
    path = DATA / name
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        yield from csv.DictReader(f)


def shape(name):
    return tuple(ord(c) - 64 for c in name)


@cache
def trace(t, sign):
    # Rows use the transposed convention. Dotted letters are exterior slots.
    n = sum(t)
    cap = 33 - 2 * n
    if cap < 0 or sum(t[3:]) > cap:
        return {}
    # Coefficient of x^k in (1-sign*x)^(-2)(1-x)^(-1).
    v = [sum((j + 1) * sign**j for j in range(k + 1)) for k in range(n + 1)]
    rows = {0: [1] + [0] * cap}
    for i, length in enumerate(t):
        out = {}
        for mask, a in rows.items():
            for j in range(len(t)):
                k = length - i + j
                if (mask >> j) & 1 or k < 0 or k > n:
                    continue
                c = (-1) ** (mask >> (j + 1)).bit_count()
                w = out.setdefault(mask | (1 << j), [0] * (cap + 1))
                for dots in range(min(k, cap, 2) + 1):
                    z = c * comb(2, dots) * v[k - dots]
                    if z:
                        for r in range(cap + 1 - dots):
                            w[r + dots] += z * a[r]
        rows = out
    return {2 * n + i: x for i, x in enumerate(rows[(1 << len(t)) - 1]) if x}


def even(t):
    a, b = trace(t, 1), trace(t, -1)
    out = {}
    for j in set(a) | set(b):
        q, r = a.get(j, 0), b.get(j, 0)
        assert q >= abs(r) and (q + r) % 2 == 0
        if q + r:
            out[j] = (q + r) // 2
    return out


def raw():
    rows = Counter()
    positions = Counter()
    for row in table("physical.csv.gz"):
        j, e, x, y, z, L, r, *a = map(int, row.values())
        assert j == e + L and e == x + y + z + 2 * L and (x - y) % 2 == 0
        inputs, n, so, sp, d, b, k, p, f = a
        assert so + d == sp + b == k == n - f == inputs - p
        positions[0] += 1
        if (x - y) % 4 == 0:
            positions[1] += 1
            for i, t in enumerate(a):
                rows[j, i] += t
    assert positions == {0: 79579, 1: 40019}
    print("positions", positions[0], "even", positions[1])
    return rows


def reconstruct():
    # Independent of the weight-expansion scripts. The symplectic complex
    # loses no states in this window. Compute orthogonal ranks separately.
    out = Counter()
    for g, folder, key in [
        ("C", "sp4_33_20261221", "sp4"),
        ("B", "so9_window_20261221", "so9"),
    ]:
        with gzip.open(ALG / folder / "data" / (key + ".json.gz")) as f:
            for row in json.load(f):
                t = tuple(row["t"])
                for j, h in even(t).items():
                    if g == "C":
                        out[j, 0] += h * sum(row["stable"])
                        out[j, 1] += h * sum(row["H"])
                        out[j, 3] += h * sum(row["stable_image"])
                    else:
                        out[j, 2] += h * sum(row["stable_image"])
                        out[j, 9] += h * sum(row["H"])
    with (ALG / "so9_sp4_33_20261221/data/first.csv").open() as f:
        for row in csv.DictReader(f):
            s, t, y, excess, k, n = row.values()
            assert even(shape(s)) == even(shape(t))
            for j, h in even(shape(t)).items():
                out[j, 2] -= h * int(k)
                out[j, 9] -= 2 * h * int(k)
    for row in table("gains.csv"):
        s, t = map(shape, [row["source"], row["target"]])
        for sign in (-1, 1):
            assert trace(s, sign) == trace(t, sign)
        so = row["group"] == "SO9"
        assert int(row["valuation"]) == 1 + so
        if so:
            print(
                row["source"],
                "identity",
                trace(s, 1),
                "involution",
                trace(s, -1),
                "even",
                even(s),
            )
        for j, h in even(t).items():
            out[j, 4 if so else 5] += h
    for j in range(34):
        assert out[j, 9] == out[j, 1]
        assert out[j, 2] + out[j, 4] == out[j, 3] + out[j, 5]
        out[j, 6] = out[j, 2] + out[j, 4]
        out[j, 7] = out[j, 0] - out[j, 6]
        out[j, 8] = out[j, 1] - out[j, 6]
    return out


def scalar():
    # Ordinary scalar coordinates on signed planes. Each trace uses both signs.
    a = []
    for x, z in [((1, 0), (0, 1)), ((1, 0), (1, 0)), ((1, 1), (1, -1))]:
        a.append(
            [
                2 * sum(i * i * j * j for i, j in zip(x, z)),
                4 * sum(i * i for i in x) * sum(j * j for j in z),
                4 * sum(i * j for i, j in zip(x, z)) ** 2,
            ]
        )
    det = sum(
        (-1) ** sum(i > j for pos, i in enumerate(p) for j in p[pos + 1 :])
        * prod(row[k] for row, k in zip(a, p))
        for p in permutations(range(3))
    )
    assert det
    print("scalar evaluations", a, "determinant", det)


def main():
    a, b = raw(), reconstruct()
    print(
        "j input survivors SO9_leading Sp4_leading SO9_double Sp4_simple Laurent relations quotient"
    )
    for j in range(34):
        assert all(a[j, i] == b[j, i] for i in range(9)), j
        if j >= 28:
            print(j, *[a[j, i] for i in range(9)])
    totals = [sum(a[j, i] for j in range(34)) for i in range(9)]
    assert totals == [
        63672542,
        59424010,
        59423513,
        59420141,
        13,
        3385,
        59423526,
        4249016,
        484,
    ]
    print("total", *totals)
    scalar()


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
