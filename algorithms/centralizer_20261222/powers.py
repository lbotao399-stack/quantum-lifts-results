"""Power tests using the two rank-three tables and all rank-ten partitions."""

import csv
import gzip
import json
import sys
from fractions import Fraction
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLDER = HERE.parent / "power_rule_20261220"
sys.path.insert(0, str(OLDER))
import review


def rank_three():
    native = HERE.parent / "so7_sp3_29_20261221/data/native.csv.gz"
    with gzip.open(native, "rt") as f:
        rows = [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]
    pure = [v for v in rows if v[1] == v[2] and v[3:6] == (0, 0, 0) and v[6] == 2 * v[1]]
    assert [(v[1], v[7], v[8], v[10]) for v in pure] == [
        (p, 1, int(p <= 3), int(p == 4)) for p in range(5)
    ]
    unit = []
    for v in rows:
        _, x, y, *f = v[:6]
        n, t = v[6], sum(f)
        if x == y and t - n + x + y == 0 and t + n + 2 * (x + y) == 6:
            if all(2 * i - t + n == 2 for i in f):
                unit.append((x, n, v[7], v[8]))
    assert sorted(unit) == [(0, 3, 0, 0), (1, 2, 1, 1)]
    print("rank-three level-six charge", sorted(unit))
    print("pure power, SO7, Sp3, incoming", [(v[1], v[7], v[8], v[10]) for v in pure])


def partitions(n, limit):
    if not n:
        yield ()
    for k in range(min(n, limit), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def choose_counts(blocks, p):
    if not blocks:
        yield (p,)
        return
    for i in range(min(p, blocks[0]) + 1):
        for j in choose_counts(blocks[1:], p - i):
            yield (j[0], i) + j[1:]


def coefficient(counts):
    # Distribute labelled traces, then fill the chosen nonzero planes.
    v = Fraction(factorial(sum(counts)))
    for i in counts:
        v /= factorial(i)
    for i in counts[1:]:
        v *= 2**i * factorial(i)
    return v


def exponent(s, p):
    # Input the single-factor results in POWERS.md. Here d >= 3.
    if p > max(s, 2 * s - 2):
        return 0
    c, d = 2 * s - p - 1, 2 * p - 2 * s - 1
    assert 1 <= c <= 7 and d >= 3
    if c <= 2:
        return 1
    if c <= 4:
        return 3
    if c == 5:
        return 4
    return 5


def fifth():
    for record in json.loads((OLDER / "tests.json").read_text())[:2]:
        c = record["c"]
        cols = [tuple(col) for col in record["columns"]]
        rows = record["minor"]["rows"]
        a = [review.series(c, 3, pair, cols) for pair in rows]
        v = review.exterior(a)
        assert v == {6: 5270, 7: -440}[c]
        print("fifth-order minor c", c, "d 3 determinant", v)


def strata():
    results = []
    total = 0
    for s in range(11):
        cases = list(partitions(10 - s, 10))
        orders = set()
        actual = 0
        for block in cases:
            total += 1
            terms = list(choose_counts(block, 12))
            assert all(i[0] > s for i in terms)  # Sp zero already.
            # Each term has its own block degrees. Take the longest-lived one.
            orders.add(max(exponent(s, i[0]) for i in terms))
            leading = [i for i in terms if i[0] == s + 2]
            assert leading == [(s + 2,) + block]
            actual = coefficient(leading[0])
            assert actual == 2 ** (10 - s) * factorial(12) // factorial(s + 2)
        assert len(orders) == 1
        results.append(orders.pop())
        print("s", s, "partitions", len(cases), "order", results[-1], "coefficient", actual)
    assert total == 139
    assert results == [0, 0, 0, 0, 1, 1, 3, 3, 4, 5, 5]
    codim = [3 * min(i for i, v in enumerate(results) if v > n) for n in range(5)]
    assert codim == [12, 18, 18, 24, 27]
    print("partitions", total, "codimensions", *codim)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rank_three()
    fifth()
    strata()
