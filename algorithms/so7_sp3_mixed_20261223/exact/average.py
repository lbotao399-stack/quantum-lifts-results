"""Test the equal-pair coefficient by the full permutation average."""

from collections import defaultdict
from math import factorial
from pathlib import Path
from fractions import Fraction as F
from factors import coeff


def exchange(x, j):
    y = defaultdict(F)
    for w, h in x.items():
        a, b = w[j : j + 2]
        d = (w[: j + 1].count(b) - b) - (w[:j].count(a) - a)
        y[w] += h / d
        if abs(d) > 1:
            y[w[:j] + (b, a) + w[j + 2 :]] += h * (d - 1) / d
    return {v: k for v, k in y.items() if k}


def average(r):
    w = tuple(i for i, c in enumerate(r) for j in range(ord(c) - 64))
    m = len(w) // 2
    x = {w: F(1)}
    for i in range(1, m):
        total = defaultdict(F, x)
        # Insert the new pair successively into every earlier position.
        for j in reversed(range(i)):
            for a in (1, 0, 2, 1):
                x = exchange(x, 2 * j + a)
            for v, z in x.items():
                total[v] += z
        x = {v: k for v, k in total.items() if k}
    return x[w] / factorial(m)


def check():
    rows = set()
    for tag in ["DCCB", "FCCB", "EDCB"]:
        for l in Path("r6/" + tag + ".meta").read_text().splitlines():
            rows.add(l.split()[0])
    for r in sorted(rows):
        v = average(r)
        assert v == coeff(r)
        print("pairs", r, v)
    assert len(rows) == 19


if __name__ == "__main__":
    check()
