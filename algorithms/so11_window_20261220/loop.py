"""Two by two endpoint matrices multiplied through one skew contraction."""

import local as l
from itertools import product
from fractions import Fraction as F
from collections import Counter


def entries(j):
    if j:
        return {(i, k): (i + k, 1) for i, k in product(range(2), repeat=2)}
    return {(0, 1): (0, 1), (1, 0): (0, -1)}


def tensor(i, j, k):
    A, B, C = map(entries, [i, j, k])
    return {(x, y): l.cg(i, j, k, q) for (x, y), (q, w) in C.items()}


def factor(i, j):
    z = {}
    for x, y in product(range(2), repeat=2):
        row = Counter()
        for u in range(2):
            a = entries(i).get((x, u))
            b = entries(j).get((1 - u, y))
            if a and b:
                row[a[0], b[0]] += a[1] * b[1] * l.pm(u)
        z[x, y] = row
    out = {}
    for t in [1, 0]:
        if t not in l.tri(i, j):
            continue
        r = tensor(i, j, t)
        cell = (0, 0) if t else (0, 1)
        k = next(iter(r[cell]))
        val = F(z[cell][k], r[cell][k])
        out[t] = val
        for cell, w in r.items():
            for a, b in w.items():
                z[cell][a] -= b * entries(t)[cell][1] * val
    assert not any(p for a in z.values() for p in a.values())
    return out


def basis(k, a, b):
    for g, _, w in l.terms(k, 2 * a, 2 * b):
        assert l.spin(g)
        yield g, w
    for g, _, w in l.terms(k, 2 * a, 2 * b + 1):
        if not l.spin(g):
            yield g, w


def generate():
    print(2)
    for i, j in product(range(2), repeat=2):
        for k, v in factor(i, j).items():
            print(i, j, k, l.mod(v))
    print(-1)
    for k in range(1, 8):
        for a, b in product(range(2), repeat=2):
            for g, f in basis(k, a, b):
                print(k, a, b, l.idx(*g), l.mod(f))
    print(-1)


if __name__ == "__main__":
    import sys

    l.P = int(sys.argv[1])
    generate()
