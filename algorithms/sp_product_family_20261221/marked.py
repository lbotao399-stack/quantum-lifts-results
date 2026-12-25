"""Reduce the quadratic multiple of the SO current to three terminal tests at nine colours."""

import shared  # noqa: F401
import terminal as t
from flint import fmpq_mat
from math import prod, factorial
from fractions import Fraction as Q
from collections import Counter

# Metric and inverse in the H,E,F rows of the existing pencil.
G = t.pencil
INV = {}
for (i, j), row in G.items():
    INV[i, j] = {
        k: (Q(v, 4) if k[3 * i] and k[3 * j] else Q(v)) for k, v in row.items()
    }
area = Counter()
for k, n in t.times(INV[1, 1], INV[2, 2]).items():
    area[k] -= 4 * n
for k, n in t.times(INV[1, 2], INV[1, 2]).items():
    area[k] += 4 * n
vol2 = t.times(t.vol, t.vol)
shapes = ((2,) * 6, (6, 2, 2, 2), (4, 4, 2, 2))


def power(z, n):
    p = t.unit
    for _ in range(n):
        p = t.times(p, z)
    return p


def evaluate(first, second):
    return sum(
        n * second.get(k, 0) * prod(factorial(i) for i in k) for k, n in first.items()
    )


def factor(q):
    g = power(G[0, 0], q)
    return Q(evaluate(g, g), evaluate(g, power(INV[0, 0], q)))


def column(poly):
    # Every retained monomial already has a prescribed spectator XX.
    # Collect the terms before applying the marker differential.
    m = (4, 2, 2)
    out = Counter()
    for w, u in t.labels(m).items():
        for h, p in t.expand(tuple(i - j for i, j in zip(m, w))).items():
            if len(h) < 2:
                continue
            r = t.trmul(h, (w + (2,),))
            out[r] += evaluate(poly, t.times(u, p)) * Q(2, 16)
    return project(t.quadratic(out))


def project(out):
    return [
        sum(t.functionals(shape).get(k, 0) * n for k, n in out.items())
        for shape in shapes
    ]


def series(q):
    a, b = 1, 0
    for j in range(q, 1, -1):
        a, b = 2 * j * (2 * j + 5) * a, a + 2 * (j + 1) * (2 * j + 3) * b
    return a, b


def main():
    c1, c2 = factor(1), factor(2)
    assert (c1, c2) == (2, Q(24, 5))
    relations = [[x / c2 for x in project(t.build(2, mark))] for mark in (False, True)]
    a = column(t.times(INV[0, 0], vol2))
    b = column(t.times(power(INV[0, 0], 2), area))
    assert [x * c1 for x in a] == project(t.quadratic(t.build(1, True)))
    print("trace basis factors", c1, c2)
    for col, expected in ((a, -119070), (b, -158760)):
        m = fmpq_mat([[str(z) for z in row] for row in zip(*relations, col)])
        print(m, "determinant", m.det())
        assert m.det() == expected
    # Without changing any coefficient differential, bring each additional G_11
    # directly from the differentiated Pfaffian to the three native tests.
    for q in range(1, 10):
        x, y = series(q)
        assert x > 0 and y >= 0
        lower = [(x * u + y * v) * factor(q) for u, v in zip(a, b)]
        direct = column_at_original_markers(q)
        assert lower == direct
        print(
            "rank",
            q + 3,
            "recurrence",
            x,
            y,
            "composition by direct differentiation verified",
        )


def column_at_original_markers(q):
    F = t.times(vol2, power(G[0, 0], q))
    # G_11 applied to the marker polynomial, independently of the radial recursion.
    for _ in range(q - 1):
        out = Counter()
        for w, n in F.items():
            for m, c in G[0, 0].items():
                left = tuple(i - j for i, j in zip(w, m))
                if min(left) < 0:
                    continue
                out[left] += (
                    c * n * prod(factorial(i) // factorial(j) for i, j in zip(w, left))
                )
        F = out
    return column(F)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
