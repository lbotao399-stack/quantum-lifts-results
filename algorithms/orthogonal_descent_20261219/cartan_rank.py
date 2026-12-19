"""Independent ordered lower bound from Schur coefficients of plane products."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import factorial, prod
from poles import types, solve


@cache
def partitions(n, ceiling=None):
    if n == 0:
        return ((),)
    return tuple(
        (k,) + p
        for k in range(min(ceiling or n, n), 0, -1)
        for p in partitions(n - k, k)
    )


def z(p):
    return prod(i**v * factorial(v) for i, v in Counter(p).items())


def addparts(s, t):
    return tuple(sorted(s + t, reverse=True))


def mult(a, b):
    c = Counter()
    for s, x in a.items():
        for t, y in b.items():
            c[addparts(s, t)] += x * y
    return c


@cache
def repeated(n, k):
    c = Counter()
    for outer in partitions(k):
        res = {(): F(1, z(outer))}
        for v in outer:
            res = mult(
                res, {tuple(v * i for i in p): F(1, z(p)) for p in partitions(n)}
            )
        c.update(res)
    return c


@cache
def power(ell):
    d = {(): F(1)}
    for l, k in Counter(ell).items():
        d = mult(d, repeated(l, k))
    return d


@cache
def char(outer, inner, cycles):
    # beta set remove rim hook
    if not cycles:
        return int(outer == inner)
    n = len(outer)
    bs = tuple(v + n - i - 1 for i, v in enumerate(outer))
    a = cycles[0]
    val = 0
    for i, t in enumerate(bs):
        if t < a or t - a in bs:
            continue
        u = sorted(bs[:i] + bs[i + 1 :] + (t - a,), reverse=True)
        p = tuple(c - n + j + 1 for j, c in enumerate(u) if c - n + j + 1)
        if len(p) < len(inner) or any(x < y for x, y in zip(p, inner)):
            continue
        val += (-1) ** (u.index(t - a) - i) * char(p, inner, cycles[1:])
    return val


def lr(ell, s, m, b):
    if s % 2:
        return 0
    K = (3 * (s + 2) + 2 * b - sum(ell)) // 2
    total = 0
    for P in partitions(K):
        if len(P) > 3 or (P and P[0] > (s + 2) // 2) or (len(P) < 3 and m > b):
            continue
        shape = (s + 2,) * 3 + (2,) * m
        inner = tuple(2 * x for x in P) + (2,) * (m - b)
        x = sum(c * char(shape, inner, p) for p, c in power(ell).items())
        total += x
    assert int(total) == total and total >= 0
    return int(total)


def bounds(r, m, e):
    shapes = set(
        (tuple(sorted(n + g for n, g in t)), sum(g for n, g in t) // 2)
        for t in types(e, m)
    )
    rows = {str((ell, b)): lr(ell, r, m, b) for ell, b in sorted(shapes)}
    cols, rank, upper = solve(r, m, e)
    lower = sum(rows.values()) if r % 2 == 0 else 0
    assert upper >= lower
    return dict(
        defect=e,
        contracts=cols,
        poles=rank,
        upper=upper,
        ordered_lower=lower,
        ordered_components=rows if not r % 2 else {},
    )


def report(N, p, r):
    m = p - r - 3
    d = [bounds(r, m, e) for e in range(2 * r + p + 3 - N)]
    return dict(
        N=N,
        p=p,
        r=r,
        defects=d,
        upper=sum(x["upper"] for x in d),
        lower=sum(x["ordered_lower"] for x in d),
    )


if __name__ == "__main__":
    for r in (4, 5, 6):
        a = report(19, 10, r)
        print(r, a["upper"], a["lower"])
