"""Exact cycle index, shifted Weyl character recursion and Taylor strips."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, prod
from math import factorial as fac


@cache
def partitions(n, top=None):
    if n == 0:
        return ((),)
    return tuple(
        (k,) + s for k in range(min(n, top or n), 0, -1) for s in partitions(n - k, k)
    )


@cache
def subsets(c):
    d = Counter(c)
    return [
        (
            tuple(i for i, t in zip(d, m) for _ in range(t)),
            (-1) ** (len(c) - sum(m)) * prod(comb(d[i], t) for i, t in zip(d, m)),
        )
        for m in product(*(range(v + 1) for v in d.values()))
    ]


@cache
def z(c):
    return prod(k**v * fac(v) for k, v in Counter(c).items())


@cache
def roots(g):
    assert g == "G2"
    A = ((2, -1), (-3, 2))
    R = set(A)
    more = set(A)
    while more:
        x = more.pop()
        for i, a in enumerate(A):
            y = tuple(u - x[i] * v for u, v in zip(x, a))
            if y not in R:
                R.add(y)
                more.add(y)
    return A, tuple(R)


@cache
def moves(g, wt, k):
    A, R = roots(g)
    out = Counter({wt: len(A)})
    for r in R:
        x = tuple(a + k * b for a, b in zip(wt, r))
        sign = 1
        while min(x) < 0:
            i = x.index(min(x))
            x = tuple(a - x[i] * b for a, b in zip(x, A[i]))
            sign = -sign
        if 0 not in x:
            out[x] += sign
    return tuple((v, n) for v, n in out.items() if n)


@cache
def gauge(g, c, w=None):
    if w is None:
        w = (1,) * len(roots(g)[0])
    if not c:
        return int(max(w) == 1)
    return sum(n * gauge(g, c[1:], v) for v, n in moves(g, w, c[0]))


def addparts(s, t):
    return tuple(sorted(s + t, reverse=True))


def mult(a, b):
    c = Counter()
    for s, x in a.items():
        for t, y in b.items():
            c[addparts(s, t)] += x * y
    return c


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


@cache
def irr(w, c):
    return gauge("G2", c, w)


@cache
def sym(s, w):
    n = sum(s)
    ans = sum(char(s, (), c) * irr(w, c) * fac(n) // z(c) for c in partitions(n))
    assert ans % fac(n) == 0
    return ans // fac(n)


@cache
def shapes(s):
    t = tuple(
        tuple(b)
        for b in product(*(range(i + 1) for i in s))
        if tuple(sorted(b, reverse=True)) == b
    )
    return tuple(tuple(i for i in q if i) for q in t)


def divs(t, n):
    for sel in combinations(range(len(t)), n):
        z = tuple(x - int(i in sel) for i, x in enumerate(t))
        if all(a >= b for a, b in zip(z, z[1:])):
            yield tuple(v for v in z if v)


@cache
def paths(t, tail):
    if not tail:
        return {t: 1}
    o = Counter()
    for z in divs(t, tail[-1]):
        o.update(paths(z, tail[:-1]))
    return o


@cache
def jets(i, o):
    v = {(): F((-1) ** ((i - 1) * (sum(o) - len(o))), z(o))}
    for k in o:
        v = mult(
            v,
            {
                tuple(k * h for h in l): F((-1) ** (i - len(l)), z(l))
                for l in partitions(i)
            },
        )
    return v


@cache
def nc(t, w):
    cc = Counter(w)
    cc[1] = sum(t) - sum(w)
    n = F(0)
    for op in product(*(partitions(j) for j in cc.values())):
        x = gauge("G2", tuple(sorted(sum(op, ()), reverse=True)))
        if x:
            a = {(): F(x)}
            for i, b in zip(cc, op):
                a = mult(a, jets(i, b))
            n += sum(char(t, (), p) * h for p, h in a.items())
    assert n.denominator == 1 and n >= 0
    return int(n)


def configs(t, y):
    for w in partitions(sum(t) - y, len(t) - 1):
        if len(w) > y:
            continue
        yield tuple(i + 1 for i in reversed(w))
