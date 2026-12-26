"""Highest Taylor sections, the four reverse shifts and the opened orthogonal paths."""

import sys
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from collections import Counter
import itertools
from math import comb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "symplectic"))
from words import Edge, sign, shuf as shuf  # noqa: E402

B = Edge(False)


def code(s):
    return tuple(ord(x) - 64 for x in s)


def clean(z):
    return {w: c for w, c in z.items() if c}


def combine(v, x):
    z = Counter()
    for a, r in zip(v, x, strict=True):
        if r:
            for w, d in a.items():
                z[w] += r * d
    return clean(z)


def union(*cols):
    return {(j, k): c for j, m in enumerate(cols) for k, c in m.items() if c}


def canon(w):
    o = [f for f in w if f[0] == "B"]
    if len(set(o)) < len(o):
        return (), 0
    return tuple(sorted(w)), sign(sum(s > t for i, t in enumerate(o) for s in o[:i]))


@cache
def rep(f, i, j):
    h, a, w = f
    if i not in w:
        return ()
    v = list(w)
    v.remove(i)
    v.append(j)
    return (((h, a, tuple(sorted(v))), w.count(i)),)


def elementary(f, i, j, spin=False):
    if not spin:
        return rep(f, i, j)
    h, a, w = f
    return (((h, j, w), 1),) if a == i else ()


def gen(z, seq):
    r = Counter()
    for w, c in z.items():
        for k, f in enumerate(w):
            for i, j, spin, d in seq:
                for e, v in elementary(f, i, j, spin):
                    a, s = canon(w[:k] + (e,) + w[k + 1 :])
                    if s:
                        r[a] += s * c * d * v
    return clean(r)


@cache
def coeffs(i):
    lam = 1 if i == 0 else -1
    s = ((i, i + 1, False, 1),)
    if i <= 1:
        s += ((i + 1, i, False, lam), (i + 1, i, True, -1), (i, i + 1, True, -lam))
    return s


def eq(z, t, i):
    if i >= 3:
        return gen(z, ((i + 1, i, False, 1),))
    d = t[i] - t[i + 1]
    lam = 1 if i == 0 else -1 if i == 1 else 0
    a = {}
    b = z
    for k in range(d + 1):
        r = Counter(gen(b, coeffs(i)))
        if k * lam:
            for w, c in a.items():
                r[w] -= c * k * (d - k + 1) * lam
        a, b = b, clean(r)
    return b


@cache
def exp(h, i):
    a = 2 if h == "C" else 0
    b = 0 if h == "A" else 2
    return [
        (a + x, b + y, F(sign(x * (i in (-1, 1))), 2))
        for x in range(2)
        for y in [x ^ int(i in (2, -1))]
    ]


@cache
def path(i, j, w):
    if i > j:
        return tuple(
            (q, c * sign(len(w) - 1 + (i // 2) * (j // 2))) for q, c in path(j, i, w)
        )
    h = "C" if i >= 2 else "B" if j >= 2 else "A"
    a = i % 2
    b = j % 2
    n = len(w)
    if i // 2 == j // 2 and not (n % 2 ^ (i // 2)):
        return () if a == b else ((((h, -1, w),), sign(a)),)
    if a == b:
        terms = [(0, 1), (1, sign(a))]
    else:
        terms = [(2, 1)]
        if h == "B":
            terms.append((-1, sign(a)))
    if n == 1 and h == "A":
        return tuple(((), c) for i, c in terms if w[0] == i)
    return tuple((((h, i, w),), c) for i, c in terms)


@cache
def cuts(w):
    k = len(w)
    h = Counter()
    for i in range(1, k):
        for j in itertools.combinations(range(k), i):
            v = tuple(w[y] for y in j)
            u = tuple(a for z, a in enumerate(w) if z not in j)
            h[v, u] += F(1, comb(k, i))
    return list(h.items())


@cache
def elem(f, op):
    h, i, w = f
    if h in ("R", "T"):
        return ()
    if h == "L":
        if op == "d":
            return [((("B", -1, w),), -4 * len(w))]
        return ()
    z = Counter()
    for j, k, x in exp(h, i):
        if op == "d":
            for (a, b), c in cuts(w):
                for step in range(4):
                    for u, d in path(j, step, a):
                        for v, e in path(3 - step, k, b):
                            y, s = canon(u + v)
                            z[y] += x * c * d * e * s * sign(j // 2 + step)
        else:
            for step, a in enumerate((j, k)):
                if op == "u":
                    if a // 2:
                        continue
                    v = a + 2
                else:
                    if a < 2:
                        continue
                    if op == "r":
                        v = a - 2
                    else:
                        v, q = op
                        if a - 2 != q:
                            continue
                r = path(j, v, w) if step else path(v, k, w)
                for u, c in r:
                    z[u] += sign(step * (j // 2)) * x * c
    return tuple((y, int(c) if c.denominator == 1 else c) for y, c in z.items() if c)


def dx(V, t, i, a):
    # derivative with respect to row i and spin component a of the singleton, after taking the section.
    if i == a:
        return {
            w: c * d
            for w, c in V.items()
            if (d := t[i] - sum(u.count(i) for h, k, u in w))
        }
    if i > a:
        return gen(V, ((i, a, False, -1),))
    m = 1 if i == 0 else -1
    return gen(V, ((a, i, False, m), (a, i, True, -1), (i, a, True, -m)))


def diff(V, t, op):
    z = Counter()
    if op == "u":
        for j in range(len(t)):
            for step in range(3):
                for w, c in dx(V, t, j, step).items():
                    v, s = canon((("B", step, (j,)),) + w)
                    if s:
                        z[v] += 2 * c * s
    for w, c in V.items():
        for i, q in enumerate(w):
            for rep, h in elem(q, op):
                a, s = canon(w[:i] + rep + w[i + 1 :])
                if s:
                    z[a] += c * h * s
            if q[0] == "B":
                c = -c
    return clean(z)


def section0(V, t, m):
    alpha = diff(V, t, "r")
    return combine([V, diff(alpha, t, "u")], [1, F(-1, 2 * m)]) if alpha else V


def cut(V, t, m):
    return section0(diff(V, t, "d"), t, m)


def tks(V):
    return union(*(diff(V, (), a) for a in itertools.product(range(2), repeat=2)))


def inspect(V, t, m, odd, hook=False):
    assert V
    for w in V:
        assert canon(w) == (w, 1)
        single = m - sum(h in "ABC" for h, i, u in w)
        assert single >= 0
        assert sum(len(u) for h, i, u in w) + single == sum(t)
        assert sum((h == "B") + 2 * (h == "C") for h, i, u in w) == odd
        assert (
            sum(h == "T" for h, i, u in w)
            == sum(h == "R" for h, i, u in w)
            == int(hook)
        )
        left = list(t)
        spins = [0] * 3
        for h, i, u in w:
            assert u and tuple(sorted(u)) == u and 0 <= min(u) <= max(u) < len(t)
            assert h in "ABCLTR" and -1 <= i <= 2
            if h == "A":
                assert len(u) > 1 and (i >= 0) == bool(len(u) % 2)
            if h == "C":
                assert (i >= 0) != bool(len(u) % 2)
            if h in "TL":
                assert i == -1 and len(u) % 2 == 0
            if h == "R":
                assert i == -1 and len(u) == 1
            for j in u:
                left[j] -= 1
            if i >= 0:
                spins[i] += 1
        assert min(left) >= 0 and not any(left[3:])
        assert len({(x - y) % 2 for x, y in zip(left, spins)}) == 1
    assert not any(eq(V, t, j) for j in range(len(t) - 1))
    assert not tks(V)


def cartesian(V):
    # Expand the open words, before taking the singleton section.
    z = Counter()
    for w, c in V.items():
        start = [((), c)]
        for i, t, j in w:
            s = tuple(sorted(x for (x,) in t))
            assert i >= 0 and j >= 0
            if i < 2 and j < 2 and len(t) == 1:
                M = tuple(
                    ((("A", h, s),), v0)
                    for h, v0 in ([(0, 1), (1, sign(i))] if i == j else [(2, 1)])
                )
            else:
                M = path(i, j, s)
            start = [(u + y, p * q) for u, p in start for y, q in M]
        for v0, p in start:
            a, s = canon(v0)
            if s:
                z[a] += s * p
    return clean(z)


def evaluate(z, u):
    # Specialize distinct Taylor labels and take the singleton section.
    R = Counter()
    for w, c in z.items():
        t = []
        for h, i, r in w:
            if h == "A" and len(r) == 1:
                if u[r[0]] != i:
                    break
            else:
                t.append((h, i, tuple(sorted(u[j] for j in r))))
        else:
            y, s = canon(t)
            if s:
                R[y] += s * c
    return clean(R)


def excess(v):
    return sum(len(x) - 1 for x in v)


def add(z, w, c):
    if not c:
        return
    k, h = B.canonical(w)
    if h:
        z[k] += c * h


@cache
def perms(w):
    return (
        tuple(
            (x,) + r
            for x in sorted(set(w))
            for r in perms(w[: w.index(x)] + w[w.index(x) + 1 :])
        )
        if w
        else ((),)
    )
