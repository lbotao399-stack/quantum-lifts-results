"""Exact Fourier chamber weights and resolutions of the four-label collision."""

from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from math import factorial, prod
from arrangement import data, dot, sign, pointed, roots, orbits


@lru_cache(None)
def invbase(rows, k):
    # Find any full basis, and the expansion of an arbitrary covector in it.
    a = [
        list(row) + [2 * int(i == j) for j in range(len(rows))]
        for i, row in enumerate(rows)
    ]
    ix = list(range(len(rows)))
    det = 1
    for i in range(k):
        j = next((j for j in range(i, len(rows)) if a[j][i]), None)
        if j is None:
            return None
        a[i], a[j] = a[j], a[i]
        ix[i], ix[j] = ix[j], ix[i]
        v = a[i][i]
        det *= abs(v)
        if v != 1:
            assert all(y % v == 0 for y in a[i])
            a[i] = [y // v for y in a[i]]
        for h in range(len(rows)):
            if h != i and a[h][i]:
                q = a[h][i]
                a[h] = [x - q * y for x, y in zip(a[h], a[i])]
    return (
        det,
        tuple(ix[:k]),
        tuple(tuple(a[j][h + k] for j in range(k)) for h in ix[:k]),
    )


@lru_cache(None)
def prob(f, k):
    """Fraction of signed orders giving positive coefficients, largest entry first."""
    if not f:
        return Q(1)
    total = Q()
    for j in range(k):
        u = set(sign(h[j]) for h in f if h[j])
        if len(u) > 1:
            continue
        g = tuple(h[:j] + h[j + 1 :] for h in f if not h[j])
        total += (2 - len(u)) * prob(g, k - 1)
    return total / (2 * k)


@lru_cache(None)
def jk(P, N):
    """Homogeneous numerator N, oriented pointed denominators P."""
    k = len(P) - len(N)
    q = invbase(P, k)
    if q is None:
        return Q(0)
    d, b, t = q
    if not N:
        return prob(tuple(sorted(t)), k) / d
    v = N[-1]
    m = N[:-1]
    res = Q()
    for i, r in zip(b, t):
        c = dot(v, r)
        if c:
            res += Q(c, 2) * jk(P[:i] + P[i + 1 :], m)
    return res


def oriented(g, o, move, x):
    P = []
    N = []
    factor = 1
    A = roots(g, o, move)
    for j, u in enumerate(orbits(len(x))):
        p, n = A[j >= len(x)]
        z = dot(u, x)
        if z in p:
            P.append(tuple(p[z] * v for v in u))
            factor *= p[z]
        if z in n:
            N.extend([u] * n[z])
    return tuple(sorted(P)), tuple(sorted(N)), factor


def orbit(x):
    return (
        2 ** (len(x) - x.count(0))
        * factorial(len(x))
        // prod(factorial(v) for v in Counter(x).values())
    )


def shifts(g, o, move, h):
    """Derivative of every affine label in epsilon_4 (h=1) or epsilon_3 (h=0)."""
    y = Q(h)
    z = Q(1 - h)
    w = (z - y) / 2
    a = [0, 0, z, y]
    b = [0, 0, z, y]
    A = ([0, 0] if g == "C" else [z / 2, y / 2]) + [0, 0] * move
    B = ([0, w if g == "B" else 0] if g != "C" else [z / 2, y / 2]) + [w, -w] * move
    if o:
        A += a
        B += b
    return (A, B), (a, b)


def off(g, o, move, x, h):
    planes = []
    t = []
    sgn = 1
    sym = data(g, move, o)
    der = shifts(g, o, move, h)
    for j, u in enumerate(orbits(len(x))):
        f = bool(j >= len(x))
        val = dot(u, x)
        for numerator, pt in enumerate(zip(sym[f], der[f], strict=True)):
            for p, w in zip(*pt, strict=True):
                for s in [1, -1]:
                    if val == p * s:
                        if numerator:
                            t.append((u, s * w))
                        else:
                            planes.append((tuple(v * s for v in u), w))
                            sgn *= s
    return tuple(sorted(planes)), tuple(sorted(t)), sgn


@lru_cache(None)
def reduce_plan(p, k):
    rows = tuple(u for u, b in p)
    q = invbase(rows, k)
    if q is None:
        return None
    d, idx, T = q
    vertex = tuple(
        sum(row[j] * p[i][1] for i, row in zip(idx, T)) / Q(2) for j in range(k)
    )
    return d, idx, T, vertex


@lru_cache(None)
def chamber(p, n, k):
    """Local sum after an independent displacement of epsilon_3 or epsilon_4.
    Expand affine numerators, then split nonpointed denominator circuits.
    """
    q = reduce_plan(p, k)
    if not q:
        return Q()
    d, idx, T, y = q
    if n:
        u, b = n[-1]
        m = n[:-1]
        w = dot(u, y) - b
        res = w * chamber(p, m, k) if w else Q()
        for i, t in zip(idx, T):
            h = dot(u, t)
            if h:
                res += Q(h, 2) * chamber(p[:i] + p[i + 1 :], m, k)
        return res
    if len(p) == k:
        return prob(tuple(sorted(T)), k) / d
    if pointed(tuple(u for u, b in p)):
        return Q()
    # For an inconsistent row subtract its expansion in the chosen basis.
    # This represents a nonzero constant, reducing the denominator count.
    for j, (u, b) in enumerate(p):
        w = dot(u, y) - b
        if not w:
            continue
        res = chamber(p[:j] + p[j + 1 :], (), k)
        for i, t in zip(idx, T):
            h = dot(u, t)
            if h:
                res -= Q(h, 2) * chamber(p[:i] + p[i + 1 :], (), k)
        return res / w
    raise ValueError("nonpointed physical", p, k)


def resolved(g, o, mv, x, h=1):
    p, n, f = off(g, o, mv, x, h)
    assert len(p) == len(n) + len(x)
    return f * chamber(p, n, len(x))


def clear():
    # Release rank-sized caches between the families.
    for fun in (chamber, reduce_plan, jk, invbase, pointed, prob):
        fun.cache_clear()
