"""Independent C3 Weyl, symmetric-edge and resolved Taylor multiplicities."""

from pathlib import Path
import gzip, json, sys
from functools import cache
from collections import Counter, defaultdict
from math import factorial as fac, prod
from fractions import Fraction as F
from itertools import product
from prepare import OLD, ROOT

sys.path.insert(0, str(OLD))
import spectrum as sp
from spectrum import c

LEVEL = 27
c.LIMIT["C3"] = LEVEL
REGION = tuple(c.diagrams("C3"))
ADMITTED = set(REGION)


def code(t):
    return "".join(chr(u + 64) for u in t)


def read(code):
    return tuple(ord(u) - 64 for u in code)


@cache
def missing(cyc):
    # Sign twist turns the symplectic ideal into even rows of width at least 8.
    y = sum(cyc)
    return sum(
        sp.link(tuple(2 * j for j in v), tuple(-x for x in cyc))
        for v in c.partitions(y)
        if v and v[0] >= 4
    )


roots = tuple(x for x in product(range(-2, 3), repeat=3) if sum(map(abs, x)) == 2)
assert len(roots) == 18


@cache
def steps(k, u):
    terms = Counter({u: 3})
    for v in roots:
        z = tuple(i + k * j for i, j in zip(u, v))
        a = tuple(map(abs, z))
        if min(a) == 0 or len(set(a)) < 3:
            continue
        sign = sum(x < 0 for x in z) + sum(
            a[i] < a[j] for i in range(3) for j in range(i + 1, 3)
        )
        terms[tuple(sorted(a, reverse=True))] += (-1) ** sign
    return tuple((w, n) for w, n in terms.items() if n)


@cache
def finite(z, u=(3, 2, 1)):
    if not z:
        return int(u == (3, 2, 1))
    if sum(u) > 6 + 2 * sum(z):
        return 0
    return sum(n * finite(z[:-1], w) for w, n in steps(z[-1], u))


def check():
    for d in range(14):
        for cyc in c.partitions(d):
            assert sp.cover(cyc) - missing(cyc) == finite(cyc)
    c.ad = lambda _, z: (sp.cover(z), finite(z))
    table = json.load(gzip.open(ROOT.parent / "so7_window_20261221/data/so7.json.gz"))
    old = {tuple(row["t"]): row for row in table}
    assert set(old) == ADMITTED and len(table) == 275
    D = {}
    for t in REGION:
        C, H = map(list, zip(*c.cochains("C3", t)))
        assert C == old[t]["cover"]
        Z = old[t]["stable"]
        for y, z in enumerate(Z):
            assert z == sum(
                n * c.character(t, w) for w, n in sp.stable(y, sum(t) - y).items()
            )
        D[t] = dict(
            t=t, cover=C, finite=H, relations=[x - y for x, y in zip(C, H)], stable=Z
        )
    print("diagrams", len(D), "relations", sum(sum(v["relations"]) for v in D.values()))
    return D


r = 3


def arms(k, p):
    a = 2 * r + k + 1
    for m in c.partitions(p):
        if len(m) > k:
            continue
        yield tuple(a + u for u in m + (0,) * (k - len(m))) + c.transpose(m)


def paths(m):
    return r * m + m * (m + 1) // 2


@cache
def series(d, m, p):
    a = paths(m) + p
    if d < a:
        return {}
    A = Counter()
    arm = list(arms(m, p))
    for tail in c.partitions(d - a):
        singles = a - len(tail)
        if singles < 0:
            continue
        if m == 1 and p < singles:
            continue
        packs = list(Counter(k + 1 for k in tail).items())
        for blocks in product(*(c.partitions(x) for k, x in packs)):
            f = prod(c.cen(cyc) for cyc in blocks)
            adj = tuple(
                (-1) ** k * h for (k, l), cyc in zip(packs, blocks) for h in cyc
            )
            if m == 1 and p < singles + sum(k < 0 and -k or 0 for k in adj):
                continue
            base = []
            for single in c.partitions(singles):
                val = sum(sp.link(sh, adj + tuple(-z for z in single)) for sh in arm)
                if val:
                    base.append((single, F(val, c.cen(single) * f)))
            if not base:
                continue
            extras = Counter({(): F(1)})
            for (k, l), cyc in zip(packs, blocks):
                for h in cyc:
                    Z = Counter()
                    for e, w in extras.items():
                        for t in c.partitions(k):
                            Z[
                                tuple(sorted(e + tuple(h * i for i in t), reverse=True))
                            ] += w / c.cen(t)
                    extras = Z
            for e, w in extras.items():
                for single, n in base:
                    A[tuple(sorted(e + single, reverse=True))] += w * n
    return {k: n for k, n in A.items() if n}


@cache
def char(d, m, p, q):
    v = Counter()
    for h in range(0, d - paths(m) - p - q + 1, 2):
        V = series(d - h - q, m, p)
        if not V:
            continue
        for a, w in sp.stable(h, q).items():
            for b, n in V.items():
                v[tuple(sorted(a + b, reverse=True))] += n * w
    return {s: int(n * fac(d)) for s, n in v.items() if n}


@cache
def labels(y):
    return {
        (m, p): (m * (m + 1) // 2 - 1 + p)
        for m in (1, 2)
        for p in range(y - paths(m) + 1)
    }


def member(t, a):
    n = sum(c.character(t, w) * v for w, v in a.items())
    v, f = divmod(n, fac(sum(t)))
    assert f == 0 and v >= 0
    return v


def base(D):
    table = defaultdict(Counter)
    for d in range(8, 14):
        shapes = [t for t in REGION if sum(t) == d]
        for (m, p), i in labels(d).items():
            for q in range(d - paths(m) - p + 1):
                V = char(d, m, p, q)
                for t in shapes:
                    n = member(t, V)
                    if n:
                        table[t][m, p, q] = n
        for t in shapes:
            a = sum(
                (-1) ** (d - labels(d)[m, p] - q) * v
                for (m, p, q), v in table[t].items()
            )
            assert a == sum((-1) ** y * h for y, h in enumerate(D[t]["relations"]))
    print("first page", sum(sum(w.values()) for w in table.values()))
    return table


@cache
def expand(t, q, k):
    # Multiply the given diagram by the positive hooks, total excess q,
    # total length k. Use the full character, including the exchange sign.
    if not q:
        return ((t, 1),) if not k else ()
    x = sp.stable(k, q, 1)
    if not x:
        return ()
    L = Counter()
    for z in c.partitions(sum(t)):
        a = F(c.character(t, z), c.cen(z))
        if a:
            for w, n in x.items():
                L[tuple(sorted(z + w, reverse=True))] += a * n
    v = []
    for u in REGION:
        if (
            sum(u) != sum(t) + k + q
            or len(t) > len(u)
            or any(i > j for i, j in zip(t, u))
        ):
            continue
        r = sum(n * c.character(u, z) for z, n in L.items())
        assert r >= 0 and int(r) == r
        if r:
            v.append((u, int(r)))
    return tuple(v)


def hooks(base):
    H = Counter()
    for (t, p), n in base.items():
        if not n:
            continue
        for total in range(14 - sum(t)):
            for q in range(total + 1):
                for u, h in expand(t, q, total - q):
                    H[u, p, q] += h * n
    return H


@cache
def planes(k, h):
    if not k:
        return {(): F(1)} if not h else {}
    if h <= 0:
        return {}
    out = Counter()
    for m in range(2, k + 1, 2):
        for j in range(1, min(h, k // m) + 1):
            for z, n in planes(k - j * m, h - j).items():
                for w in c.partitions(m):
                    out[tuple(sorted(z + tuple(j * b for b in w), reverse=True))] += (
                        n / (h * c.cen(w))
                    )
    return out


def terminal(t):
    return sum(
        n * c.character(t, z) for h in range(4) for z, n in planes(sum(t), h).items()
    )
