"""Restrict the multiplication by a horizontal pair to one two-flavour component."""

from fractions import Fraction as F
from functools import cache
from collections import Counter, defaultdict
from data34 import horizontal

A = ((2, 2), (4, 2), (5, 3), (5, 5))


def horiz(s, k):
    def step(a, k, u):
        if len(a) == len(s) + 1:
            if not k:
                yield tuple(i for i in a if i)
            return
        low = s[len(a)] if len(a) < len(s) else 0
        for i in range(low, min(u, k + low) + 1):
            yield from step(a + (i,), k + low - i, low)

    return step((), k, s[0] + k)


@cache
def terms(v):
    b = Counter()
    for x, y, m in [(4, 2, 1), (5, 1, -1)]:
        for s in horiz(v, x):
            for t in horiz(s, y):
                b[t] += m
    assert min(b.values()) >= 0
    return +b


def clean(z):
    return {w: c for w, c in z.items() if c}


def advance(t, k):
    if k == len(t):
        return t + (1,)
    return t[:k] + (t[k] + 1,) + t[k + 1 :]


def width(t, k):
    return t[k] if k < len(t) else 0


@cache
def step(s, w, i):
    x, y = w[i : i + 2]
    d = width(s, y) - y - width(s, x) + x + (x == y) + w[:i].count(y) - w[:i].count(x)
    c = F(1, d)
    return ((w, c),) if abs(d) == 1 else ((w, c), (w[:i] + (y, x) + w[i + 2 :], 1 - c))


def act(s, z, i):
    t = Counter()
    for w, c in z.items():
        for v, h in step(s, w, i):
            t[v] += c * h
    return clean(t)


def move(s, z, left, right):
    for j in range(right):
        for i in range(left + j - 1, j - 1, -1):
            z = act(s, z, i)
    return z


@cache
def strip(s, t):
    assert horizontal(s, t)
    top = tuple(i for i, k in enumerate(t) for _ in range(k - width(s, i)))
    q = [top]
    z = {top: F(1)}
    for w in q:
        for i in range(len(w) - 1):
            a = step(s, w, i)
            if len(a) < 2:
                continue
            (_, c), (v, d) = a
            h = z[w] * d / (1 + c)
            if v not in z:
                q.append(v)
                z[v] = h
            else:
                assert z[v] == h
    h = sum(z.values())
    v = {w: c / h for w, c in z.items()}
    assert all(act(s, v, i) == v for i in range(len(top) - 1))
    return v


def seq(s, w):
    for k in w:
        s = advance(s, k)
    return s


def cat(a, b):
    return {p + q: c * d for p, c in a.items() for q, d in b.items()}


def combine(cols, weights):
    z = Counter()
    for a, x in zip(cols, weights, strict=True):
        for w, c in a.items():
            z[w] += x * c
    return clean(z)


def kernel(m, n):
    p = 0
    rows = [list(map(F, r)) for r in m]
    piv = []
    for j in range(n):
        i = next((i for i in range(p, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        piv.append(j)
        rows[i], rows[p] = rows[p], rows[i]
        r = rows[p]
        r = rows[p] = [x / r[j] for x in r]
        for i, z in enumerate(rows):
            if i != p and z[j]:
                rows[i] = [x - z[j] * c for x, c in zip(z, r)]
        p += 1
    free = [j for j in range(n) if j not in piv]
    out = []
    for k in free:
        v = [F(0)] * n
        v[k] = 1
        for i, j in enumerate(piv):
            v[j] = -rows[i][k]
        out.append(v)
    return out, free


@cache
def basis(s, t):
    U = sorted(a for a in horiz(s, 4) if horizontal(a, t))
    C = [cat(strip(s, a), strip(a, t)) for a in U]
    M = defaultdict(lambda: [F(0)] * len(U))
    # The kernel of symmetrizing the first five labels inside
    # the (4,2) permutation representation selects the 42 summand.
    for j, p in enumerate(C):
        for w, c in p.items():
            if horizontal(s, seq(s, w[:5])):
                M[w[-1]][j] += c
    k, ix = kernel(M.values(), len(U))
    V = [combine(C, v) for v in k]
    assert len(V) == terms(s)[t], (s, t, U, M, k, len(V), terms(s)[t])
    return V, [U[j] for j in ix]


@cache
def rec(s, h, t):
    # A basis vector at the output couples the two added slots
    # first. Move them to the end and resolve every parent separately.
    out = {}
    for i, v in enumerate(basis(h, t)[0]):
        z = move(s, cat(strip(s, h), v), 2, 6)
        test = Counter()
        for u in terms(s):
            if not horizontal(u, t):
                continue
            U, labels = basis(s, u)
            Y = Counter()
            for w, c in z.items():
                if seq(s, w[:6]) == u:
                    Y[seq(s, w[:4])] += c
            for j, b in enumerate(labels):
                if Y[b]:
                    out[u, j, i] = Y[b]
                    for w, c in cat(U[j], strip(u, t)).items():
                        test[w] += Y[b] * c
        assert clean(test) == z
    return out
