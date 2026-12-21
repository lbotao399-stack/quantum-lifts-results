"""Rank lower bounds on the products of the length-ten first images."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from flint import fmpq_mat
from functools import cache

# Two seminormal bases. Reversing the off-diagonal convention conjugates
# all the exchanges by the diagonal Gram form.
dual = False


def shp(s):
    return tuple(ord(i) - 64 for i in s)


def J(t):
    return 2 * sum(t) + sum(t[3:])


@cache
def paths(a, u):
    if a == u:
        return ((),)
    vals = []
    for i, n in enumerate(u):
        h = a[i] if i < len(a) else 0
        if h < n and (i + 1 == len(u) or u[i + 1] < n):
            s = list(u)
            s[i] -= 1
            if not s[-1]:
                s.pop()
            vals.extend(v + (i,) for v in paths(a, tuple(s)))
    return tuple(vals)


def add(a, i):
    assert i <= len(a)
    w = list(a) + ([0] if i == len(a) else [])
    w[i] += 1
    assert all(k >= idx for k, idx in zip(w, w[1:]))
    return tuple(w)


def grow(a):
    for i in range(len(a) + 1):
        if i and i < len(a) and a[i - 1] <= a[i]:
            continue
        yield i, add(a, i)


def basis(x):
    return {v: Q(w) for v, w in x.items() if w}


def inc(x, y, f=1):
    for k, w in y.items():
        x[k] = x.get(k, 0) + w * f
    return basis(x)


def c(a, p, j):
    i = p[j]
    return (a[i] if i < len(a) else 0) + p[:j].count(i) - i


def swap(x, j):
    out = {}
    for (a, p, h), v in x.items():
        d = c(a, p, j + 1) - c(a, p, j)
        t = v / d
        k = a, p, h
        out[k] = out.get(k, 0) + t
        if abs(d) > 1:
            k = a, p[:j] + (p[j + 1], p[j]) + p[j + 2 :], h
            out[k] = out.get(k, 0) + v + (t if dual else -t)
    return basis(out)


def exchange(x, j):
    n = len(next(iter(x))[1]) - 1
    if j == n:
        return x
    for i in list(range(j, n)) + list(range(n - 2, j - 1, -1)):
        x = swap(x, i)
    return x


def comp(vs):
    """Independent original columns over the rationals."""
    keys = sorted({a for v in vs for a in v})
    if not keys:
        return []
    m = fmpq_mat([[str(v.get(k, 0)) for k in keys] for v in vs])
    u, r = m.transpose().rref()
    ixs = [next(i for i in range(u.ncols()) if u[j, i]) for j in range(r)]
    return [vs[i] for i in ixs]


def pairseed(seed, v):
    vs = []
    for a, w in seed.items():
        p = paths(a, v)
        assert p
        x = {(a, p[0], 0): Q(w)}
        q = inc(x.copy(), swap(x, 0))
        norm = sum(q.values())
        q = {k: h / norm for k, h in q.items()}
        vs.append(q)
    return [sumdict(vs)]


def sumdict(vs):
    out = {}
    for x in vs:
        out = inc(out, x)
    return out


def prefix(x, n):
    return {(a, p, g): v for (a, p, g), v in x.items() if g == n}


def lower(v):
    """Transpose of the odd substitution on the product of two translated factors.

    The first two slots after the initial diagram belong to the quadratic.
    The final two slots are the added exterior pair. Leave its last slot
    unbranched until all exchanges have been applied.
    """
    n = len(next(iter(v))[1]) - 4
    out = {}
    for p in range(n + 2):
        for j in range(n + 1):
            s = prefix(v, p - int(j < p))
            if not s:
                continue
            if j < p:
                # Sum over the original first factor by its content operator.
                t = {k: w * c(k[0], k[1], n + 3) for k, w in s.items()}
                for i in range(n + 3):
                    t = inc(t, exchange(s, i), -1)
                end = p
            else:
                t = inc(exchange(s, 0), exchange(s, 1))
                end = n + 1
            for i in range(j + 1, end):
                t = inc(t, exchange(s, i + 1))
            for r in range(n + 2, 2 + j, -1):
                t = swap(t, r - 1)
            for (a, b, g), w in t.items():
                k = (a, b, p)
                out[k] = out.get(k, 0) + (-1) ** j * w
    return basis(out)


def step(X):
    """Move one slot to a vertical pair, put the contracted slot last, then branch."""
    z = defaultdict(list)
    for t, vs in X.items():
        for x in vs:
            for i, w in grow(t):
                for j, u in grow(w):
                    if i == j:
                        continue
                    y = {(a, p + (i, j), h): v for (a, p, h), v in x.items()}
                    z1 = inc(y.copy(), swap(y, len(next(iter(y))[1]) - 2), -1)
                    if not z1:
                        continue
                    v = lower(z1)
                    for idx in range(len(u)):
                        sels = {
                            (a, p[:-1], h): v
                            for (a, p, h), v in v.items()
                            if p[-1] == idx
                        }
                        if not sels:
                            continue
                        key = list(u)
                        key[idx] -= 1
                        if not key[-1]:
                            key.pop()
                        s = tuple(key)
                        if J(s) <= 31 and (len(s) < 4 or s[3] <= 2):
                            z[s].append(sels)
    return {t: comp(v) for t, v in z.items()}


def fresh(t):
    a = shp("DBBB")
    out = []
    for p in paths(a, t):
        v = {(a, p, 0): Q(1)}
        y = inc(v.copy(), swap(v, 0))
        if not y:
            continue
        # subtract full symmetric projection
        z = inc(inc(y.copy(), swap(y, 1)), swap(swap(y, 1), 0))
        w = inc(y.copy(), z, Q(-1, 3))
        w.update({(s, p, 1): -k for (s, p, i), k in w.items()})
        out.append(w)
    return comp(out)


def calculation(tabs):
    # The column order on DBBBB has no effect. Both entries are nonzero.
    ratio = -3 if dual else 1
    base = tuple(map(shp, ["DBBB", "BBBBB"]))
    counts = Counter()
    for t in tabs:
        counts[t, 10] = sum(
            len(t) >= len(s)
            and all(x - y in (0, 1) for x, y in zip(t, s + (0,) * len(t)))
            for s in base
        )
    m, n = base
    X = {
        shp(k): pairseed(v, shp(k))
        for k, v in [
            ("FBBB", {m: 1}),
            ("EBBBA", {m: 1}),
            ("DBBBB", {m: 1, n: ratio}),
            ("BBBBBB", {n: 1}),
        ]
    }
    Y = step(X)
    for t in map(shp, ("DDBBA", "EDBB")):
        assert not Y.get(t)
        Y[t] = fresh(t)
        assert len(Y[t]) == 1
    for block in [X, Y, step(Y)]:
        for t, cols in block.items():
            assert t in tabs
            for v in cols:
                assert swap(v, 0) == v
                for h in range(sum(t) - 11):
                    part = prefix(v, h)
                    if not part:
                        continue
                    for i in range(2, sum(t) - 11):
                        if i != h + 1:
                            assert inc(part.copy(), swap(part, i)) == {}
            counts[t, 12] += len(cols)
    for s in ("HBBB", "GBBBA"):
        counts[shp(s), 14] = 1
    return +counts


def bounds(tabs):
    global dual
    dual = False
    forward = calculation(tabs)
    dual = True
    try:
        assert calculation(tabs) == forward
    finally:
        dual = False
    return forward
