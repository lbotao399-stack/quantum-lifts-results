"""Pair the transposed first action with a functional on the twelve-path term."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
from math import comb, lcm
from certificate import SOURCE, TARGET, P, read, pair
from section import (
    B,
    canon,
    path,
    clean,
    cut,
    inspect,
    cartesian,
    evaluate,
    sign,
    combine,
)
import action
import contraction
import endpoints
import local
import traces


def survives(w):
    return all(
        h != "L" and not (h == "B" and i < 0 and len(u) % 2 == 0) for h, i, u in w
    )


@cache
def two_paths(old, x, y):
    # [x^(k-1)] of the ordered supertrace of the two derivatives, polarized.
    z = Counter()
    for r in range(len(old) + 1):
        for b in combinations(range(len(old)), r):
            v = tuple(sorted((x,) + tuple(old[j] for j in b)))
            w = tuple(
                sorted((y,) + tuple(old[j] for j in range(len(old)) if j not in b))
            )
            t = F(len(v) * len(w), comb(len(old), r))
            for i, j in product(range(4), repeat=2):
                for u, d in path(i, j, v):
                    for p, e in path(3 - j, 3 - i, w):
                        term, g = canon(u + p)
                        if g:
                            z[term] += sign(i // 2 + j + 3 - i) * t * d * e * g
    return clean(z)


@cache
def onhook(a, b):
    z = Counter()
    for i, x in enumerate(a):
        if x == b:
            continue
        u = a[:i] + a[i + 1 :]
        z.update(two_paths(u, x, b))
        z.subtract(two_paths(u, b, x))
    return clean({w: c / F(2 * (len(a) + 1)) for w, c in z.items()})


def transgression(v):
    z = Counter()
    for w, c in v.items():
        for m, d in onhook(w[-1][2], w[-2][2][0]).items():
            y, g = canon(w[:-2] + m)
            if g:
                z[y] += c * d * g
    return clean(z)


def hooks(T, row):
    # The dimensions of the three one-hook coefficient spaces are
    # checked independently in ranks.py. Check a basis in actual sections.
    basis = {}
    for v, k in zip(T, (6, 4, 4, 2, 2), strict=True):
        inspect(v, TARGET, 10, 0, True)
        assert not cut(v, TARGET, 11)
        sym = Counter()
        for w, c in v.items():
            assert len(w[-1][2]) == k
            sym[w[:-2] + (("T", -1, tuple(sorted(w[-1][2] + w[-2][2]))),)] += c
        assert not clean(sym)
        q = {w: c % P for w, c in v.items() if c % P}
        while q:
            first = min(q)
            if first not in basis:
                scale = pow(q[first], -1, P)
                basis[first] = {w: c * scale % P for w, c in q.items()}
                break
            q = clean(
                {
                    w: c % P
                    for w, c in combine([q, basis[first]], [1, -q[first]]).items()
                }
            )
        t = transgression(v)
        if k <= 4:
            assert t == traces.trans(v)
        assert pair(row, t) == 0
    assert len(basis) == 5
    print(
        "one-hook inputs",
        list(map(len, T)),
        "rank",
        len(basis),
        "residual",
        0,
        flush=True,
    )


def check_types(X):
    profiles = action.raw(X)
    closed = triple = 0
    for step, (f, g) in enumerate(sorted(profiles, key=str)):
        Q, K = action.sel(f, g)
        for w in Q:
            if any(i < 0 for i, u, j in w):
                assert f[0] == "L" and (not g or g[0] == "L")
                assert len(w) == 1 and w[0][0] < 0 and len(w[0][1]) in (2, 4)
                assert sorted(t for u in w[0][1] for t in u if t in "abc") == list(
                    "abc"
                )
                closed += 1
        if K:
            triple += 1
            assert f[0] != "L" and (not g or g[0] != "L")
            assert all(len(w) == 1 and w[0][0] >= 0 and len(w[0][1]) <= 6 for w in K)
        if step % 6 == 0:
            clear()
    print(
        "raw types",
        len(profiles),
        "with triples",
        triple,
        "closed terms",
        closed,
        flush=True,
    )
    assert (len(profiles), triple, closed) == (357, 205, 12)


def clear():
    B.canonical.cache_clear()
    B.factor.cache_clear()
    contraction.quick.cache_clear()
    contraction.quickj.cache_clear()


def selected(b):
    Q, K = action.sel(*b)
    # The purely closed double has zero symmetric cut by alternation.
    V = {w: c for w, c in Q.items() if all(i >= 0 for i, v, j in w)}
    R = Counter(contraction.applyJ(V))
    for ((i, v, j),), d in K.items():
        for w, c in action.kernel(i, v, j).items():
            R[w] += c * d
    Y = cartesian(
        {
            tuple((j, tuple((ord(x) - 97,) for (x,) in v), k) for j, v, k in w): c
            for w, c in R.items()
            if c
        }
    )
    return {w: c for w, c in Y.items() if survives(w)}


def first(X):
    groups = defaultdict(lambda: defaultdict(list))
    for (f, g, t), c in action.allpairs(X, SOURCE).items():
        if survives(t):
            b, h = action.map0(f, g)
            groups[b][h].append((t, c))
    z = Counter()
    for j, b in enumerate(sorted(groups, key=str)):
        v = selected(b)
        d = lcm(*(c.denominator for c in v.values()))
        assert d % P
        Y = {w: int(c * d) for w, c in v.items()}
        part = Counter()
        for h, choices in groups[b].items():
            for w, g in evaluate(Y, (0, 1, 2) + h).items():
                for t, c in choices:
                    a, s = canon(w + t)
                    if s:
                        part[a] += s * g * c
        for w, c in part.items():
            if c:
                z[w] += F(c, d)
        if j % 4 == 0:
            clear()
    print(
        "section types",
        len(groups),
        "selections",
        sum(len(g) for f in groups.values() for g in f.values()),
        flush=True,
    )
    return clean(z)


def verify():
    X, T, row = read()
    print("source", len(X), "functional", len(row), flush=True)
    assert all(survives(w) for w in row)
    inspect(X, SOURCE, 11, 1)
    assert not cut(X, SOURCE, 12)
    assert all(len(u) == 2 for w in X for h, i, u in w if h == "L")
    hooks(T, row)
    contraction.telescoping(8)
    for n in range(6):
        for j in range(n + 1):
            v = (tuple(range(j)), (-3, -2, -1), tuple(range(j, n)))
            local.koszul(v)
            local.ordered(v)
            clear()
    print("two cuts on 21 polarized blocks", flush=True)
    endpoints.check(17)
    check_types(X)
    Y = first(X)
    value = pair(row, Y)
    assert len(Y) == 211004 and value == 1
    print("projected first image", len(Y), "pairing", value, "mod", P)


if __name__ == "__main__":
    verify()
