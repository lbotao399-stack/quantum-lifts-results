"""Exhaust the overlaps between the join and the first action on scalar paths."""

from collections import Counter, defaultdict
from itertools import combinations
from functools import cache
from words import Edge, sign, shuf, rec, par, cut, lift
from cycles import combine

A = Edge()


def specialize(A, q, mp):
    out = Counter()
    for v, c in q.items():
        z = []
        h = c
        for a, w, b in v:
            m = []
            for packet in w:
                r = tuple(mp.get(x, x) for x in packet)
                h *= shuf(r) * int(len(set(r)) == len(r))
                m.append(tuple(sorted(r)))
            z.append((a, tuple(m), b))
        out[tuple(z)] += h
    return A.reduce(out)


@cache
def part(n, k, t):
    if not k:
        return [()] if not n else []
    return [
        (h,) + v for h in range(1, min(n - k + 1, t) + 1) for v in part(n - h, k - 1, h)
    ]


def rho(E, V):
    z = [Counter() for _ in range(7)]
    for v, c in V.items():
        w, edges, cap = E.fields(v)
        (k,) = [i for i, t in enumerate(w) if len(t) == 2]
        act = [i for i, t in enumerate(w) if t == ("x",)]
        for i in act:
            for j in range(len(w)):
                if j == i or "x" not in w[j]:
                    continue
                if j != k:
                    if i > j:
                        continue
                    assert len(act) == 2
                    d = 1
                else:
                    r = w[j].index("x")
                    h = w[j][1 - r]
                    d = sign(r)
                for m, u, t in E.moves(edges, cap, i, j):

                    def r0(x):
                        return t if x == u else u if x == t else x

                    ed = [(r0(step), r0(s)) for step, s in edges]
                    ca = [(r0(s), n) for s, n in cap]

                    def output(step, A0, B0, n):
                        q = w[:]
                        q[i], q[j] = A0, B0
                        if step == 6:
                            idx = ([i] if par(A0) else [j]) + [k]
                        elif step >= 4:
                            idx = [i, j]
                        else:
                            idx = []
                        initial = [2 * len(q) + j0 for j0 in idx]
                        f, s = E.project(q, ed, ca, initial)
                        z[step][f] += n * s * c * m * d

                    if j == k:
                        output(2, (h,), ("a", "b", "c"), 1)
                        output(3, ("a", "b", "c"), (h,), 1)
                    for a, b, e in [("a", "b", "c"), ("b", "a", "c"), ("c", "a", "b")]:
                        g = shuf((a, b, e))
                        if j == k:
                            output(0, (a,), (b, e, h), g)
                            output(1, (b, e, h), (a,), g)
                            output(4, (a, h), (b, e), g)
                            output(5, (b, e), (a, h), g)
                        else:
                            output(6, (a,), (b, e), g)
                            output(6, (b, e), (a,), g)
    return [E.reduce(v) for v in z]


# Repeated names are placeholders, only active pairs are joined.
def only_join(E, H, chars):
    z = Counter()
    for v, c in H.items():
        for i, (a, w, b) in enumerate(v):
            p = sum(E.parity(t) for t in v[:i])
            if a >= 0:
                p += E.odd(a)
            for j in range(len(w) - int(a >= 0)):
                if j == len(w) - 1:
                    u = w[-1:] + w[:-1]
                    k = 0
                    m = par(w[-1]) * sum(map(par, w[:-1]))
                else:
                    u = w
                    k = j
                    m = sum(map(par, w[:j]))
                d, e = u[k : k + 2]
                h = d + e
                if not chars.intersection(h) or len(h) != len(set(h)):
                    continue
                g = (a, u[:k] + (tuple(sorted(h)),) + u[k + 2 :], b)
                z[v[:i] + (g,) + v[i + 1 :]] += c * sign(p + m + par(d)) * shuf(h)
    return E.reduce(z)


def trial(E, P):
    q = E.dual(P, "x", "x")
    p = only_join(E, P, {"x"})
    z = only_join(E, q, {"a", "b", "c"})
    R = rho(E, p)
    L = lift(E, cut(E, P), "x", "x")
    return combine([z, *R, L], [3, 2, 1, 1, 2, -1, 2, 3, -3])


def split(Z):
    raw = Counter()
    a = defaultdict(Counter)
    for w, c in Z.items():
        mult = [q for j, t, b in w for q in t if len(q) > 1]
        if mult == [("a", "b", "c")]:
            raw[w] += c
            continue
        (h,) = [i for u in mult for i in u if i not in "abc"]
        a[h][w] += c
    for h, v in a.items():
        # Substitute h=a; retain it as a singleton. Other cases of the flavour determinant follow by alternation.
        s = specialize(A, v, {h: "a"})
        f = s
        ns = Counter()
        for w, c in f.items():
            assert [p for i, t, j in w for p in t if len(p) > 1] == [("a", "b", "c")]
            u = tuple(
                (i, tuple((h,) if p == ("a",) else p for p in t), j) for i, t, j in w
            )
            ns[u] += c
        raw.update(A.reduce(ns))
    assert not clean(raw), next(iter(clean(raw).items()))
    return a


def clean(r):
    return {w: c for w, c in r.items() if c}


def partitions():
    for step in range(3):
        for m in range(2 * step, 6):
            for q in part(m, step, m):
                if q and q[-1] < 2:
                    continue
                for a in part(15 - m, 5, 15):
                    if a[-1] >= 2:
                        yield q, a


def verify():
    checks = 0
    n = 0
    for L, U in partitions():
        source = [(-1, k) for k in L] + [(0, k) for k in U]
        names = tuple("defghijklmnopqr")
        count = 0
        V = {}
        for i, j in combinations(names, 2):
            v = []
            d = 0
            for b, z in source:
                v.append(
                    rec(b, ["x" if a in (i, j) else a for a in names[d : d + z]], b)
                )
                d += z
            r = trial(A, A.reduce({tuple(v): 1}))
            a = split(r)
            n += 1
            for k in names:
                if k in (i, j):
                    continue
                key = tuple(sorted([i, j, k]))
                y = specialize(A, a[k], {k: "z"})
                assert V.setdefault(key, y) == y, (L, U, i, j, k, len(y), len(V[key]))
            count += sum(map(len, a.values()))
        assert len(V) == 455
        checks += count
    print("overlap", n, "ordered terms", checks)
    assert n == 1680
