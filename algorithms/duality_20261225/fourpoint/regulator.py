"""Cancel possible poles at equal sphere rotations for generic mass."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement as multi
from math import prod
from arrangement import RAD, graphs, data, dot, show, pointed, orbits, station
from chambers import clear, oriented, orbit, jk, resolved


@lru_cache(None)
def circ(x):
    return x - RAD * (show(x) + (0, 0))[1]


@lru_cache(None)
def gen(g, o, move):
    def count(x):
        p, n = x
        return Counter((circ(i) * s, s) for i in p for s in (1, -1)), Counter(
            circ(i) * s for i in n for s in (1, -1)
        )

    return list(map(count, data(g, move, o)))


@lru_cache(None)
def collect(g, o, move, v):
    P = []
    N = []
    A = gen(g, o, move)
    for j, u in enumerate(orbits(len(v))):
        p, n = A[j >= len(v)]
        z = dot(u, v)
        for s in (1, -1):
            P.extend([tuple(s * b for b in u)] * p[z, s])
        if z in n:
            N.extend([u] * n[z])
    return tuple(sorted(P)), tuple(sorted(N))


@cache
def standard(k):
    return orbits(k)[:k]


@cache
def tuples(k, d):
    return tuple(multi(range(k), d))


def local(p, n, f, d, linear, y, raw=None):
    """Zeroth, first and second displacement moments at a generic vertex."""
    k = len(y)
    m = standard(k)
    if not d:
        return (raw if raw is not None else f * jk(p, n),), (), ()
    assert d <= 2
    if d == 1:
        grad = tuple(f * jk(p, n + (u,)) for u in m)
        return (sum(dot(grad, u) * ex / v for u, v, ex in linear),), grad, ()
    hess = tuple(tuple(f * jk(p, n + (u, w)) for u in m) for w in m)
    q = tuple(sum(u[i] * ex / v for u, v, ex in linear) for i in range(k))
    grad = tuple(dot(r, q) for r in hess)
    val = dot(grad, q) - sum(
        ex * dot(tuple(dot(t, u) for t in hess), u) / (v * v) for u, v, ex in linear
    )
    return (val / 2,), grad, hess


def mon(v, seq):
    return prod((v[i] for i in seq), start=Q(1))


def moment(T, y, indices):
    (c,), g, H = T
    z = c * mon(y, indices)
    if g:
        for j, i in enumerate(indices):
            if g[i]:
                z += g[i] * mon(y, indices[:j] + indices[j + 1 :])
    if H:
        for j, second in combinations(range(len(indices)), 2):
            a = H[indices[j]][indices[second]]
            if a:
                z += a * mon(
                    y, indices[:j] + indices[j + 1 : second] + indices[second + 1 :]
                )
    return z


def canon_e(v):
    return tuple(
        sorted((x if circ(x) >= 0 else -x for x in v), key=lambda x: (circ(x), x))
    )


def lin_e(g, o, mv, x):
    A = data(g, mv, o)
    for j, u in enumerate(orbits(len(x))):
        a, b = A[j >= len(x)]
        h = dot(u, x)
        for p, ex in [(a, -1), (b, 1)]:
            for c in p:
                for q in (h - c, h + c):
                    if q and not circ(q):
                        yield u, Q(q, 4 * RAD), ex


def epsv(g, o, mv, v, uc, K):
    x = canon_e(v)
    k = len(v)
    p, n, f = oriented(g, o, mv, x)
    d = len(p) - k - len(n)
    assert d >= 0
    t = tuple(Q(a - b, 4 * RAD) for a, b in zip(x, uc))
    raw = None
    if not pointed(p):
        assert not d
        raw = resolved(g, o, mv, x)
        assert raw == resolved(g, o, mv, x, 0)
    lines = list(lin_e(g, o, mv, x))
    assert sum(ex for u, w, ex in lines) - d == -K
    C = orbit(v) * prod(w**ex for u, w, ex in lines)
    T = local(p, n, f, d, lines, t, raw)
    for size in range(K):
        # Symmetrize under the stabilizer of the equal-rotation centre.
        for s in tuples(k, size):
            key = tuple(
                (u, tuple(sorted(s.count(i) for i, t0 in enumerate(uc) if t0 == u)))
                for u in sorted(set(uc))
            )
            if uc[0] == 0 and any(x % 2 for x in key[0][1]):
                continue
            yield key, C * moment(T, t, s)


def epstest(k, g, o, mv):
    table = defaultdict(Counter)
    num = Counter()
    nc = 0
    for v in graphs(g, mv, o, k):
        P, N = station(g, o, mv, v)
        d = len(P) - len(N) - k
        if d < 0:
            continue
        if not pointed(P):
            nc += 1
            assert not d
            assert resolved(g, o, mv, v, 1) == resolved(g, o, mv, v, 0)
        u = tuple(sorted(abs(circ(h)) for h in v))
        H, F = collect(g, o, mv, u)
        w = len(H) - len(F) - k
        if w <= 0 or pointed(H):
            continue
        num[w] += 1
        for t, y in epsv(g, o, mv, v, u, w):
            table[u][t] += y

    assert all(not any(h.values()) for h in table.values())
    print(
        k,
        g,
        o,
        mv,
        "generic nonpointed",
        nc,
        "e clusters",
        len(table),
        "moments",
        sum(len(h) for h in table.values()),
        "profiles",
        sorted(num.items()),
        flush=True,
    )
    graphs.cache_clear()
    collect.cache_clear()
    clear()


def run():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for k in range(1, 7):
        for g, o, mv in [
            ("B", 0, 1),
            ("B", 0, 0),
            ("C", 0, 0),
            ("D", 0, 0),
            ("C", 1, 0),
        ]:
            epstest(k, g, o, mv)


if __name__ == "__main__":
    run()
