"""Truncated adjoint path table in the finite-colour verifier format."""

from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
import importlib.util
import sys
import action as b
import numpy as np


def read(x):
    path = Path(__file__).resolve().parent.parent / x / "characters.py"
    spec = importlib.util.spec_from_file_location(x, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


c = read("su_windows_20261220")
g = read("g2_d2_20261219")
g.roots = cache(b.root)


def diagrams(level, tests):
    if tests:
        T = set(s for t in tests for s in c.shapes(t))
        return sorted(T, key=lambda x: (sum(x), tuple(-i for i in x)))
    return list(c.diagrams(group))


def singlet(p):
    out = Counter()
    for s in range(p + 1):
        for t in c.partitions(3 * p - s):
            if len(t) > 3 and t[3] > 2:
                continue
            dest = (p - s,) * 3 if p != s else ()
            n = g.paths(t, (s, s)).get(dest, 0)
            if s:
                n -= g.paths(t, (s + 1, s - 1)).get(dest, 0)
            assert n >= 0
            if n:
                out[t] = n
    return out


def code(t):
    return "".join(chr(v + 64) for v in t)


def init(groupname, level, prime):
    global group
    group = groupname
    b.setup(group, prime)
    c.LIMIT[group] = level
    c.ad = lambda name, part: (g.gauge(name, part), 0)


def build(group, level, P, path, tests):
    init(group, level, P)
    if P == 239:
        from rational import Adjoint

        engine = Adjoint(group, P)
    else:
        assert P == 251
        engine = b
    T = diagrams(level, tests)
    d = max(map(sum, T))
    assert d <= level // 2
    dist = {b.I: 0}
    rho = (1,) * b.rank
    for k in range(d // 2):
        for x in list(dist):
            if dist[x] == k:
                u = Counter(y for y, h in engine.steps(x))
                check = {b.sub(a, rho): f for a, f in g.moves(group, b.add(x, rho), 1)}
                assert u == check
                for y in u:
                    dist.setdefault(y, k + 1)
    nodes = sorted(dist, key=lambda x: (dist[x], x))
    n = len(nodes)
    indices = {x: i for i, x in enumerate(nodes)}

    @cache
    def outgoing(a):
        return [
            (u, h)
            for u, h in engine.steps(a)
            if u in dist and dist[u] + dist[a] + 1 <= d
        ]

    with open(path, "w") as f:

        def emit(*args):
            print(*args, file=f)

        emit(d, P, 0, 0, n)
        for i, a in enumerate(nodes):
            emit(i, dist[a], len(outgoing(a)))
            for u, h in outgoing(a):
                m = engine.edge(a, u).shape[1]
                assert m == engine.edge(u, a).shape[1]
                emit(indices[u], h, m, *[int(k == h) for k in range(m)])
        count = 0
        for i, a in enumerate(nodes):
            for j, u in enumerate(nodes):
                if dist[a] + dist[u] + 2 > d:
                    continue
                if b.sub(u, a) not in b.slots:
                    continue
                terms, X, B = engine.exchange(a, u)
                if not terms:
                    continue
                assert list(terms) == [
                    (w, h, k) for w, h in outgoing(a) for t, k in outgoing(w) if t == u
                ]
                emit(i, j, len(terms), B.shape[1], *np.hstack((X, B)).ravel())
                count += 1
        print(group, P, d, n, count, "links", flush=True)
        emit(-1)
        emit(len(T))

        @cache
        def trace(cycles):
            if not cycles:
                return {rho: 1}
            out = Counter()
            for x, m in trace(cycles[1:]).items():
                for w, v in g.moves(group, x, cycles[0]):
                    if (
                        sum(cycles) <= d // 2
                        or b.sub(w, rho) in dist
                        and dist[b.sub(w, rho)] <= d - sum(cycles)
                    ):
                        out[w] += m * v
            return {w: v for w, v in out.items() if v}

        # An Adams operation of length k in the adjoint has support in the
        # actual k-fold product; the distance restriction is therefore exact.
        @cache
        def index(s):
            pairs = []
            for r in c.partitions(s):
                pairs.append(
                    (
                        r,
                        [
                            (indices[b.sub(w, rho)], int(v))
                            for w, v in trace(r).items()
                            if b.sub(w, rho) in dist
                            and dist[b.sub(w, rho)] <= min(s, d - s)
                        ],
                    )
                )
            return pairs

        for t in T:
            r = sum(t)
            mult = [0] * n
            for cycles, entries in index(r):
                a = c.character(t, cycles) * factorial(r) // c.cen(cycles)
                if a:
                    for k, v in entries:
                        mult[k] += a * v
            assert all(x >= 0 and x % factorial(r) == 0 for x in mult)
            mult = [x // factorial(r) for x in mult]
            counts = c.cochains(group, t)
            assert mult[0] == sum(counts[-1])
            emit(len(t), *t, -1, *mult, *(v for pair in counts for v in pair))
            if t in tests:
                print(
                    code(t),
                    max(x for x, y in counts),
                    [x for x, y in counts[-4:]],
                    sum((-1) ** h * x for h, (x, y) in enumerate(counts)),
                    flush=True,
                )
    print("diagrams", len(T))


if __name__ == "__main__":
    group, level, prime, path, *tests = sys.argv[1:]
    selection = (
        singlet(int(tests[0]))
        if tests and tests[0].isdigit()
        else [tuple(ord(a) - 64 for a in q) for q in tests]
    )
    build(group, int(level), int(prime), path, selection)
