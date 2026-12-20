"""Finite-colour and transposed Taylor data. All ordinals are local to one run."""

from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
import importlib.util
import os
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
G = ROOT.parent / "g2_d2_20261219"
A = ROOT.parent / "su_windows_20261220"


def read(name, file, prime=None):
    spec = importlib.util.spec_from_file_location(name, file)
    m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m
    if prime is None:
        spec.loader.exec_module(m)
    else:
        code = file.read_text()
        assert code.count("P = 251") == 1
        exec(
            compile(code.replace("P = 251", f"P = {prime}"), str(file), "exec"),
            m.__dict__,
        )
    return m


def setup(group, level, prime):
    global c, g, b, N, P
    N = 3 if group == "SU3" else "G2"
    P = prime
    assert group in ("G2", "SU3") and prime in (251, 239)
    os.environ["WINDOW_COLOURS"] = "3"
    c = read("typeA", A / "characters.py")
    g = read("typeG", G / "characters.py") if N == "G2" else c
    sys.modules["characters"] = g
    b = read("colour", (G if N == "G2" else A) / "colour.py", prime)
    if N == "G2":
        c.ad = lambda n, k: (g.gauge(n, k), 0)
    c.LIMIT[N] = level


def adjoint_flip():
    F = b.z(b.ncol, b.ncol)
    for d in b.adj:
        sel = b.wd[d]
        if d == b.I:
            F[0, 0] = 1
            continue
        for i, x in enumerate(b.prev(d)):
            if x in b.wd:
                F[:, sel] += b.Fadj[1 - i] @ F[:, b.wd[x]] @ b.adj[d][3][i]
        F[:, sel] %= P
    assert np.array_equal(F @ F % P, b.ident(b.ncol))
    for i in range(2):
        assert not ((F @ b.Fadj[i] - b.Fadj[1 - i] @ F) % P).any()
    return F


@cache
def twining(cycles):
    if not cycles:
        return {0: 1}
    k = cycles[-1]
    out = Counter()
    weights = (
        ((-2, -1), (2, -1)) if k % 2 else ((-2, 1), (-1, 2), (0, 2), (1, 2), (2, 1))
    )
    for u, v in twining(cycles[:-1]).items():
        for x, f in weights:
            out[u + x * k] += f * v
    return out


@cache
def trace_flip(t, k):
    n = sum(t)
    v = 0
    for z in c.partitions(n):
        m = twining(z)
        v += (
            c.character(t, z)
            * (m.get(2 * k, 0) - m.get(2 * k + 4, 0))
            * factorial(n)
            // c.cen(z)
        )
    assert not v % factorial(n)
    return v // factorial(n)


def build(group, level, prime, fold, output):
    setup(group, level, prime)
    assert not fold or N == 3
    d = level // 2
    # Every internal vertex must be reachable from both ends of its path.
    dist = {b.I: 0}
    for k in range(d // 2):
        for x in list(dist):
            if dist[x] == k:
                for y, h in b.step(x):
                    dist.setdefault(y, k + 1)
    nodes = []
    for x in sorted(dist, key=lambda x: (dist[x], x)):
        if not fold:
            nodes.append(((x,), 1))
        elif x == x[::-1]:
            for sign in (1, -1):
                nodes.append(((x,), sign))
        elif x > x[::-1]:
            nodes.append(((x, x[::-1]), 1))
    assert nodes[0] == ((b.I,), 1)
    if fold:
        assert nodes[1] == ((b.I,), -1)
        F = adjoint_flip()
    n = len(nodes)
    labels = list(range(n))
    if prime == 239:
        labels.reverse()

    @cache
    def edge_flip(a, y):
        def M(w, x):
            return np.hstack([b.lead(w, x, i, b.I) for i in range(len(b.high(w, x)))])

        X = F @ M(a, y) % P
        U = M(a[::-1], y[::-1])
        V = b.left(U) @ X % P
        assert np.array_equal(U @ V % P, X)
        return V

    @cache
    def edge(i, j):
        aa, s = nodes[i]
        bb, r = nodes[j]
        paths = [(a, x, l) for a in aa for x in bb for l in range(len(b.high(a, x)))]
        h = len(paths)
        if fold and h:
            V = b.z(h, h)
            for u, (a, x, l) in enumerate(paths):
                M = edge_flip(a, x)
                for m, z in enumerate(M[:, l]):
                    V[paths.index((a[::-1], x[::-1], m)), u] = -s * r * z
            assert np.array_equal(V @ V % P, b.ident(h))
            E = b.ker((V - b.ident(h)) % P)
            assert not ((V @ E - E) % P).any()
        else:
            E = b.ident(h)
        return {pair: E[u] for u, pair in enumerate(paths)}, E.shape[1]

    def flip(i):
        a, s = nodes[i]
        return nodes.index((a, -s)) if fold and len(a) == 1 else i

    def phase(i, a):
        return 1 if nodes[i][0][0] == a else -1

    @cache
    def twist(i, j):
        e, w = edge(i, j)
        if not w or not fold:
            return b.ident(w)
        f, r = edge(flip(i), flip(j))
        assert r == w
        L = np.vstack(list(f.values()))
        R = np.vstack([phase(i, a) * phase(j, x) * u for (a, x, l), u in e.items()])
        M = b.left(L) @ R % P
        assert not ((L @ M - R) % P).any()
        return M

    def local(i, k, paths):
        # Compress the exchange and the bracket after expanding both
        # consecutive edges into the ordinary Chevalley paths.
        h = len(paths)
        A = []
        B = []
        Q = []
        for a in nodes[i][0]:
            for y in nodes[k][0]:
                lab, T, H = b.local(a, y)
                if not lab:
                    continue
                X = b.z(len(lab), h)
                for col, (j, r, s) in enumerate(paths):
                    map1 = edge(i, j)[0]
                    map2 = edge(j, k)[0]
                    for u, (x, v, w) in enumerate(lab):
                        if x in nodes[j][0]:
                            X[u, col] = map1[a, x, v][r] * map2[x, y, w][s] % P
                A.append(X)
                B.append(T @ X % P)
                if H.shape[1]:
                    D = np.vstack([edge(i, k)[0][a, y, l] for l in range(H.shape[1])])
                    Q.append(H @ D % P)
                else:
                    Q.append(b.z(len(lab), edge(i, k)[1]))
        E = np.vstack(A)
        L = b.left(E)
        W = np.hstack([np.vstack(B), np.vstack(Q)])
        M = L @ W % P
        assert np.array_equal(E @ M % P, W)
        assert np.array_equal(M[:, :h] @ M[:, :h] % P, b.ident(h))
        assert not ((M[:, :h] @ M[:, h:] + M[:, h:]) % P).any()
        return M

    def distance(i):
        return dist[nodes[i][0][0]]

    def possible(i, k, l):
        return distance(i) + distance(k) + l <= d

    @cache
    def outgoing(i):
        return tuple(
            (j, h) for j in labels if possible(i, j, 1) for h in range(edge(i, j)[1])
        )

    with open(output, "w") as writer:

        def emit(*x):
            print(*x, file=writer)

        emit(d, P, int(fold), 0 if N == "G2" else 3, n)
        for i in range(n):
            emit(flip(i), distance(i), len(outgoing(i)))
            for j, h in outgoing(i):
                assert edge(i, j)[1] == edge(j, i)[1]
                M = twist(i, j)
                assert np.array_equal(twist(flip(i), flip(j)) @ M % P, b.ident(len(M)))
                emit(j, h, len(M), *M[:, h])
        count = 0
        for i in range(n):
            for k in range(n):
                if not possible(i, k, 2):
                    continue
                paths = [
                    (j, r, s) for j, r in outgoing(i) for v, s in outgoing(j) if v == k
                ]
                if not paths:
                    continue
                M = local(i, k, paths)
                emit(i, k, len(paths), edge(i, k)[1], *M.ravel())
                count += 1
        emit(-1)
        shapes = list(c.diagrams(N))
        emit(len(shapes))
        for t in shapes:
            multiplicities = []
            for i, (weights, sign) in enumerate(nodes):
                a = weights[0]
                if distance(i) > min(sum(t), d - sum(t)):
                    m = 0
                else:
                    m = g.sym(t, tuple(x + 1 for x in a)) if t else int(a == b.I)
                    if fold and len(weights) == 1:
                        m += sign * trace_flip(t, a[0])
                        assert not m % 2
                        m //= 2
                assert m >= 0
                multiplicities.append(m)
            counts = c.cochains(N, t)
            terminal = c.top(3, t) if N == 3 else -1
            emit(len(t), *t, terminal, *multiplicities, *(k for z in counts for k in z))
            assert sum(counts[-1]) == sum(multiplicities[: 1 + fold])
    print(
        "Chevalley frames",
        group,
        level,
        P,
        fold,
        "nodes",
        n,
        "two steps",
        count,
        "diagrams",
        len(shapes),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    group, level, p, fold, path = sys.argv[1:]
    build(group, int(level), int(p), int(fold), path)
