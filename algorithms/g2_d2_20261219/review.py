"""Re-evaluate the witness by full tableau permutations and full adjoint contractions.

The shared inputs are the path coordinate frames and the finite field. The calculation
does not call the sparse split, one-interaction or two-interaction implementations.
"""

from collections import defaultdict
from functools import cache
from math import comb, factorial

import numpy as np

import review_colour as colour
import review_slots as slots
from colour import I, step
from field import ROOT, dir1, mul8
from review_slots import reduce
from young import dim, layout, one, rest

P = 251


@cache
def extensions(s, n, t):
    return slots.paths(s, t, (2,) * n)


@cache
def suffixes(paths):
    r = defaultdict(list)
    for j, p in enumerate(paths):
        r[p[0]].append(j)
    return r


@cache
def unfold(t, s, a, n):
    """Both changes between the compressed coordinate basis and all labelled pairs."""
    u = extensions(s, n, t)
    v = colour.paths(a, I, n)
    if not n:
        assert s == t and a == I
        return (np.ones((1, 1, 1), "b"),) * 2
    k, boxes, e, d = rest(t, s, a, (2,) * n)
    Z = np.zeros((len(u), len(v), k), "b")
    Y = np.zeros_like(Z)
    for (q, c, j), b in boxes.items():
        ta = suffixes(u)[q]
        ca = suffixes(v)[c, j]
        F, G = unfold(t, q, c, n - 1)
        assert F.shape == (len(ta), len(ca), b.stop - b.start)
        if e is not None:
            F = mul8(F.reshape(-1, F.shape[2]), e[b]).reshape(len(ta), len(ca), k)
            G = mul8(G.reshape(-1, G.shape[2]), d[:, b].T).reshape(len(ta), len(ca), k)
            z = slice(None)
        else:
            z = b
        Z[np.ix_(ta, ca) + (z,)] = F
        Y[np.ix_(ta, ca) + (z,)] = G
    if k:
        assert np.array_equal(
            mul8(Y.reshape(-1, k).T, Z.reshape(-1, k)), np.eye(k, dtype="b")
        )
    return Z, Y


@cache
def head(paths, d):
    v = defaultdict(list)
    for i, p in enumerate(paths):
        v[p[:d]].append(i)
    return v


@cache
def dimension(s):
    # Number of tableaux by the hook formula.
    x = factorial(sum(s))
    for i, w in enumerate(s):
        for j in range(w):
            x //= w - j + sum(h > j for h in s[i + 1 :])
    return x


def index(s, t, a, c, j):
    i = next(k for k, h in enumerate(t) if k >= len(s) or h > s[k])
    labels, _, e, d = one(t, c, i)
    return e[labels[a, j]], d[:, labels[a, j]]


def expand(t, blocks, U, s, a, n, single):
    if not single:
        b, m, h = blocks[s, a]
        Z = unfold(t, s, a, n)[0]
        return mul8(U[b].reshape(m, h), Z.reshape(-1, h).T).reshape(m, *Z.shape[:2])
    tabs = slots.paths(s, t, (1,) + (2,) * n)
    cols = colour.paths(a, I, n + 1)
    v = np.zeros((dim(s, a), len(tabs), len(cols)), dtype="b")
    for (u,), i in head(tabs, 1).items():
        for ((c, j),), k in head(cols, 1).items():
            if (u, c) not in blocks:
                continue
            b, m, h = blocks[u, c]
            q = dimension(s) * pow(dimension(u), -1, P) % P
            E, _ = index(s, u, a, c, j)
            X = mul8(E, U[b].reshape(m, h))
            Z = unfold(t, u, c, n)[0]
            B = mul8(reduce(q * X.astype("i")), Z.reshape(-1, h).T)
            v[np.ix_(np.arange(len(v)), i, k)] = B.reshape(len(v), len(i), len(k))
    return v


def project(t, blocks, result, s, a, n, d, M):
    tabs = slots.paths(s, t, (1,) * d + (2,) * n)
    cols = colour.paths(a, I, n + d)
    assert M.shape == (dim(s, a), len(tabs), len(cols))
    for shapes, i in head(tabs, d).items():
        for colours, k in head(cols, d).items():
            u, c = (shapes[-1], colours[-1][0]) if d else (s, a)
            if (u, c) not in blocks:
                continue
            b, m, h = blocks[u, c]
            T = M[np.ix_(np.arange(len(M)), i, k)].reshape(len(M), -1)
            if not T.any():
                continue
            Y = unfold(t, u, c, n)[1]
            X = mul8(T, Y.reshape(-1, h))
            r, z = s, a
            for f, (g, j) in zip(shapes, colours):
                if not dim(f, g):
                    break
                _, D = index(r, f, z, g, j)
                X = mul8(D, X)
                r, z = f, g
            else:
                result[b] += X.reshape(-1, 1).astype("i")


def prefixes(blocks, single):
    if not single:
        return sorted(blocks)
    p = set()
    for s, a in blocks:
        for i, n in enumerate(s):
            if i + 1 < len(s) and s[i + 1] == n:
                continue
            u = slots.subtract(s, i)
            # Adjoint self-duality.
            for b, _ in step(a):
                if dim(u, b):
                    p.add((u, b))
    return sorted(p)


@cache
def split(s, t, n):
    u = (2,) * n
    v = (1, 1) + u[1:]
    L = slots.basis(s, t, u, slots.paths(s, t, u))[0]
    R = slots.basis(s, t, v, slots.paths(s, t, v))[1]
    return mul8(R, L)


def evaluate(T, V, n, U, kind):
    p, source = layout(T, (2,) * n)
    q, target = layout(V, (2,) * (n - 1))
    assert U.shape == (p, 1)
    result = np.zeros((q, 1), "i")
    d = {"Q0": 2, "A": 2, "B": 1, "D": 0}[kind]
    single = kind == "A"
    old = None
    for s, a in prefixes(source, single):
        if s != old:
            slots.reset()
            old = s
        if not slots.paths(s, V, (1,) * d + (2,) * (n - 1)):
            continue
        R = split(s, T, n) if kind == "Q0" else slots.angular(kind, s, T, V)
        if not R.any():
            continue
        Y = colour.interaction(a, n + single, kind)
        if not Y.any():
            continue
        M = expand(T, source, U, s, a, n, single)
        h, m, k = M.shape
        assert (m, k) == (R.shape[1], Y.shape[1])
        # The two projections act on separate axes before compression.
        Z = mul8(M.reshape(-1, k), Y.T).reshape(h, m, -1).transpose(1, 0, 2)
        G = mul8(R, Z.reshape(m, -1)).reshape(len(R), h, len(Y)).transpose(1, 0, 2)
        project(V, target, result, s, a, n - 1, d, G)
    slots.reset()
    unfold.cache_clear()
    lam = colour.native()[-1]
    weight = {
        "A": n * (sum(T) - 2 * n) * 2 * pow(lam, -1, P),
        "B": comb(n, 2) * 2 * pow(lam, -1, P),
        "D": comb(n, 3) * slots.exchange_check() * 4 * pow(lam, -2, P),
        "Q0": n,
    }[kind]
    z = reduce((weight % P) * reduce(result).astype("i"))
    print("independent action", T, V, n, kind, np.count_nonzero(z), flush=True)
    return z


def first(t, v, X):
    a = evaluate(t, v, 5, X, "A")
    b = evaluate(t, v, 5, X, "B")
    return reduce(a.astype("i") + b)


def review():
    S = (6, 6, 6)
    V = (5, 5, 5, 2)
    W = (4, 4, 4, 2, 2)
    with np.load(ROOT / "witness.npz") as f:
        source, correction, tests = f["source"], f["correction"], f["dual_z"]
    assert not evaluate(S, S, 5, source, "Q0").any()
    O = first(S, V, source)
    assert np.array_equal(-O, evaluate(V, V, 5, correction, "Q0"))
    D = evaluate(S, W, 5, source, "D")
    H = first(V, W, correction)
    Z = reduce(H.astype("i") + D)
    assert not evaluate(W, W, 4, Z, "Q0").any()
    assert evaluate(W, W, 4, D, "Q0").any()
    M = tests.astype("int64").T @ np.hstack((D, H, Z)).astype("int64") % 251
    print(
        "independent tests on direct (weighted), indirect, total",
        M.tolist(),
        flush=True,
    )
    assert list(M[0]) == [18, 130, 148]
    # Only here consult the other implementation.
    with np.load(dir1 / "images.npz") as gold:
        assert np.array_equal(gold["first"], O)
        assert np.array_equal(gold["indirect"], H)
        assert np.array_equal(reduce(-34 * gold["direct"].astype("i")), D)
        assert np.array_equal(gold["residual"], Z)
    print("independent split, first and second kernels agree", flush=True)


if __name__ == "__main__":
    review()
