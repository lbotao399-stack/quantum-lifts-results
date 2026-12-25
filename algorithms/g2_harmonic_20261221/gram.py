"""Free Wick form in the signed colour and Taylor frames of the singlet."""

from collections import Counter
from functools import cache
from math import factorial
import numpy as np

from blocks import S, parse
from colour import P, high, inv
from field import eye, mm, rank, zeros
from first_order import undo
from young import corners, drop, layout, one, rest, skew, scale


@cache
def tableaux(t):
    if not t:
        return 1
    return sum(tableaux(drop(t, j)) for j in corners(t))


@cache
def path(s, steps):
    """Relative norm of an extension of a standard tableau."""
    t = list(s) + [0] * (max(steps, default=-1) + 1 - len(s))
    v = 1
    for i in steps:
        c = t[i] - i
        for j in range(i + 1, len(t)):
            for pos in range(t[j]):
                d = c - (pos - j)
                assert d > 1
                v = v * (d - 1) * inv(d + 1) % P
        t[i] += 1
    return v


@cache
def strip(s, t):
    v = skew(s, t)
    g = sum(path(s, w) * e * e for w, (e, d) in v.items()) % P
    assert g
    for w, (e, d) in v.items():
        assert (path(s, w) * e - g * d) % P == 0
    return g


def compress(E, D, G):
    if E is None:
        return G
    M = mm(E.T, G)
    W = mm(M, E)
    assert np.array_equal(M, mm(W, D))
    assert np.array_equal(W, W.T)
    return W


@cache
def prefix(t, b):
    if not t:
        return eye(1)
    W = None
    for i in corners(t):
        s = drop(t, i)
        ind, n, E, D = one(t, b, i)
        G = zeros(n, n)
        for (a, j), sl in ind.items():
            G[sl, sl] = scale(prefix(s, a), high(a, b)[j][0])
        # The frame is coinvariant. Symmetrically separating one
        # single carries the dimension ratio f(parent)/f(child).
        z = path(s, (i,)) * tableaux(s) * inv(tableaux(t)) % P
        V = scale(compress(E, D, G), z)
        # Multiplication by a single is D. Its adjoint on labelled
        # slots is precisely the separation used in first_order.undo.
        adjoints = {(u, a, j): M for u, a, j, M in undo(t, b)}
        for (a, j), sl in ind.items():
            assert np.array_equal(
                mm(V, D[:, sl]),
                scale(mm(adjoints[s, a, j].T, G[sl, sl]), path(s, (i,))),
            )
        if W is None:
            W = V
        else:
            assert np.array_equal(V, W), (t, b, i)
    assert rank(W) == len(W)
    return W


@cache
def suffix(t, s, a, w):
    if not w:
        return eye(1)
    n, ind, E, D = rest(t, s, a, w)
    assert n
    k = sum(j.stop - j.start for j in ind.values())
    G = zeros(k, k)
    for (u, b, i), sl in ind.items():
        factor = strip(s, u) * high(a, b)[i][0] % P
        G[sl, sl] = scale(suffix(t, u, b, w[1:]), factor)
    V = compress(E, D, G)
    assert rank(V) == n
    return V


def factors(x):
    w = parse(x)
    g = factorial(sum(S) - sum(w))
    for k, h in Counter(w).items():
        g *= factorial(h) * (factorial(k) * factorial(k - 1)) ** h
    n, ind = layout(S, w)
    for (s, a), (sl, p, q) in ind.items():
        A = prefix(s, a)
        B = suffix(S, s, a, w)
        assert sl.stop - sl.start == p * q and A.shape == (p, p) and B.shape == (q, q)
        yield sl, A.astype("b"), scale(B, g % P).astype("b")
