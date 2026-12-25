"""Direct three-input ordered fan on the reduced witness."""

from collections import Counter
from functools import cache
from math import comb

import numpy as np

from colour import P, high, inverse, local
from field import centre, mm, zeros
from first_order import (
    after,
    apply,
    area,
    coeff,
    grouped,
    horiz,
    interaction,
    lift2,
    nextt,
    tr1,
    ungrouped,
    vert,
)
from young import layout, pull, put, rest, scale, skew


@cache
def collapse(a, c):
    lab, T, B = local(a, c)
    G = np.array([high(a, d)[i][0] * high(d, c)[j][0] % P for d, i, j in lab], np.int64)
    A = B.T * G % P
    if not len(A):
        return lab, A
    return lab, (inverse(A @ B % P) @ A) % P


@cache
def fan(a, b, c, d, i, j, k):
    # 3 incoming colours. first two exchange a quadratic Casimir then merge the last two
    lab, K, _ = interaction(a, c)
    x = lab.index((b, i, j))
    M = Counter()
    for r, (e, h, l) in enumerate(lab):
        v = int(K[r, x])
        if not v or not high(e, d):
            continue
        paths, B = collapse(e, d)
        u = paths.index((c, l, k))
        for z, w in enumerate(B[:, u]):
            if w:
                M[e, h, z] = (M[e, h, z] + v * int(w)) % P
    return M


@cache
def ti(s, u, v, x):
    # the two exterior triples recombined from pairs
    y = tuple(k + 1 for k in s + (0,) * (3 - len(s)))
    if not vert(s, y) or not vert(y, x):
        return 0
    a = {
        p + q + r: h * k * i % P
        for p, (h, _) in skew(s, u).items()
        for q, (k, _) in skew(u, v).items()
        for r, (i, _) in skew(v, x).items()
    }
    return coeff(a, lift2(s, y, x, True, True))


@cache
def to(s, u, y, v):
    # two equal dotted pairs into distinct outputs
    a = {p: h for p, (h, d) in lift2(s, u, y, False, False).items()}
    return coeff(apply(s, y, a, (1,)), lift2(s, v, y, True, True))


@cache
def pass1(T, V, x, y, a, w, cut):
    n = rest(T, x, a, w)[0]
    m = rest(V, y, a, w)[0]
    Z = zeros(m, n)
    if not m * n:
        return Z
    if not w:
        Z[0, 0] = 1
        return Z
    for (s, b, k), (E, _) in pull(T, x, a, w, 2).items():
        for (t, c, l), (_, D) in pull(V, y, a, w, 2).items():
            if b != c or k != l:
                continue
            if cut:
                if not vert(t, s):
                    continue
                h = tr1(y, x, s, t, 3, 2)[0]
            else:
                if not horiz(s, t):
                    continue
                h = tr1(x, y, t, s, -2, 2)[1]
            if not h:
                continue
            F = pass1(T, V, s, t, b, w[1:], cut)
            if F.any():
                Z = centre(Z + int(h) * mm(D, mm(F, E)))
    return centre(Z)


def add3(s, n):
    assert len(s) <= 3
    return tuple(k + n for k in s + (0,) * (3 - len(s)))


@cache
def inlet(T, s, d, w):
    x = add3(s, 2)
    y = add3(s, 1)
    return mm(
        pass1(area(T), area(area(T)), y, s, d, w, True),
        pass1(T, area(T), x, y, d, w, True),
    )


@cache
def outlet(V, s, f, d, i, j, w):
    R = V[:3]
    V0 = V[:-1]
    m = rest(V, s, f, (2, 2) + w)[0]
    n = rest(R, s, d, w)[0]
    P0 = zeros(m, n)
    if not m * n:
        return P0
    x, i1 = i
    for (v, b, k), (_, E) in pull(V, s, f, (2, 2) + w, 2).items():
        if b != x or k != i1:
            continue
        for (y, c, l), (_, D) in pull(V, v, b, (2,) + w, 2).items():
            if c != d or l != j:
                continue
            for u in after(s, V0):
                if not horiz(u, y) or not rest(V0, u, d, w)[0]:
                    continue
                h = to(s, u, y, v)
                if not h:
                    continue
                H = pass1(R, V0, s, u, d, w, False)
                G = pass1(V0, V, u, y, d, w, False)
                P0 = centre(P0 + int(h) * mm(mm(E, D), mm(G, H)))
    return centre(P0)


def direct(T, n, X):
    assert len(T) == 3
    V = nextt(nextt(T))
    if n < 3:
        return zeros(layout(V, (2,) * (n - 1))[0], 1)
    A = grouped(X, T, n)
    Q = {}
    w = (2,) * (n - 3)
    ns = 0
    for (s, a), M in A.items():
        if not M.any() or not rest(V, s, a, (2, 2) + w)[0]:
            continue
        F = {}
        for (u, b, i), (E, _) in pull(T, s, a, (2, 2, 2) + w, 2).items():
            for (v, c, j), (D, _) in pull(T, u, b, (2, 2) + w, 2).items():
                for (x, d, k), (C, _) in pull(T, v, c, (2,) + w, 2).items():
                    if x != add3(s, 2):
                        continue
                    h = ti(s, u, v, x)
                    if not h:
                        continue
                    U = inlet(T, s, d, w)
                    if not U.any():
                        continue
                    put(F, (b, c, d, i, j, k), scale(mm(mm(U, C), mm(D, E)), h))
        W = {}
        for key, R in F.items():
            d = key[2]
            R = centre(R)
            if not R.any():
                continue
            for (e, h, j), val in fan(a, *key).items():
                if val:
                    put(W, (d, e, h, j), scale(R, val))
        for (d, e, h, j), R in W.items():
            G = outlet(V, s, a, d, (e, h), j, w)
            if not G.any():
                continue
            put(Q, (s, a), mm(M, mm(G, centre(R)).T))
            ns += 1
    print("Q2 projected", T, V, n, ns, flush=True)
    return scale(ungrouped(Q, V, n - 1), comb(n, 3))
