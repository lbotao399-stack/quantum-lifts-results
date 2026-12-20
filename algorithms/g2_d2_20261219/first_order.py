"""Ordered one-interaction strips, with all spectator and colour paths."""

from collections import Counter
from functools import cache

import numpy as np

from colour import J, P, ident, inv, local
from field import centre, mm, zeros
from young import (
    contentpath,
    corners,
    dim,
    drop,
    grow,
    layout,
    one,
    packet,
    pull,
    put,
    rest,
    scale,
    single,
    skew,
)


def conj(s):
    return tuple(sum(j > i for j in s) for i in range(s[0])) if s else ()


def vert(s, t):
    return len(s) <= len(t) and all(
        (k - (s[i] if i < len(s) else 0)) in (0, 1) for i, k in enumerate(t)
    )


def horiz(s, t):
    return vert(conj(s), conj(t))


@cache
def strip(s, t, anti):
    if anti:
        return skew(s, t)
    # On transpose the dual angular path becomes the ordinary one with sign twist
    v = skew(conj(s), conj(t))
    return {tuple(conj(t)[i] - 1 for i in y): (e * d % P, 1) for y, (e, d) in v.items()}


def lift2(s, u, t, a, b):
    return {
        l + r: (e * g % P, d * f % P)
        for l, (e, d) in strip(s, u, a).items()
        for r, (g, f) in strip(u, t, b).items()
    }


def apply(s, t, q, ls):
    for b in ls:
        c = Counter()
        for e, x in q.items():
            y = contentpath(s, t, e)
            d = y[b + 1] - y[b]
            a = inv(d)
            c[e] = (c[e] + a * x) % P
            if abs(d) > 1:
                e2 = e[:b] + (e[b + 1], e[b]) + e[b + 2 :]
                c[e2] = (c[e2] + (1 - a) * x) % P
        q = {k: m for k, m in c.items() if m}
    return q


def cross(i, j):
    return tuple(b for r in range(j) for b in reversed(range(r, i + r)))


def coeff(q, tab):
    return sum(q.get(k, 0) * y for k, (x, y) in tab.items()) % P


@cache
def tr1(s, u, t, r, a, b):
    # swap active block a with a vertical tail b
    if a < 0:
        X = lift2(s, u, t, False, True)
        Y = lift2(s, r, t, True, False)
    else:
        X = lift2(s, u, t, True, True)
        Y = lift2(s, r, t, True, True)
    v = apply(s, t, {k: x for k, (x, y) in X.items()}, cross(abs(a), b))
    vrev = apply(s, t, {k: x for k, (x, y) in Y.items()}, cross(b, abs(a)))
    return coeff(v, Y), coeff(vrev, X)


@cache
def cand(r, x, y):
    # x=input shape after tail, y=output after tail
    return tuple(u for u in grow(r, x, 2) if vert(u, x) and horiz(u, y))


@cache
def bridge(T, V, x, y, r, a, w):
    # Input shape T, output V, vertical 3 removed at r, horizontal2 added
    d = rest(T, x, a, w)[0]
    e = rest(V, y, a, w)[0]
    R = zeros(e, d)
    if not e * d:
        return R
    if not w:
        if r == tuple(k - int(i < 3) for i, k in enumerate(T) if k > int(i < 3)):
            R[0, 0] = 1
        return R
    assert w[0] == 2
    for (s, b, k), (E, _) in pull(T, x, a, w, 2).items():
        for (t, c, l), (_, D) in pull(V, y, a, w, 2).items():
            if b != c or k != l:
                continue
            for v in cand(r, s, t):
                h = tr1(r, x, s, v, 3, 2)[0] * tr1(r, y, t, v, -2, 2)[1] % P
                if not h:
                    continue
                f = bridge(T, V, s, t, v, b, w[1:])
                if f.any():
                    R = centre(R + h * mm(D, mm(f, E)))
    return centre(R)


@cache
def cas(b):
    x, y = b
    return 2 * x * x + 6 * x * y + 6 * y * y + 10 * x + 18 * y


@cache
def interaction(a, c):
    p, T, _ = local(a, c)
    A = np.diag(np.array([cas(b) - cas(a) - cas(J) for b, _, _ in p], np.int64))
    K = ((cas(c) - cas(a) - 2 * cas(J)) * ident(len(p)) - A - (T @ A % P) @ T) % P
    assert not ((K @ T - T @ K) % P).any()
    return p, K, T @ K % P


@cache
def ftab(s):
    return sum(ftab(drop(s, i)) for i in corners(s)) if s else 1


@cache
def undo(s, a):
    out = []
    for i in corners(s):
        u = drop(s, i)
        k = ftab(u) * inv(ftab(s)) % P
        J, _, E, _ = one(s, a, i)
        for (b, h), sl in J.items():
            out.append((u, b, h, scale(E[sl], k)))
    return out


@cache
def tailA(s, r, x, w, v):
    # u=s+1; r=s; x=s+(1,2); w=s+1; v=s+2
    return (
        coeff(
            {k: e for k, (e, d) in lift2(s, r, x, True, True).items()},
            strip(s, x, True),
        )
        * coeff(
            {k: e for k, (e, d) in strip(s, v, False).items()},
            lift2(s, w, v, True, True),
        )
        % P
    )


@cache
def tailB1(s, u, x, r):
    # s-(2,2)->x, reorder as s-(1,3)->x
    return coeff(
        {k: e for k, (e, d) in lift2(s, u, x, True, True).items()},
        lift2(s, r, x, True, True),
    )


@cache
def tailB2(s, r, v, y):
    # s-(1,+2)->y, move to s-(1,-2)->y by swapping first two
    return coeff(
        apply(s, y, {k: e for k, (e, d) in lift2(s, r, y, True, False).items()}, (0,)),
        lift2(s, v, y, True, True),
    )


def all0(t, b):
    return (2,) * b


def grouped(d, t, k):
    _, q = layout(t, all0(t, k))
    return {p: d[sl].reshape(n, m) for p, (sl, n, m) in q.items()}


def ungrouped(g, t, k):
    n, q = layout(t, all0(t, k))
    A = zeros(n, 1)
    for p, (sl, d, m) in q.items():
        if p in g:
            A[sl] = centre(g[p]).reshape(-1, 1)
    return A


def area(t):
    return tuple(i - 1 if j < 3 else i for j, i in enumerate(t) if j >= 3 or i > 1)


def nextt(t):
    return area(t) + (2,)


def angle(T, V, n, X):
    # three bare contributions 1+2,2+2 direct,2+2 exchanged
    w = (2,) * n
    cnt = sum(T) - 2 * n
    out = layout(V, w[1:])[1]
    Q = [{}, {}, {}]
    ch = Counter()
    for (s, a), M in X.items():
        if not M.any():
            continue
        for (x, c, j), (E, _) in pull(T, s, a, w, 2).items():
            ME = mm(M, E.T)
            for u, b, i, D0 in undo(s, a):
                if not vert(u, x):
                    continue
                lab, K, H = interaction(b, c)
                ii = lab.index((a, i, j))
                for v in grow(u, V, 1):
                    for y in grow(v, V, 1):
                        if (y, c) not in out or not horiz(u, y):
                            continue
                        h = tailA(u, s, x, v, y)
                        if not h:
                            continue
                        U = bridge(T, V, x, y, u, c, w[1:])
                        if not U.any():
                            continue
                        W = mm(mm(D0, ME), U.T)
                        if not W.any():
                            continue
                        for o, (d, k, l) in enumerate(lab):
                            if not K[o, ii] or not dim(v, d):
                                continue
                            A = mm(single(v, d, y, c, l), mm(single(u, b, v, d, k), W))
                            put(Q[0], (y, c), scale(A, int(K[o, ii]) * h))
                            ch[0] += 1
            if n == 1:
                continue
            for (z, d, l), (F, _) in pull(T, x, c, w[1:], 2).items():
                lab, K, H = interaction(a, d)
                ii = lab.index((c, j, l))
                for r in grow(s, z, 1):
                    if not vert(r, z):
                        continue
                    h = tailB1(s, x, z, r)
                    if not h:
                        continue
                    for y in after(r, V):
                        if not rest(V, y, d, w[2:])[0]:
                            continue
                        U = bridge(T, V, z, y, r, d, w[2:])
                        if not U.any():
                            continue
                        W = mm(ME, mm(U, F).T)
                        if not W.any():
                            continue
                        for v in grow(s, y, 1):
                            if not vert(v, y):
                                continue
                            k = h * tailB2(s, r, v, y) % P
                            if not k:
                                continue
                            for o, (b, i, g) in enumerate(lab):
                                if (v, b) not in out or not K[o, ii] and not H[o, ii]:
                                    continue
                                p = pull(V, v, b, w[1:], 2).get((y, d, g))
                                if p is None:
                                    continue
                                A = mm(single(s, a, v, b, i), mm(W, p[1].T))
                                if K[o, ii]:
                                    put(Q[1], (v, b), scale(A, int(K[o, ii]) * k))
                                    ch[1] += 1
                                if H[o, ii]:
                                    put(Q[2], (v, b), scale(A, int(H[o, ii]) * k))
                                    ch[2] += 1
    print("q1 paths", T, V, n, ch, flush=True)
    return [
        scale(ungrouped(q, V, n - 1), c)
        for q, c in zip(Q, [cnt * n, n * (n - 1) // 2, n * (n - 1) // 2])
    ]


@cache
def after(r, V):
    return tuple(
        sorted({y for v in grow(r, V, 1) for y in grow(v, V, 1) if horiz(r, y)})
    )


def ang(T, n, X, V=None):
    if V is None:
        V = nextt(T)
    return np.hstack(angle(T, V, n, grouped(X, T, n)))


def quantum1(t, n, X):
    Y = ang(t, n, X)
    return mm(Y, centre(np.array([1, -4 * inv(3), -8 * inv(3)])[:, None]))


def actd(t, n, X):
    w = (2,) * n
    v = w[1:]
    d = layout(t, v)[0]
    g = zeros(d, X.shape[1])
    for y, x, k, A, B in packet(t, w, v):
        for i in range(X.shape[1]):
            q = X[x, i].reshape(A.shape[1], B.shape[1])
            if q.any():
                g[y, i] = centre(g[y, i] + scale(mm(mm(A, q), B.T), k).ravel())
    return centre(g)
