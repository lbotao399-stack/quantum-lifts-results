"""G2 contravariant forms, adjoint paths, exchanges and bracket transpose."""

from collections import Counter
from functools import cache

import numpy as np
from flint import nmod_mat

P = 251
I = (0, 0)
A = ((2, -1), (-3, 2))
J = (0, 1)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def rt(y):
    return (2 * y[0] - 3 * y[1], -y[0] + 2 * y[1])


def invrt(y):
    return (2 * y[0] + 3 * y[1], y[0] + 2 * y[1])


def inv(x):
    return pow(int(x), -1, P)


def ident(m):
    return np.eye(m, dtype=np.int64)


def z(*q):
    return np.zeros(q, dtype=np.int64)


def fm(M):
    return nmod_mat(*M.shape, (M.astype(np.int64) % P).ravel().tolist(), P)


def npmat(m):
    return np.array(m.entries(), np.int64).reshape(m.nrows(), m.ncols())


def inverse(M):
    return npmat(fm(M).inv())


def pivs(M):  # find independent rows
    if not min(M.shape):
        return []
    a, r = fm(M.T).rref()
    return npmat(a)[:r, :].astype(bool).argmax(axis=1).tolist()


def left(M):
    w = pivs(M)
    assert len(w) == M.shape[1], M.shape
    r = z(M.shape[1], M.shape[0])
    r[:, w] = inverse(M[w])
    return r


def ker(M):
    b, n = fm(M).nullspace()
    return npmat(b)[:, :n]


def ranks(Q):
    return fm(Q).rank()


def orthg(G):
    # Nondegenerate symmetric form
    n = len(G)
    V = ident(n)
    for i in range(n):
        v = V[:, i]
        a = v @ G @ v % P
        if not a:
            for j in range(i + 1, n):
                if v @ G @ V[:, j] % P:
                    v[:] = (v + V[:, j]) % P
                    if v @ G @ v % P == 0:
                        v[:] = (v + V[:, j]) % P
                    break
            a = v @ G @ v % P
        assert a
        V[:, i + 1 :] = (
            V[:, i + 1 :] - np.outer(v, ((v @ G @ V[:, i + 1 :]) % P) * inv(a))
        ) % P
    return V


def nexts(w):
    return (w[0] + 1, w[1]), (w[0], w[1] + 1)


def prev(w):
    return (w[0] - 1, w[1]), (w[0], w[1] - 1)


@cache
def weight(a, b):
    if b == I:
        return (ident(1), [z(0, 1)] * 2, [z(1, 0)] * 2, [z(0, 1)] * 2)
    if min(b) < 0:
        return (z(0, 0), [z(0, 0)] * 2, [z(0, 0)] * 2, [z(0, 0)] * 2)
    u, v = [wt(a, c) for c in prev(b)]
    # E_j F_i = F_i E_j + delta H_i
    dims = [len(u[0]), len(v[0])]
    q = []
    for j, out in enumerate((u, v)):
        ls = []
        for i, inp in enumerate((u, v)):
            M = out[2][i] @ inp[1][j]
            if i == j:
                M += ident(dims[i]) * sub(a, rt(prev(b)[i]))[i]
            ls.append(M % P)
        q.append(np.hstack(ls))
    R = np.vstack(q)
    cols = pivs(R.T)
    E = R[:, cols]
    F = left(E) @ R % P
    G = np.vstack((u[0] @ q[0], v[0] @ q[1]))[np.ix_(cols, cols)] % P
    assert np.all(G.T == G) and ranks(G) == len(G)
    T = ident(sum(dims))[:, cols]
    return (
        G,
        [E[: dims[0]], E[dims[0] :]],
        [F[:, : dims[0]], F[:, dims[0] :]],
        [T[: dims[0]], T[dims[0] :]],
    )


@cache
def wt(a, b):
    out = weight(a, b)
    assert len(out[0]) == multiplicity(a, b), (a, b, len(out[0]))
    return out


@cache
def multiplicity(a, b):
    # Independent Kostant check of each contravariant form quotient.
    if min(b) < 0:
        return 0
    rho = add(a, (1, 1))
    tot = 0
    seen = set()
    stack = [(rho, 1)]
    while stack:
        w, s = stack.pop()
        if w in seen:
            continue
        seen.add(w)
        tot += s * kostant(sub(b, invrt(sub(rho, w))))
        for i in (0, 1):
            stack.append((sub(w, tuple(x * w[i] for x in A[i])), -s))
    return tot


@cache
def kostant(b, k=6):
    if min(b) < 0:
        return 0
    if not k:
        return int(b == I)
    root = ((1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (3, 2))[k - 1]
    return kostant(b, k - 1) + kostant(sub(b, root), k)


def order(l=10):
    for n in range(l + 1):
        for i in range(n + 1):
            yield (i, n - i)


adj = {b: wt(J, b) for b in order() if len(wt(J, b)[0])}
assert sum(len(k[0]) for k in adj.values()) == 14
wd = {}
wl = []
for b, q in adj.items():
    wd[b] = list(range(len(wl), len(wl) + len(q[0])))
    wl += [b] * len(q[0])
Fadj = [z(14, 14) for _ in range(2)]
Gadj = z(14, 14)
for b, m in adj.items():
    for i, c in enumerate(prev(b)):
        if c in wd:
            Fadj[i][np.ix_(wd[b], wd[c])] = m[2][i]
    Gadj[np.ix_(wd[b], wd[b])] = m[0]


@cache
def pairs(a, d):
    return [
        (sub(d, b), b) for b in adj if min(sub(d, b)) >= 0 and len(wt(a, sub(d, b))[0])
    ]


@cache
def high(a, b):  # Highest-vector frame in V_a times adjoint
    d = invrt(sub(add(a, J), b))
    if d not in adj:
        return ()
    q = pairs(a, d)
    if not q:
        return ()
    H = []
    for i, c in enumerate(prev(d)):
        if min(c) < 0:
            continue
        for t, u in pairs(a, c):
            ls = []
            for x, y in q:
                G, E, _, _ = wt(a, x)
                g, e, _, _ = wt(J, y)
                if y == u and prev(x)[i] == t:
                    ls.append(np.kron(E[i], ident(len(g))))
                elif x == t and prev(y)[i] == u:
                    ls.append(np.kron(ident(len(G)), e[i]))
                else:
                    ls.append(z(len(wt(a, t)[0]) * len(wd[u]), len(G) * len(g)))
            H.append(np.hstack(ls))
    if H:
        K = ker(np.vstack(H))
    else:
        K = ident(1)
    if K.shape[1] == 0:
        return ()
    am = {}
    G = z(K.shape[1], K.shape[1])
    offset = 0
    for x, y in q:
        w = wt(a, x)[0]
        v = wt(J, y)[0]
        l = len(v) * len(w)
        D = K[offset : offset + l]
        G = (G + D.T @ np.kron(w, v) @ D) % P
        am[x] = y, D.reshape(len(w), len(v), -1)
        offset += l
    V = orthg(G)
    data = []
    for j in range(len(V)):
        data.append(
            (
                int(V[:, j] @ G @ V[:, j] % P),
                {x: (y, M @ V[:, j] % P) for x, (y, M) in am.items()},
            )
        )
    return tuple(data)


@cache
def step(a):
    w = []
    for d in adj:
        b = sub(add(a, J), rt(d))
        if min(b) < 0:
            continue
        for h in range(len(high(a, b))):
            w.append((b, h))
    from characters import moves

    assert Counter(b for b, i in w) == {
        sub(b, (1, 1)): k for b, k in moves("G2", add(a, (1, 1)), 1)
    }
    return tuple(w)


@cache
def edges(n):
    if not n:
        return {I: 1}
    r = Counter()
    for a, m in edges(n - 1).items():
        for b, h in step(a):
            r[b] += m
    return dict(r)


@cache
def lead(a, b, h, d):  # [14,dim(B_d)] first factor in V_a at top
    if min(d) < 0:
        return z(14, 0)
    if d == I:
        c, L = high(a, b)[h][1][I]
        R = z(14, 1)
        R[wd[c], :] = L.T
        return R
    L = wt(b, d)
    return sum(Fadj[i] @ lead(a, b, h, c) @ L[3][i] for i, c in enumerate(prev(d))) % P


@cache
def expand(a, c):
    p = []
    w = []
    for b, h in step(a):
        for f in range(len(high(b, c))):
            r = z(14, 14)
            for d, (v, M) in high(b, c)[f][1].items():
                r[:, wd[v]] += lead(a, b, h, d) @ M
            w.append(r.ravel() % P)
            p.append((b, h, f))
    if not w:
        return [], z(196, 0), z(0, 196)
    v = np.array(w).T
    L = left(v)
    return p, v, L


@cache
def descent(d):
    if d == I:
        return top_bracket()
    if min(d) < 0:
        return z(196, 0)
    out = z(196, len(wt(J, d)[0]))
    for i, c in enumerate(prev(d)):
        a = descent(c)
        out += (
            (np.kron(ident(14), Fadj[i]) + np.kron(Fadj[i], ident(14)))
            @ a
            @ wt(J, d)[3][i]
        )
    return out % P


@cache
def top_bracket():
    C = z(14, 14)
    for u, (v, M) in high(J, J)[0][1].items():
        C[np.ix_(wd[u], wd[v])] = M
    assert not ((C.T + C) % P).any()
    return C.reshape(196, 1)


@cache
def bra():
    W = z(196, 14)
    for b, bits in wd.items():
        W[:, bits] = descent(b)
    return W


@cache
def local(a, c):
    p, R, L = expand(a, c)
    W = R.reshape(14, 14, -1).transpose(1, 0, 2).reshape(196, -1) if p else R
    T = L @ W % P
    assert not ((R @ T - W) % P).any()
    G = np.array([high(a, b)[i][0] * high(b, c)[j][0] % P for b, i, j in p], np.int64)
    assert not ((G[:, None] * T - T.T * G[None, :]) % P).any()
    B0 = (
        np.hstack([lead(a, c, i, I) for i in range(len(high(a, c)))])
        if high(a, c)
        else z(14, 0)
    )
    B = bra() @ B0 % P
    D = L @ B % P
    assert not ((R @ D - B) % P).any()
    return tuple(p), T, D
