"""Chevalley frames for traceless N by N colours, N=3 or 4."""

import os
from functools import cache
from collections import Counter
from itertools import permutations
from flint import fmpz_mat, nmod_mat
import numpy as np

N = int(os.environ["WINDOW_COLOURS"])
assert N in (3, 4)
P = 251
R = N - 1
A = tuple(
    tuple(2 if i == j else -int(abs(i - j) == 1) for j in range(R)) for i in range(R)
)
roots = set(A)
q = list(A)
while q:
    a = q.pop()
    for k, r in enumerate(A):
        x = tuple(y - a[k] * z for y, z in zip(a, r))
        if x not in roots:
            roots.add(x)
            q.append(x)

J = (1,) + (0,) * (N - 3) + (1,)
I = (0,) * R
ncol = len(roots) + R


def add(a, b):
    return tuple(i + j for i, j in zip(a, b))


def sub(a, b):
    return tuple(i - j for i, j in zip(a, b))


def rt(v):
    return tuple(sum(v[i] * A[i][j] for i in range(R)) for j in range(R))


Am = fmpz_mat([list(a) for a in A])
nu = int(Am.det())
Ai = (Am.inv() * nu).tolist()
Ai = tuple(tuple(int(a) for a in r) for r in Ai)


def invrt(v):
    b = tuple(sum(v[i] * Ai[i][j] for i in range(R)) for j in range(R))
    return tuple(i // nu for i in b) if all(i % nu == 0 for i in b) else (-1,) * R


steps = tuple(tuple(int(i == j) for i in range(R)) for j in range(R))


@cache
def prev(b):
    return tuple(sub(b, s) for s in steps)


@cache
def moves(w, k):
    a = Counter({w: R})
    for r in roots:
        x = tuple(i + k * j for i, j in zip(w, r))
        sg = 1
        while min(x) < 0:
            i = x.index(min(x))
            x = tuple(u - (x[i] + 1) * v for u, v in zip(x, A[i]))
            sg = -sg
            if -1 in x:
                break
        if min(x) >= 0:
            a[x] += sg
    return tuple((x, m) for x, m in a.items() if m)


positive = tuple(
    tuple(int(i <= k < j) for k in range(R)) for i in range(R) for j in range(i + 1, N)
)


@cache
def kostant(b, k=len(positive)):
    if min(b) < 0:
        return 0
    if not k:
        return int(not any(b))
    return kostant(b, k - 1) + kostant(sub(b, positive[k - 1]), k)


@cache
def orbit(a):
    z = tuple(sum(i + 1 for i in a[k:]) for k in range(N))
    out = []
    for p in permutations(range(N)):
        sign = (-1) ** sum(p[i] > j for i in range(N) for j in p[i + 1 :])
        diff = tuple(sum(z[i] - z[p[i]] for i in range(k + 1)) for k in range(R))
        out.append((diff, sign))
    return out


@cache
def wt(a, b):
    w = weight(a, b)
    assert len(w[0]) == sum(sign * kostant(sub(b, d)) for d, sign in orbit(a))
    return w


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


@cache
def weight(a, b):
    if b == I:
        return (ident(1), [z(0, 1)] * len(I), [z(1, 0)] * len(I), [z(0, 1)] * len(I))
    if min(b) < 0:
        return (z(0, 0), [z(0, 0)] * len(I), [z(0, 0)] * len(I), [z(0, 0)] * len(I))
    parents = [wt(a, c) for c in prev(b)]
    # E_j F_i = F_i E_j + delta H_i
    dims = [len(y[0]) for y in parents]
    q = []
    for j, out in enumerate(parents):
        ls = []
        for i, inp in enumerate(parents):
            M = out[2][i] @ inp[1][j]
            if i == j:
                M += ident(dims[i]) * sub(a, rt(prev(b)[i]))[i]
            ls.append(M % P)
        q.append(np.hstack(ls))
    R = np.vstack(q)
    cols = pivs(R.T)
    E = R[:, cols]
    F = left(E) @ R % P
    G = np.vstack([v[0] @ q[i] for i, v in enumerate(parents)])[np.ix_(cols, cols)] % P
    assert np.all(G.T == G) and ranks(G) == len(G)
    T = ident(sum(dims))[:, cols]
    idx = np.cumsum(dims)[:-1]
    return (G, np.split(E, idx), np.split(F, idx, axis=1), np.split(T, idx))


def order():
    return sorted(
        [I] + [invrt(sub(J, j)) for j in roots if j != J] + [invrt(J)],
        key=lambda a: (sum(a), a),
    )


adj = {b: wt(J, b) for b in order() if len(wt(J, b)[0])}
assert sum(len(k[0]) for k in adj.values()) == ncol
wd = {}
wl = []
for b, q in adj.items():
    wd[b] = list(range(len(wl), len(wl) + len(q[0])))
    wl += [b] * len(q[0])
Fadj = [z(ncol, ncol) for _ in range(len(I))]
Gadj = z(ncol, ncol)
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
    assert Counter(b for b, h in w) == dict(moves(a, 1))
    return tuple(w)


@cache
def edges(n):
    if not n:
        return {I: 1}
    r = Counter()
    for a, m in edges(n - 1).items():
        for b, h in moves(a, 1):
            r[b] += m * h
    return dict(r)


@cache
def lead(a, b, h, d):  # [ncol,dim(B_d)] first factor in V_a at top
    if min(d) < 0:
        return z(ncol, 0)
    if d == I:
        c, L = high(a, b)[h][1][I]
        R = z(ncol, 1)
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
            r = z(ncol, ncol)
            for d, (v, M) in high(b, c)[f][1].items():
                r[:, wd[v]] += lead(a, b, h, d) @ M
            w.append(r.ravel() % P)
            p.append((b, h, f))
    if not w:
        return [], z((ncol * ncol), 0), z(0, (ncol * ncol))
    v = np.array(w).T
    L = left(v)
    return p, v, L


@cache
def descent(d):
    if d == I:
        return direct
    if min(d) < 0:
        return z((ncol * ncol), 0)
    out = z((ncol * ncol), len(wt(J, d)[0]))
    for i, c in enumerate(prev(d)):
        a = descent(c)
        out += (
            (np.kron(ident(ncol), Fadj[i]) + np.kron(Fadj[i], ident(ncol)))
            @ a
            @ wt(J, d)[3][i]
        )
    return out % P


@cache
def bra():
    cols = []
    for _, f in high(J, J):
        U = z(ncol, ncol)
        for u, (v, M) in f.items():
            U[np.ix_(wd[u], wd[v])] = M
        cols.append(U)
    v = ker(np.array([(w.T + w).ravel() for w in cols]).T)
    assert v.shape[1] == 1
    C = sum(w * x for w, x in zip(cols, v[:, 0])) % P
    assert not ((C.T + C) % P).any()
    global direct
    direct = C.reshape((ncol * ncol), 1)
    W = z((ncol * ncol), ncol)
    for b, bits in wd.items():
        W[:, bits] = descent(b)
    return W


@cache
def local(a, c):
    p, R, L = expand(a, c)
    W = (
        R.reshape(ncol, ncol, -1).transpose(1, 0, 2).reshape((ncol * ncol), -1)
        if p
        else R
    )
    T = L @ W % P
    assert not ((R @ T - W) % P).any()
    Gn = np.array([high(a, b)[i][0] * high(b, c)[j][0] % P for b, i, j in p], np.int64)
    assert not ((Gn[:, None] * T - T.T * Gn[None, :]) % P).any()
    B0 = (
        np.hstack([lead(a, c, i, I) for i in range(len(high(a, c)))])
        if high(a, c)
        else z(ncol, 0)
    )
    B = bra() @ B0 % P
    D = L @ B % P
    assert not ((R @ D - B) % P).any()
    return tuple(p), T, D
