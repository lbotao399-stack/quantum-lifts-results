"""Chevalley adjoint only and its contravariant form."""

import os
from functools import cache
from collections import Counter

from flint import fmpz_mat, nmod_mat
import numpy as np

kind = os.environ["ROOTS"]
P = int(os.environ.get("PRIME", "251"))
assert P in (239, 251)
assert kind in ("F4", "G2", "B3", "B4", "C2", "C3", "C4", "D4", "A3", "A4")
R = int(kind[1])
A = [[2 * (i == j) - int(abs(i - j) == 1) for j in range(R)] for i in range(R)]
length = [1] * R
if kind[0] == "D":
    A[-2][-1] = A[-1][-2] = 0
    A[-1][-3] = A[-3][-1] = -1
if kind == "F4":
    A[1][2] = -2
    length = [2, 2, 1, 1]
if kind == "G2":
    A[1][0] = -3
    length = [1, 3]
if kind[0] == "B":
    A[-2][-1] = -2
    length = [2] * (R - 1) + [1]
if kind[0] == "C":
    A[-1][-2] = -2
    length[-1] = 2
A = tuple(map(tuple, A))
roots = set(A)
q = list(A)
while q:
    a = q.pop()
    for k, r in enumerate(A):
        x = tuple(y - a[k] * z for y, z in zip(a, r))
        if x not in roots:
            roots.add(x)
            q.append(x)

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


positive = sorted(
    [invrt(r) for r in roots if min(invrt(r)) >= 0], key=lambda t: (sum(t), t)
)
J = rt(positive[-1])
assert len(positive) * 2 == len(roots)
assert min(J) >= 0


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
    parents = [weight(a, c) for c in prev(b)]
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


adj = {b: weight(J, b) for b in order() if len(weight(J, b)[0])}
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


assert all(
    len(indices) == (R if rt(depth) == J else 1) for depth, indices in wd.items()
)
