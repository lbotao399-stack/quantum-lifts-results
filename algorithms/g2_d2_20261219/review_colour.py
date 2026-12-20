"""Independent colour check. Perform contractions on 14-dimensional adjoint matrices."""

from functools import cache

import numpy as np
from flint import nmod_mat

from colour import Fadj, I, J, high, prev, step, wd, wt
from review_slots import reduce

P = 251


def solve_columns(y):
    a = nmod_mat(y.shape[1], y.shape[0], (y.T % P).ravel().tolist(), P)
    r, n = a.rref()
    assert n == y.shape[1]
    i = (
        np.array(r.entries(), dtype="i")
        .reshape(y.shape[1], -1)
        .astype(bool)
        .argmax(axis=1)
    )
    u = nmod_mat(n, n, (y[i] % P).ravel().tolist(), P).inv()
    return i, np.array(u.entries(), dtype=np.int64).reshape(n, n)


def make_pair(a):
    x = np.zeros((14, 14), dtype=np.int64)
    for u, (v, m) in high(J, a)[0][1].items():
        x[np.ix_(wd[u], wd[v])] = m
    return x


@cache
def native():
    # Choose the invariant inverse metric in the declared path basis.
    # B fixes the bracket transpose, hence mu=1 for this coordinate check.
    up = make_pair(I)
    assert np.array_equal(up, up.T)
    i, r = solve_columns(up)
    g = np.zeros_like(up)
    g[:, i] = r
    assert np.array_equal((up @ g) % P, np.eye(14, dtype=int))
    B = np.zeros((196, 14), np.int64)
    B[:, 0] = make_pair(J).reshape(-1)
    # Generate the graph of the intertwiner by row reduction of lowering orbits.
    blocks = [(np.eye(14, dtype=np.int64)[:, 0], B[:, 0])]
    pos = 0
    while pos < len(blocks):
        v, w = blocks[pos]
        pos += 1
        for L in Fadj:
            u = (L @ v) % P
            if not u.any():
                continue
            x = np.column_stack([a for a, _ in blocks] + [u])
            if nmod_mat(*x.shape, x.ravel().tolist(), P).rank() == x.shape[1]:
                y = w.reshape(14, 14)
                blocks.append((u, ((L @ y + y @ L.T) % P).ravel()))
    V, M = (np.column_stack(a) for a in zip(*blocks))
    i, r = solve_columns(V)
    assert len(i) == 14
    B[:, i] = (M @ r) % P
    for L in Fadj:
        assert not (
            (
                B @ L
                - (
                    np.kron(np.eye(14, dtype=np.int64), L)
                    + np.kron(L, np.eye(14, dtype=np.int64))
                )
                @ B
            )
            % P
        ).any()
    f = ((up @ B.T) % P @ np.kron(g, g)) % P
    cas = (-f @ B) % P
    c = int(cas[0, 0])
    assert c and np.array_equal(cas, c * np.eye(14, dtype=int))
    lam = c * pow(24, -1, P) % P
    f = f.reshape(14, 14, 14)
    assert not ((f + f.transpose(0, 2, 1)) % P).any()
    L = np.einsum("ij,jkl->ikl", g, f) % P
    assert not ((L - L.transpose(1, 2, 0)) % P).any()
    j = np.einsum("rts,sij->rtij", f, f) % P
    assert not ((j + j.transpose(0, 2, 3, 1) + j.transpose(0, 3, 1, 2)) % P).any()
    # One interaction and the full ordered three-input chain, before normalization.
    A = np.einsum("ipx,pq,jqy->ijxy", f, up, f, optimize=True) % P
    U = np.einsum("itx,ut->iux", f, up) % P
    T = np.einsum("jiy,iux->juxy", f, U) % P
    D = np.einsum("vjl,juxy->uvxyl", f, T, optimize=True) % P
    return B, A.reshape(196, 196), D.reshape(196, 2744), lam


@cache
def tree(a, p, d):
    # Expand an entire left-associated colour path with its leftmost weight at the top.
    k = len(p)
    b, h = p[-1]
    if min(d) < 0:
        return np.zeros((14**k, 0), np.int64)
    if d != I:
        R = np.zeros((14**k, len(wt(b, d)[0])), np.int64)
        for i, q in enumerate(prev(d)):
            if min(q) < 0:
                continue
            m = wt(b, d)[3][i]
            if not m.any():
                continue
            F = tree(a, p, q) @ m % P
            for j in range(k):
                f = F.reshape(14**j, 14, -1)
                R += np.einsum("ij,ljk->lik", Fadj[i], f).reshape(R.shape)
        return R % P
    b0 = p[-2][0] if k > 1 else a
    z = np.zeros((14 ** (k - 1), 14), np.int64)
    for x, (y, M) in high(b0, b)[h][1].items():
        if k == 1:
            if x == I:
                z[:, wd[y]] = M
        else:
            z[:, wd[y]] += tree(a, p[:-1], x) @ M
    return z.reshape(-1, 1) % P


@cache
def paths(a, c, k):
    if not k:
        return ((),) if a == c else ()
    return tuple((x,) + p for x in step(a) for p in paths(x[0], c, k - 1))


@cache
def reduced(a, c, kind):
    B, A, D, lam = native()
    k = {"A": 2, "B": 2, "D": 3, "Q0": 1}[kind]
    inp = paths(a, c, k)
    out = paths(a, c, 2)
    if not inp or not out:
        return np.zeros((len(out), len(inp)), np.int8)
    L = np.hstack([tree(a, p, I) for p in out])
    i, r = solve_columns(L)
    C = np.hstack([tree(a, p, I) for p in inp])
    K = {
        "A": A,
        "B": (-4 * A - 8 * A.reshape(14, 14, 196).swapaxes(0, 1).reshape(196, 196))
        * pow(3, -1, P),
        "D": -D,
        "Q0": B,
    }[kind] % P
    T = K @ C % P
    Y = r @ T[i] % P
    assert not ((L @ Y - T) % P).any()
    return reduce(Y)


@cache
def interaction(a, n, kind):
    k = {"A": 2, "B": 2, "D": 3, "Q0": 1}[kind]
    inp = paths(a, I, n)
    out = paths(a, I, n + 2 - k)
    j = {p: i for i, p in enumerate(out)}
    H = np.zeros((len(out), len(inp)), "b")
    for z, p in enumerate(inp):
        c = p[k - 1][0]
        y = paths(a, c, k).index(p[:k])
        for x, q in enumerate(paths(a, c, 2)):
            H[j[q + p[k:]], z] = reduced(a, c, kind)[x, y]
    return H
