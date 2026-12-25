"""Filtered elimination of the full cochain differential and its transpose."""

from functools import cache
from ctypes import c_int, c_void_p

import numpy as np

from field import centre, con, dir1, invf, mm, mul8, rr, decl
from colour import moves, P
from linear import comp, ix, sortedpivot
from young import qlinks, packet, whole, edges, high, dim
import young


def pathw(t, a):
    return dir1 / (
        "p" + "".join(chr(v + 64) for v in t) + "_" + "_".join(map(str, a)) + ".npz"
    )


@cache
def pathidx(s, b):
    off = 0
    data = {}
    for a, m in sorted(moves(b, 1)):
        if a not in edges(sum(s)):
            continue
        d = dim(s, a)
        if not d:
            continue
        assert m == len(high(a, b))
        for j in range(m):
            data[a, j] = slice(off, off + d)
            off += d
    return off, data


# The prefix cache is per group. Index only the possible incoming colour edges.
young.pathw = pathw
young.pathidx = pathidx


def empty(m, n):
    return np.zeros((m, n), "b")


def it(n):
    return np.eye(n, dtype="b")


def rct(a, b):
    return ((a.astype("i") + b + P // 2) % P - P // 2).astype("b")


class Fac:
    # LU with inverted pivot blocks. a is consumed.
    def __init__(self, a, q=1536):
        self.m = m = len(a)
        self.n = n = a.shape[1]
        self.stages = []
        r = np.arange(m, dtype="i")
        c = np.arange(n, dtype="i")
        rx = []
        cx = []
        if min(m, n) > q:
            rng = np.random.default_rng(317 * m + 433 * n)
            i = rng.permutation(m)
            j = rng.permutation(n)
            a = ix(a, i, j)
            r = r[i]
            c = c[j]
        while min(a.shape):
            l = q
            u, v = a.shape
            if max(u, v) < 193:
                _, i, j = rr(con(a), all=False, free=True)
                if not len(i):
                    break
                B = invf(con(ix(a, i, j))).astype("b")
            else:
                i, j, B = sortedpivot(a[: l + 6, :l])
                if len(i) < min(50, min(u, v) // 3) or not len(i):
                    if not a.any():
                        break
                    # locate independent rows and columns, even in a sparse zero corner
                    _, i, j = rr(con(a), all=False, free=True)
                    i = i[:l]
                    j = j[:l]
                    assert len(i)
                    B = invf(con(ix(a, i, j))).astype("b")
            assert np.array_equal(mul8(B, ix(a, i, j)), it(len(i)))
            rem = comp(u, i)
            other = comp(v, j)
            L = ix(a, rem, j)
            Q = mul8(B, ix(a, i, other))
            D = ix(a, rem, other)
            mul8(L, Q, D, -1)
            self.stages.append((r[i], c[j], r[rem], c[other], B, L, Q))
            rx.append(r[i])
            cx.append(c[j])
            r = r[rem]
            c = c[other]
            a = D
        self.x = np.concatenate(rx) if rx else r[:0]
        self.y = np.concatenate(cx) if cx else c[:0]
        self.R = r
        self.C = c

    def ker(self):
        k = len(self.C)
        W = empty(self.n, k)
        if not k:
            return W
        W[self.C] = it(k)
        for x, y, r, c, B, L, Q in reversed(self.stages):
            W[y] = -mul8(Q, W[c])
        return W

    def dual(self, b, Q):
        # b dual seed on nonpivot rows; Q prescribed values on pivot columns, in y order
        X = b.copy()
        d = empty(self.n, Q.shape[1])
        d[self.y] = Q
        for x, y, r, c, B, L, U in self.stages:
            d[c] = mul8(U.T, d[y], d[c], -1)
        for x, y, r, c, B, L, U in reversed(self.stages):
            X[x] = mul8(B.T, mul8(L.T, X[r], d[y], -1))
        return X


write = decl("writeblock", None, [c_int] * 7 + [c_void_p] * 4)


def fill(t, w, l, S, X):
    # X is a view on the desired columns. S is a sorted set.
    if not len(S) or not len(X):
        return
    for y, x, k, A, B in packet(t, w, l):
        if not k:
            continue
        p, r = np.searchsorted(S, [x.start, x.stop])
        if p == r:
            continue
        C = X[y, p:r]
        i = np.ascontiguousarray(S[p:r] - x.start, dtype="i")
        a, b = [np.ascontiguousarray(z, dtype="b") for z in (A, B)]
        write(
            *A.shape,
            *B.shape,
            r - p,
            C.strides[0],
            int(k),
            a.ctypes.data,
            b.ctypes.data,
            i.ctypes.data,
            C.ctypes.data,
        )


def cost(w):
    return tuple(reversed(w))


def maplayout(t, y):
    d = whole(t, y)[1]
    return {k: s.stop - s.start for k, s in d.items()}


class Bundle:
    def __init__(self, t, y, old=None):
        if old is None:
            old = {}
        self.domain = D = maplayout(t, y)
        self.image = R = maplayout(t, y + 1)

        Z = {}  # from future rows to contributions of live columns
        h = 0
        lc = []
        op = []
        Piv = {}
        fresh = {w: comp(n, old.get(w, [])) for w, n in D.items()}
        ready = {w: set(qlinks(w)).intersection(R) for w in D}
        for l in sorted(R, key=cost, reverse=True):
            # introduce columns at first incidence
            add = {w: i for w, i in fresh.items() if l in ready[w]}
            for w in add:
                del fresh[w]
            lab = lc + [(w, i) for w, L in add.items() for i in L]
            T = {l}
            for w in add:
                T.update(ready[w])
            for a in T:
                if a in Z and len(lab) == h:
                    continue
                W = empty(R[a], len(lab))
                if a in Z:
                    W[:, :h] = Z.pop(a)
                z = h
                for w, S in add.items():
                    if a in ready[w]:
                        fill(t, w, a, S, W[:, z : z + len(S)])
                    z += len(S)
                Z[a] = W
            A = Z.pop(l)
            F = Fac(A)
            Piv[l] = F.x
            # Save Q on the eliminated pivot columns in every later row.
            below = {}
            K = F.ker()
            nr = len(F.C)
            for a, M in tuple(Z.items()):
                if M.shape[1] < len(lab):
                    assert M.shape[1] == h
                    J = np.where(F.y < h)[0]
                    if len(J):
                        below[a] = (J, M[:, F.y[J]])
                    Z[a] = mul8(M, K[:h])
                else:
                    L = M[:, F.y]
                    if L.any():
                        below[a] = None, L
                    Z[a] = mul8(M, K)
                if not Z[a].any():
                    del Z[a]
            del A
            op.append((l, F, below, K, lab, h))
            lc = [lab[i] for i in F.C]
            h = nr
        self.lc = lc + [(w, i) for w, L in fresh.items() for i in L]
        self.h = len(self.lc)
        self.piv = Piv
        self.ops = op
        self.rk = sum(map(len, Piv.values()))
        assert sum(D.values()) == self.h + self.rk + sum(map(len, old.values()))

    def right(self):
        V = {w: empty(n, self.h) for w, n in self.domain.items()}
        for j, (w, i) in enumerate(self.lc):
            V[w][i, j] = 1
        G = it(self.h)
        for l, F, B, K, L, h in self.ops[::-1]:
            G = mul8(K, G[: K.shape[1]])
            for j in range(h, len(L)):
                w, i = L[j]
                V[w][i] = G[j]
            G = G[:h]
        return V

    def left(self, C):
        # Solve for annihilation of all pivot columns
        V = {w: empty(n, len(C)) for w, n in self.image.items()}
        for j, (w, i) in enumerate(C):
            V[w][i, j] = 1
        for l, F, B, K, L, h in self.ops[::-1]:
            q = empty(len(F.y), len(C))
            for a, (J, M) in B.items():
                if J is None:
                    mul8(M.T, V[a], q, -1)
                else:
                    q[J] = mul8(M.T, V[a], q[J], -1)
            V[l] = F.dual(V[l], q)
        return V

    def thin(self):
        self.ops = [(l, F, B, None, None, h) for l, F, B, K, L, h in self.ops]


def direct(t, y, V):
    d = maplayout(t, y + 1)
    m = next(iter(V.values())).shape[1]
    W = {a: empty(k, m) for a, k in d.items()}
    for w, v in V.items():
        if not v.any():
            continue
        for l in qlinks(w):
            if l not in W:
                continue
            for a, b, k, A, B in packet(t, w, l):
                if not v[b].any():
                    continue
                n = mm(A, con(v[b]).reshape(A.shape[1], -1))
                x = n.reshape(len(A), B.shape[1], -1).transpose(1, 0, 2)
                q = (
                    mm(B, x.reshape(len(x), -1))
                    .reshape(len(B), len(A), -1)
                    .transpose(1, 0, 2)
                )
                W[l][a] = rct(W[l][a], int(k) * q.astype("i").reshape(-1, m))
    return W


def pairH(L, R):
    c = sum(len(y) > 0 for y in L.values())
    assert c > 0
    return centre(sum(con(mul8(U.T, R[w])) for w, U in L.items()))


def compressed_left(old, k, seed):
    # One output signature of the penultimate computed map, the single pair.
    assert list(old.image) == [(2,)]
    ((l, F, B, _, _, _),) = old.ops
    assert not B
    a = np.random.default_rng(seed).integers(-125, 126, (F.m, k + 4), dtype="b")
    a[F.x] = 0
    return {l: F.dual(a, empty(len(F.y), k + 4))}


def transpose(t, y, V):
    D = maplayout(t, y)
    m = next(iter(V.values())).shape[1]
    W = {w: empty(k, m) for w, k in D.items()}
    for w in D:
        for l in qlinks(w):
            if l not in V:
                continue
            for a, b, k, A, B in packet(t, w, l):
                if not V[l][a].any():
                    continue
                z = V[l][a].reshape(len(A), len(B), m)
                n = mm(B.T, z.transpose(1, 0, 2).reshape(len(B), -1))
                x = n.reshape(B.shape[1], len(A), m).transpose(1, 0, 2)
                u = mm(A.T, x.reshape(len(A), -1))
                W[w][b] = rct(W[w][b], int(k) * u.astype("i").reshape(-1, m))
    return W
