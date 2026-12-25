"""Rational check by constrained lifts and the adjoint action on the inverse trace form."""

from collections import defaultdict
from functools import cache
from flint import fmpq_mat
import numpy as np
from exterior import matrices, plus, minus


def array(m, n, f):
    return fmpq_mat(m, n, [f(i, j) for i in range(m) for j in range(n)])


def identity(n):
    return array(n, n, lambda i, j: int(i == j))


def rows(X, indices):
    return array(len(indices), X.ncols(), lambda i, j: X[indices[i], j])


def pivot(R, k):
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(k)]


def kernel(X):
    R, k = X.rref()
    fixed = pivot(R, k)
    free = [i for i in range(X.ncols()) if i not in fixed]
    V = rows(identity(X.ncols()), free).transpose()
    for u, i in enumerate(fixed):
        for v, j in enumerate(free):
            V[i, v] = -R[u, j]
    assert X * V == 0 * X * V
    return V


def join(L, n):
    return fmpq_mat(sum(t.nrows() for t in L), n, [x for t in L for x in t.entries()])


def solve(X, Y):
    S = X.transpose().rref()
    assert S[1] == X.ncols()
    I = pivot(*S)
    Z = rows(X, I).solve(rows(Y, I))
    assert X * Z == Y
    return Z


class Adjoint:
    def __init__(self, name, prime):
        self.P = prime
        A, coord, W, T = matrices(name)
        r = len(A)
        self.rank = r
        self.A = A
        self.I = (0,) * r
        self.w = W
        self.slots = defaultdict(list)
        self.ids = defaultdict(list)
        for i, u in enumerate(W):
            self.ids[u].append(i)
            for j, v in enumerate(W):
                self.slots[plus(u, v)].append((i, j))
        self.E = [T(i, 1) for i in range(r)]
        n = len(W)
        # Identify simple root vectors and the Cartan in the adjoint representation.
        ad = [None] * n
        for i, u in enumerate(A):
            s = (-1) ** i
            ad[W.index(u)] = s * T(i, 1)
            ad[W.index(minus(u))] = -s * T(i, -1)
            ad[n - r + i] = array(n, n, lambda k, l: -s * W[k][i] * int(k == l))
        for u in sorted(coord, key=lambda x: abs(sum(coord[x]))):
            h = W.index(u)
            if ad[h] is not None:
                continue
            d = 1 if sum(coord[u]) > 0 else -1
            i, v = next(
                (i, plus(u, b, -d)) for i, b in enumerate(A) if plus(u, b, -d) in coord
            )
            L = T(i, d)
            X = ad[W.index(v)]
            ad[h] = (L * X - X * L) / L[h, W.index(v)]
        for i in range(r):
            for d in (-1, 1):
                L = T(i, d)
                for j, M in enumerate(ad):
                    assert L * M - M * L == sum(
                        (L[k, j] * ad[k] for k in range(n) if L[k, j]), 0 * L
                    )

        def pairing(i, j):
            if W[i] != minus(W[j]):
                return 0
            M = ad[i] * ad[j]
            return sum(M[k, k] for k in range(n))

        G = array(n, n, pairing)
        self.ad = ad
        self.co = G.inv()
        Z = fmpq_mat([list(w) for w in W])
        self.metric = (Z.transpose() * Z).inv()
        self.positive = []
        for w in coord:
            if sum(coord[w]) > 0:
                h, k = W.index(w), W.index(minus(w))
                E, F = ad[h], ad[k] / G[h, k]
                self.positive.append((E, F, F * E))

    def reduce(self, X):
        p = self.P
        return np.array(
            [
                int(x.numerator) * pow(int(x.denominator), -1, p) % p
                for x in X.entries()
            ],
            dtype=np.int64,
        ).reshape(X.nrows(), X.ncols())

    @cache
    def single(self, a, c):
        u = plus(c, minus(a))
        ids = self.ids.get(u, [])
        if min(c) < 0 or not ids:
            return fmpq_mat(0, 0)
        e = []
        for i, k in enumerate(a):
            if k > 3:
                continue
            X = self.E[i] ** (k + 1)
            e.append(array(X.nrows(), len(ids), lambda j, h: X[j, ids[h]]))
        return kernel(join(e, len(ids)))

    @cache
    def steps(self, a):
        out = []
        for v in list(self.ids):
            b = plus(a, v)
            out.extend((b, j) for j in range(self.single(a, b).ncols()))
        return tuple(out)

    def edge(self, a, c):
        return self.reduce(self.single(a, c))

    @cache
    def raise_by(self, w, i, n):
        U = self.slots[w]
        v = plus(w, self.A[i])
        V = self.slots[v]
        E = self.E[i]

        def cell(a, b):
            u, t = V[a]
            k, l = U[b]
            return E[u, k] * int(l == t) + E[t, l] * int(u == k)

        M = array(len(V), len(U), cell)
        return M if n == 1 else self.raise_by(v, i, n - 1) * M

    @cache
    def shift(self, w):
        return tuple(
            (fmpq_mat([list(w)]) * fmpq_mat([list(x) for x in self.A]).inv()).entries()
        )

    @cache
    def cas(self, w):
        M = fmpq_mat([list(w)])
        N = fmpq_mat([[x + 2 for x in w]])
        return (M * self.metric * N.transpose())[0, 0]

    @cache
    def constant(self, x):
        S = self.slots[x]
        out = fmpq_mat(len(S), len(S))
        for E, F, H in self.positive:
            for i, (j, k) in enumerate(S):
                for v, (l, m) in enumerate(S):
                    if k == m:
                        out[i, v] -= H[j, l]
                    if F[j, l] and E[k, m]:
                        out[i, v] -= F[j, l] * E[k, m]
        return out

    @cache
    def delta(self, x):
        L = [(self.ad[j] * self.co) for j in self.ids[x]]
        assert all(M == -M.transpose() for M in L)
        S = self.slots[x]
        return array(len(S), len(L), lambda i, j: L[j][S[i]])

    def block(self, a, c):
        x = plus(c, minus(a))
        S = self.slots[x]
        n = len(S)
        paths = [
            (b, i, k)
            for b, i in self.steps(a)
            for k in range(self.single(b, c).ncols())
        ]
        if not paths:
            return [], fmpq_mat(0, 0), fmpq_mat(0, 0)
        Q = self.constant(x) + 0 * identity(n)
        aa = fmpq_mat([list(a)]) * self.metric
        for i, (u, v) in enumerate(S):
            Q[i, i] += sum(aa[0, l] * s for l, s in enumerate(self.w[u]))
        powers = [self.raise_by(x, i, k + 1) for i, k in enumerate(a) if k < 6]
        # Normalize only the top component of each intermediate path.
        V = fmpq_mat(n, len(paths))
        for b in dict.fromkeys(b for b, i, k in paths):
            u = plus(b, minus(a))
            v = plus(c, minus(b))
            ids = [q for q, (w, i, k) in enumerate(paths) if w == b]
            at = [s for s, (i, j) in enumerate(S) if self.w[i] == u]
            allowed = [
                s
                for s, (i, j) in enumerate(S)
                if min(self.shift(plus(u, minus(self.w[i])))) >= 0
            ]
            B, C = self.single(a, b), self.single(b, c)
            eig = (self.cas(b) - self.cas(a) - 1) / 2
            A = join(powers + [Q - eig * identity(n), rows(identity(n), at)], n)
            L = rows(A.transpose(), allowed).transpose()
            Y = fmpq_mat(L.nrows(), len(ids))
            for m, q in enumerate(ids):
                _, i, j = paths[q]
                for l, s in enumerate(at):
                    e, f = S[s]
                    Y[L.nrows() - len(at) + l, m] = (
                        B[self.ids[u].index(e), i] * C[self.ids[v].index(f), j]
                    )
            Z = solve(L, Y)
            for j, q in enumerate(ids):
                for i, s in enumerate(allowed):
                    V[s, q] = Z[i, j]
        T = solve(V, rows(V, [S.index((j, i)) for i, j in S]))
        D = (
            solve(V, self.delta(x) * self.single(a, c))
            if self.single(a, c).ncols()
            else fmpq_mat(len(paths), 0)
        )
        assert T * T == identity(len(paths)) and T * D == -D
        return paths, T, D

    def exchange(self, a, c):
        path, T, D = self.block(a, c)
        return path, self.reduce(T), self.reduce(D)


if __name__ == "__main__":
    for g, n in [("G2", 6), ("F4", 12)]:
        a = Adjoint(g, 239)
        d = {a.I: 0}
        for i in range(n // 2):
            for w in list(d):
                if d[w] == i:
                    for v, t in a.steps(w):
                        d.setdefault(v, i + 1)
        count = 0
        for w in d:
            for v in d:
                if d[w] + d[v] + 2 <= n and plus(v, minus(w)) in a.slots:
                    p, _, _ = a.exchange(w, v)
                    count += bool(p)
        print(g, len(d), count, flush=True)
