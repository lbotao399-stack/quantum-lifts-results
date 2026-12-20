"""Indexed minors, exact Schur elimination and solves modulo 251."""

from tempfile import TemporaryDirectory

import numpy as np

from field import ROOT, Kernel, con, dir1, invf, mul8, rr


def comp(v, rows):
    u = np.ones(v, bool)
    u[rows] = False
    return np.where(u)[0].astype(np.int32)


def ix(a, u, v):
    return a[np.ix_(u, v)]


def skel(a):
    m, n = a.shape
    if not m * n or not a.any():
        return np.empty(0, "i"), np.empty(0, "i"), np.empty((0, 0), "b")
    if min(m, n) <= 360:
        _, x, y = rr(con(a), all=False, free=True)
        return x, y, invf(con(ix(a, x, y))).astype("b")
    l = min(m, n) // 2
    r, c, B = skel(a[:l, :l])
    if not len(c):
        # Exceptional zero leading submatrix
        _, x, y = rr(con(a), all=False, free=True)
        return x, y, invf(con(ix(a, x, y))).astype("b")
    u, v = comp(m, r), comp(n, c)
    L = mul8(ix(a, u, c), B)
    T = ix(a, r, v)
    S = mul8(L, T, ix(a, u, v), -1)
    q, w, D = skel(S)
    if not len(q):
        return r, c, B
    H = mul8(B, T[:, w])
    V = L[q]
    G = mul8(H, D)
    F = mul8(D, V)
    return np.r_[r, u[q]], np.r_[c, v[w]], np.block([[mul8(G, V, B), -G], [-F, D]])


def sortedpivot(a):
    x, y, b = skel(a)
    i = x.argsort()
    j = y.argsort()
    return x[i], y[j], ix(b, j, i)


def take(d, f, E, m, subset):
    A = np.memmap(d / (f + ".bin"), mode="r", dtype="b", shape=(len(E), m))
    X = np.searchsorted(E, subset)
    assert (E[X] == subset).all()
    return A[X]


def stream(d, f, E, m, subset, q, k):
    A = np.memmap(d / (f + ".bin"), mode="r", dtype="b", shape=(len(E), m))
    X = np.searchsorted(E, subset)
    assert (E[X] == subset).all()
    for j in range(0, len(X), 12288):
        h = X[j : j + 12288]
        mul8(A[h], q, k[j : j + len(h)], -1)


def indices(key):
    with np.load(ROOT / "minors.npz") as f:
        cuts = np.cumsum(f[key + "__length"])[:-1]
        rows, cols = [
            [np.cumsum(a, dtype=np.int32) for a in np.split(f[key + "__" + k], cuts)]
            for k in ("row", "col")
        ]
    return list(zip(rows, cols))


class Minor:
    """Verify just the indicated minor. Free positions in a solve stay zero."""

    def __init__(self, key, file, d):
        self.M = Kernel(file)
        self.d = d
        self.frames = []
        self.ach = 0
        self.profile = indices(key)
        self.R, self.C = [np.sort(np.concatenate(ls)) for ls in zip(*self.profile)]
        for v, n in ((self.R, self.M.m), (self.C, self.M.n)):
            assert v[0] >= 0 and v[-1] < n and (np.diff(v) > 0).all()

    def record(self, x, y, R, C):
        self.frames.append((x, y, R, C))
        self.R, self.C = R, C
        self.ach += len(x)

    def schur(self, I, J):
        A = self.M.at(I, J)
        for i, (x, y, r, c) in enumerate(self.frames):
            L = take(self.d, "l%d" % i, r, len(x), I)
            U = take(self.d, "u%d" % i, c, len(x), J)
            mul8(L, U.T, A, -1)
        return A

    def factor(self):
        for x, y in self.profile:
            no = len(self.frames)
            a = len(x)
            A = self.schur(x, y)
            i, j, B = sortedpivot(A)
            assert (
                len(i) == a
                and len(j) == a
                and np.array_equal(mul8(B, A), np.eye(a, dtype="b"))
            )
            R = np.setdiff1d(self.R, x, assume_unique=True)
            C = np.setdiff1d(self.C, y, assume_unique=True)
            for sign, rows, cols, output in [("l", R, y, "u"), ("u", x, C, "l")]:
                N = self.M.at(rows, cols)
                if sign == "u":
                    N = np.ascontiguousarray(N.T)
                for g, (v, w, s, h) in enumerate(self.frames):
                    base = s if sign == "l" else h
                    rhs = h if sign == "l" else s
                    coef = take(
                        self.d, output + str(g), rhs, len(v), y if sign == "l" else x
                    )
                    stream(
                        self.d,
                        sign + str(g),
                        base,
                        len(v),
                        R if sign == "l" else C,
                        np.ascontiguousarray(coef.T),
                        N,
                    )
                if sign == "u":
                    for k in range(0, len(N), 8192):
                        N[k : k + 8192] = mul8(N[k : k + 8192], B.T)
                N.tofile(self.d / (sign + str(no) + ".bin"))
                del N
            np.savez(self.d / ("p%d.new.npz" % no), x=x, y=y, R=R, C=C, B=B)
            (self.d / ("p%d.new.npz" % no)).rename(self.d / ("p%d.npz" % no))
            self.record(x, y, R, C)

    def solve(self, b):
        y = np.ascontiguousarray(b, dtype="b").copy()
        X = np.zeros((self.M.n, b.shape[1]), dtype="b")
        s = {}
        for j, (x, z, r, c) in enumerate(self.frames):
            with np.load(self.d / ("p%d.npz" % j)) as f:
                B = f["B"]
            s[j] = mul8(B, y[x])
            if len(r):
                L = np.memmap(
                    self.d / ("l%d.bin" % j),
                    mode="r",
                    dtype="b",
                    shape=(len(r), len(z)),
                )
                for q in range(0, len(r), 8192):
                    a = r[q : q + 8192]
                    y[a] = mul8(L[q : q + 8192], s[j], y[a], -1)
        for j in reversed(range(len(self.frames))):
            x, z, r, c = self.frames[j]
            if len(c):
                U = np.memmap(
                    self.d / ("u%d.bin" % j),
                    mode="r",
                    dtype="b",
                    shape=(len(c), len(z)),
                )
                for q in range(0, len(c), 8192):
                    a = c[q : q + 8192]
                    mul8(U[q : q + 8192].T, X[a], s[j], -1)
            X[z] = s[j]

        return X


def certify(key, path, rhs=None):
    with TemporaryDirectory(dir=dir1) as d:
        from pathlib import Path

        H = Minor(key, path, Path(d))
        H.factor()
        assert not len(H.R) and not len(H.C)
        print("unit minor", key, H.ach, flush=True)
        if rhs is None:
            return H.ach
        return H.ach, H.solve(rhs)
