"""Leading components of two adjoint paths, via the quadratic Casimir."""

from collections import defaultdict
from functools import cache

import numpy as np
from flint import nmod_mat


def root(name):
    n = int(name[1])
    t = name[0]
    a = [[2 * (i == j) - int(abs(i - j) == 1) for j in range(n)] for i in range(n)]
    if t == "B":
        a[-2][-1] = -2
    if t == "C":
        a[-1][-2] = -2
    if t == "D":
        a[-1][-2] = a[-2][-1] = 0
        a[-1][-3] = a[-3][-1] = -1
    if t == "F":
        a[1][2] = -2
    if t == "G":
        a[1][0] = -3
    A = tuple(map(tuple, a))
    S = set(A)
    more = list(A)
    while more:
        w = more.pop()
        for i, b in enumerate(A):
            if not w[i]:
                continue
            u = tuple(x - w[i] * z for x, z in zip(w, b))
            if u not in S:
                more.append(u)
                S.add(u)
    return A, tuple(sorted(S))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def z(*s):
    return np.zeros(s, np.int64)


def eye(n):
    return np.eye(n, dtype=np.int64)


P = 251


def fm(x):
    return nmod_mat(*x.shape, (x % P).ravel().tolist(), P)


def npmat(x):
    return np.asarray(x.entries(), np.int64).reshape(x.nrows(), x.ncols())


def ker(x):
    if not x.shape[0]:
        return eye(x.shape[1])
    v, n = fm(x).nullspace()
    return npmat(v)[:, :n]


def piv(x):
    if not min(x.shape):
        return []
    a, n = fm(x).rref()
    return npmat(a)[:n].astype(bool).argmax(axis=1).tolist()


def inverse(x):
    return npmat(fm(x).inv())


def left(x):
    ids = piv(x.T)
    assert len(ids) == x.shape[1]
    out = z(x.shape[1], x.shape[0])
    if ids:
        out[:, ids] = inverse(x[ids])
    return out


def inv(x):
    return pow(int(x), -1, P)


@cache
def shift(r):
    # Integral coordinates of r in the simple roots (the root lattice only).
    a = np.array(r) @ iA % P
    a = (a + P // 2) % P - P // 2
    assert tuple(a @ np.array(A)) == r
    return tuple(int(j) for j in a)


def prev(w):
    return [add(w, r) for r in A]


def single():
    # Only construct the adjoint, from lowering words and the Serre quotient.
    global E, F, wd, wl
    known = {}
    for w in roots:
        dim = rank if w == I else 1
        if w == J:
            known[w] = ([z(0, 1)] * rank, [z(1, 0)] * rank)
            continue
        higher = prev(w)
        m = [len(known[u][1][0]) if u in known else 0 for u in higher]
        R = z(sum(m), sum(m))
        for i, u in enumerate(higher):
            if not m[i]:
                continue
            for j, v in enumerate(higher):
                if not m[j]:
                    continue
                x = known[u][1][j] @ known[v][0][i]
                if i == j:
                    x += u[i] * eye(m[i])
                a, b = sum(m[:i]), sum(m[:j])
                R[a : a + m[i], b : b + m[j]] = x % P
        ids = piv(R)
        assert len(ids) == dim, (w, dim, m)
        up = R[:, ids]
        down = left(up) @ R % P
        known[w] = (
            [up[sum(m[:i]) : sum(m[: i + 1])] for i in range(rank)],
            [down[:, sum(m[:i]) : sum(m[: i + 1])] for i in range(rank)],
        )
    wl = []
    wd = {}
    for w in roots:
        count = rank if w == I else 1
        wd[w] = list(range(len(wl), len(wl) + count))
        wl.extend([w] * count)
    E = [z(dimA, dimA) for _ in range(rank)]
    F = [z(dimA, dimA) for _ in range(rank)]
    for w, (up, down) in known.items():
        for i, u in enumerate(prev(w)):
            if u in known:
                E[i][np.ix_(wd[u], wd[w])] = up[i]
                F[i][np.ix_(wd[w], wd[u])] = down[i]
    for i, e in enumerate(E):
        for j, f in enumerate(F):
            assert not (
                (e @ f - f @ e - np.diag([v[i] for v in wl]) * (i == j)) % P
            ).any()


def setup(group, prime):
    global P, rank, A, I, J, roots, dimA, iA, slots, hi, lo, D, metric, positives
    P = prime
    A, R = root(group)
    rank = len(A)
    I = (0,) * rank
    iA = inverse(np.array(A))
    shift.cache_clear()
    roots = sorted(R + (I,), key=lambda w: (-sum(shift(w)), w))
    J = roots[0]
    dimA = rank + len(R)
    single()
    for i in range(rank):
        for j in range(rank):
            if i == j:
                continue
            for ops in (E, F):
                X = ops[j]
                for _ in range(1 - A[j][i]):
                    X = (ops[i] @ X - X @ ops[i]) % P
                assert not X.any()
    metric = inverse(np.array(wl).T @ np.array(wl))
    hi = {a: e for a, e in zip(A, E)}
    lo = {a: f for a, f in zip(A, F)}
    positives = list(reversed(roots[: len(R) // 2]))
    D = {}
    for u in positives:
        if u not in hi:
            i, v = next((i, sub(u, a)) for i, a in enumerate(A) if sub(u, a) in hi)
            hi[u] = (E[i] @ hi[v] - hi[v] @ E[i]) % P
            lo[u] = (lo[v] @ F[i] - F[i] @ lo[v]) % P
        D[u] = inv(np.sum(hi[u] * lo[u].T))
    slots = defaultdict(list)
    for i, w in enumerate(wl):
        for j, v in enumerate(wl):
            slots[add(w, v)].append((i, j))
    for fun in (edge, steps, pairmat, raisings, exchange, bracket, small):
        fun.cache_clear()


@cache
def edge(a, b):
    u = sub(b, a)
    if min(b) < 0 or u not in wd:
        return z(0, 0)
    V = wd[u]
    return ker(
        np.vstack(
            [
                np.linalg.matrix_power(E[i], int(v) + 1)[:, V] % P
                for i, v in enumerate(a)
                if v < 3
            ]
            or [z(0, len(V))]
        )
    )


@cache
def steps(a):
    return tuple(
        (add(a, w), i) for w in roots for i in range(edge(a, add(a, w)).shape[1])
    )


@cache
def pairmat(x, i, direction):
    # Act with one simple-root generator on the total weight x.
    if direction == 1:
        e = E[i]
        y = add(x, A[i])
    else:
        e = F[i]
        y = sub(x, A[i])
    if not slots[x] or not slots[y]:
        return z(len(slots[y]), len(slots[x]))
    a, b = np.array(slots[x]).T
    c, d = np.array(slots[y]).T
    return (
        e[np.ix_(c, a)] * (d[:, None] == b) + e[np.ix_(d, b)] * (c[:, None] == a)
    ) % P


@cache
def raisings(x, i, n):
    if n == 1:
        return pairmat(x, i, 1)
    return raisings(add(x, A[i]), i, n - 1) @ pairmat(x, i, 1) % P


@cache
def small(x):
    # Projected Casimir of the first two factors, excluding (a,weight).
    a, b = np.array(slots[x]).T
    L = z(len(a), len(a))
    for r in positives:
        e, f = hi[r], lo[r]
        L -= D[r] * (
            (f @ e % P)[np.ix_(a, a)] * (b[:, None] == b)
            + f[np.ix_(a, a)] * e[np.ix_(b, b)]
        )
    return L % P


@cache
def bracket():
    # Unique adjoint in the alternating square, in weight coordinates.
    R = eye(len(slots[J]))
    R = R + R[[slots[J].index((j, i)) for i, j in slots[J]]]
    B = {J: ker(np.vstack([R] + [pairmat(J, i, 1) for i in range(rank)]))}
    assert B[J].shape[1] == 1
    for x in roots[1:]:
        m = []
        n = []
        for i, v in enumerate(prev(x)):
            if v not in B:
                continue
            m.append(F[i][np.ix_(wd[x], wd[v])])
            n.append(pairmat(v, i, -1) @ B[v] % P)
        M, N = np.hstack(m), np.hstack(n)
        B[x] = N @ left(M.T).T % P
        assert np.array_equal(B[x] @ M % P, N)
    for x in roots:
        for i, v in enumerate(prev(x)):
            if v in B:
                assert np.array_equal(
                    pairmat(x, i, 1) @ B[x] % P, B[v] @ E[i][np.ix_(wd[v], wd[x])] % P
                )
            else:
                assert not (pairmat(x, i, 1) @ B[x] % P).any()
    return B


@cache
def exchange(a, c):
    x = sub(c, a)
    pairs = slots[x]
    paths = [(b, i, j) for b, i in steps(a) for j in range(edge(b, c).shape[1])]
    n = len(paths)
    if not n:
        return (), z(0, 0), z(0, 0)
    # A leading tensor is precisely killed by these powers.
    U = np.vstack(
        [raisings(x, i, t + 1) for i, t in enumerate(a) if t < 6] or [z(0, len(pairs))]
    )
    V = ker(U)
    assert V.shape[1] == n, (a, c, len(pairs), V.shape, n)
    L = z(n, len(pairs))
    for k, (b, i, j) in enumerate(paths):
        if i or j:
            continue
        u, v = sub(b, a), sub(c, b)
        loc = [pairs.index((h, l)) for h in wd[u] for l in wd[v]]
        T = np.kron(edge(a, b), edge(b, c)) % P
        L[np.ix_(range(k, k + T.shape[1]), loc)] = left(T)
    V = V @ inverse(L @ V) % P
    Q = small(x) + np.diag([np.array(a) @ metric @ np.array(wl[i]) for i, j in pairs])
    Q %= P
    H = (L @ Q % P) @ V % P
    assert not ((Q @ V - V @ H) % P).any()
    for i, (w, _, _) in enumerate(paths):

        def casimir(z):
            return np.array(z) @ metric @ (np.array(z) + 2)

        assert (2 * H[i, i] - casimir(w) + casimir(a) + casimir(J)) % P == 0
    # Triangular eigenvectors, with diagonal blocks fixed by the one-edge frames.
    B = eye(n)
    for i, (b, _, _) in enumerate(paths):
        for j, (w, _, _) in enumerate(paths):
            if j <= i:
                if j < i:
                    assert H[j, i] == 0
                continue
            y = int(H[j, :j] @ B[:j, i]) % P
            if w != b and min(shift(sub(b, w))) >= 0:
                # Every comparable gap is a unit, even for a vanishing numerator.
                B[j, i] = y * inv(H[i, i] - H[j, j]) % P
            else:
                assert not y
    assert not ((H @ B - B * np.diag(H)) % P).any()
    W = V @ B % P
    flip = [pairs.index((j, i)) for i, j in pairs]
    R = W[flip]
    if edge(a, c).shape[1]:
        R = np.hstack((R, bracket()[x] @ edge(a, c) % P))
    D = left(W) @ R % P
    assert not ((W @ D - R) % P).any()
    T = D[:, :n]
    assert (
        not ((T @ T - eye(n)) % P).any() and not ((T @ D[:, n:] + D[:, n:]) % P).any()
    )
    return tuple(paths), T, D[:, n:]


def test(group, prime, m):
    setup(group, prime)
    dist = {I: 0}
    for k in range(m // 2):
        for a in list(dist):
            if dist[a] != k:
                continue
            for b, i in steps(a):
                dist.setdefault(b, k + 1)
    print(group, dimA, len(dist), flush=True)
    n = 0
    for a in dist:
        for b in dist:
            if dist[a] + dist[b] + 2 <= m and sub(b, a) in slots:
                t = exchange(a, b)
                n += bool(t[0])
    print("OK", n, flush=True)


if __name__ == "__main__":
    import sys

    for g in sys.argv[1:]:
        test(g, 251, 15)
