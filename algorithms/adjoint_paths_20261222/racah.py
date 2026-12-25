"""Project each two-edge intertwiner onto its first highest vector."""

from adj import (
    P,
    R,
    I,
    J,
    steps,
    ncol,
    inv,
    left,
    ker,
    sub,
    add,
    positive,
    moves,
    length,
    invrt,
    prev,
    wd,
    wl,
    Fadj,
    Gadj,
    adj,
    ident,
    z,
    rt,
    ranks,
    inverse,
    np,
    cache,
    kind,
)
from collections import defaultdict
from itertools import product

weights = tuple(sub(J, rt(w)) for w in wl)
at = {sub(J, rt(w)): idx for w, idx in wd.items()}


def commutator(X, Y):
    return (X @ Y - Y @ X) % P


def construct():
    E = {}
    F = {}
    for j, b in enumerate(steps):
        F[b] = Fadj[j]
        V = E[b] = z(ncol, ncol)
        for d, M in adj.items():
            c = prev(d)[j]
            if c in wd:
                V[np.ix_(wd[c], wd[d])] = M[1][j]
        assert not ((V.T @ Gadj - Gadj @ F[b]) % P).any()
    for i, j in product(range(R), repeat=2):
        V = commutator(E[steps[i]], F[steps[j]])
        if i == j:
            assert np.array_equal(V, np.diag([t[i] for t in weights]) % P)
        else:
            assert not V.any()
    for b in positive:
        if b in E:
            continue
        i = next(i for i, d in enumerate(prev(b)) if d in E)
        c = prev(b)[i]
        E[b] = commutator(E[steps[i]], E[c])
        F[b] = commutator(F[c], F[steps[i]])
        assert E[b].any() and F[b].any()
    trace = {b: int(np.trace(E[b] @ F[b]) % P) for b in positive}
    k = trace[steps[0]] * length[0] % P
    assert k and all(trace[b] * length[i] % P == k for i, b in enumerate(steps))
    K = {b: k * inv(trace[b]) % P for b in positive}
    # Transport the highest-root line to a basis of the adjoint in End(g).
    ad = z(ncol, ncol, ncol)
    ad[0] = E[positive[-1]]
    for b, h in adj.items():
        if b == I:
            continue
        for j, c in enumerate(prev(b)):
            if c not in wd:
                continue
            for i, u in enumerate(wd[c]):
                for r, v in enumerate(wd[b]):
                    if h[3][j][i, r]:
                        assert h[3][j][i, r] == 1
                        ad[v] = commutator(F[steps[j]], ad[u])
    assert all(M.any() for M in ad)
    gram = np.einsum("aij,bji->ab", ad, ad) % P
    assert ranks(gram) == ncol
    split = ad @ inverse(gram) % P
    assert not ((split + split.transpose(0, 2, 1)) % P).any()
    for S in [E, F]:
        for b in steps:
            X = S[b]
            assert not (
                (X @ split + split @ X.T - np.einsum("ij,ikl->jkl", X, split)) % P
            ).any()
    return E, F, K, split


E, F, K, cop = construct()


@cache
def high(a, b):
    if min(b) < 0:
        return ()
    w = sub(b, a)
    if w not in at:
        return ()
    idx = at[w]
    test = np.vstack(
        [
            np.linalg.matrix_power(E[steps[i]], a[i] + 1)[:, idx] % P
            if a[i] < 4
            else z(0, len(idx))
            for i in range(R)
        ]
    )
    H = ker(test) if len(test) else ident(len(idx))
    assert H.shape[1] == dict(moves(a, 1)).get(b, 0), (a, b, H.shape)
    out = z(ncol, H.shape[1])
    out[idx, :] = H
    return tuple(out.T)


@cache
def step(a):
    a1 = tuple((b, i) for b, m in moves(a, 1) for i in range(m))
    assert all(len(high(a, b)) == m for b, m in moves(a, 1))
    return a1


@cache
def channels(w):
    rows = []
    for u, b in wd.items():
        v = sub(w, sub(J, rt(u)))
        if v in at:
            rows.extend(product(b, at[v]))
    n = len(rows)
    A = z(n, n)
    ix = {x: i for i, x in enumerate(rows)}
    for q in positive:
        X, Y = F[q], E[q]
        for j, (k, l) in enumerate(rows):
            for a in np.flatnonzero(X[:, k]):
                for b in np.flatnonzero(Y[:, l]):
                    A[ix[a, b], j] -= K[q] * X[a, k] * Y[b, l]
    assert not np.triu(A).any()
    return rows, ix, A % P, [ix[v, u] for u, v in rows]


@cache
def delta(b, c):
    # half the Casimir gap between b and c, in simple-root lengths
    r = invrt(sub(b, c))
    if min(r) < 0:
        return 0
    v = sum(n * (i + j + 2) * l for i, j, l, n in zip(b, c, length, r))
    assert v % 2 == 0
    if v <= 0:
        return 0
    assert v // 2 < P
    return inv(v // 2)


def expand(a, c):
    rows, ix, A, reverse = channels(sub(c, a))
    paths = [(b, i, j) for b, i in step(a) for j in range(len(high(b, c)))]
    M = z(len(rows), len(paths))
    groups = defaultdict(list)
    for j, (b, r, s) in enumerate(paths):
        X = high(a, b)[r]
        Y = high(b, c)[s]
        for u in np.flatnonzero(X):
            for v in np.flatnonzero(Y):
                M[ix[u, v], j] = X[u] * Y[v] % P
        groups[b].append(j)
    for b, cols in groups.items():
        V = M[:, cols]
        for i, (k, l) in enumerate(rows):
            v = A[i, :i] @ V[:i] % P
            q = delta(b, add(a, weights[k]))
            if v.any():
                assert q, (a, b, c, k, weights[k], v)
                V[i] = v * q % P
        M[:, cols] = V
    return paths, M


def local(a, c):
    p, M = expand(a, c)
    rows, ix, A, reverse = channels(sub(c, a))
    L = left(M)
    H = high(a, c)
    V = z(len(rows), len(H))
    for j, h in enumerate(H):
        for i in np.flatnonzero(h):
            for k, (u, v) in enumerate(rows):
                V[k, j] += h[i] * cop[i, u, v]
    V %= P
    T = L @ M[reverse] % P
    B = L @ V % P
    assert np.array_equal(M @ T % P, M[reverse])
    assert np.array_equal(M @ B % P, V)
    assert np.array_equal(T @ T % P, ident(len(p))) and not ((T @ B + B) % P).any()
    return tuple(p), T, B


def layers(n):
    levels = {I: 0}
    for k in range(n // 2):
        for a in list(levels):
            if levels[a] == k:
                for b, _ in step(a):
                    levels.setdefault(b, k + 1)
    return levels


if __name__ == "__main__":
    import sys, time

    start = time.time()
    n = int(sys.argv[1])
    levels = layers(n)
    print(kind, J, ncol, len(levels), time.time() - start)
    total = 0
    for a in levels:
        for c in {c for b, i in step(a) for c, j in step(b)}:
            if c in levels and levels[a] + levels[c] + 2 <= n:
                p, T, B = local(a, c)
                total += len(p)
    print("total two-step paths", total, "seconds", time.time() - start)
