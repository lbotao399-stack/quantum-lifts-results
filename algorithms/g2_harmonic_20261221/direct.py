"""One native component of Q0 Q2 on the radial singlet."""

from functools import cache
import numpy as np

from blocks import S, parse
from colour import I, J, P, high, local, step
from two import fan, ti, collapse
from young import dim, layout, one, rest

s = (3, 3, 3)


def first(t, a, w):
    n, items, E, _ = rest(S, t, a, w)
    for (u, b, i), sl in items.items():
        z = np.eye(n, dtype="int64")[sl] if E is None else E[sl].astype("int64")
        yield u, b, i, z


def last(t, a):
    assert t == (5, 5, 5) and a == J
    n, items, E, D = rest(S, t, a, (3,))
    assert n == 1 and list(items) == [(S, I, 0)] and E is None and D is None


@cache
def maps(a):
    # Left label of the three active adjoints is a. Right label is
    # the adjoint that pairs with the untouched curvature letter.
    paths = []
    for b, i in step(a):
        for c, j in step(b):
            for k in range(len(high(c, J))):
                paths.append((b, c, i, j, k))
    out, T, _ = local(a, J)
    T = np.array(T, dtype=np.int64)
    assert np.array_equal(T @ T % P, np.eye(len(out), dtype=np.int64))
    n = len(paths)
    E = np.eye(n, dtype="int64")
    U, V = np.zeros_like(E), np.zeros_like(E)
    F = np.zeros((len(out), n), dtype="int64")
    for pos, (b, c, i, j, k) in enumerate(paths):
        lab, R, _ = local(a, c)
        col = lab.index((b, i, j))
        for (d, g, h), v in zip(lab, R[:, col]):
            U[paths.index((d, c, g, h, k)), pos] = v
        lab, R, _ = local(b, J)
        col = lab.index((c, j, k))
        for (d, g, h), v in zip(lab, R[:, col]):
            V[paths.index((b, d, i, g, h)), pos] = v
        for w, v in fan(a, b, c, J, i, j, k).items():
            F[out.index(w), pos] = v
    assert not ((U @ U - E) % P).any() and not ((V @ V - E) % P).any()
    assert not ((U @ V @ U - V @ U @ V) % P).any()
    A = (F - T @ F) % P
    assert not ((T @ A + A) % P).any()
    for b, i, j in out:
        lab, R, B = local(b, J)
        assert np.array_equal(
            collapse(b, J)[1] @ B % P, np.eye(B.shape[1], dtype=np.int64)
        )
    return paths, out, U, V, A


def inputs(H, a):
    paths, *_ = maps(a)
    n = dim(s, a)
    X = np.zeros((n, len(paths)), dtype=np.int64)
    assert set(H) == {"233", "2223", "22222"}
    w = parse("2223")
    reg = layout(S, w)[1]
    if (s, a) in reg:
        sl, p, q = reg[s, a]
        M = H["2223"][sl].reshape(p, q).astype(np.int64)
        for u, b, i, B in first(s, a, w):
            for v, c, j, C in first(u, b, w[1:]):
                for z, d, k, D in first(v, c, w[2:]):
                    last(z, d)
                    f = ti(s, u, v, z)
                    assert f == P - 1 and (u, v) == ((4, 4, 3), (5, 4, 4))
                    X[:, paths.index((b, c, i, j, k))] += (
                        f * (M @ (D @ C @ B % P).T % P).ravel()
                    )
    Y = np.zeros_like(X)
    w = parse("233")
    for (u, b), (sl, p, q) in layout(S, w)[1].items():
        assert u == (4, 3, 3)
        ix, _, E, _ = one(u, b, 0)
        M = H["233"][sl].reshape(p, q).astype(np.int64)
        for i in range(len(high(a, b))):
            Z = E[ix[a, i]].astype(np.int64) @ M % P
            for v, c, j, C in first(u, b, w):
                for z, d, k, D in first(v, c, w[1:]):
                    last(z, d)
                    assert v == (4, 4, 4)
                    Y[:, paths.index((b, c, i, j, k))] += (
                        Z @ (D @ C % P).T % P
                    ).ravel()
    return X % P, Y % P
