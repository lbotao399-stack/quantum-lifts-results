"""Second check of the colour terms in the original 14-dimensional adjoint."""

import numpy as np
from flint import fmpz_mat

from colour import I, J, P
from review_colour import native, paths, solve_columns, tree
from direct import inputs, maps
from field import dir1


def slots():
    """Expand the active six slots and test the Taylor metric on all ten singles."""
    from itertools import permutations
    from review_slots import basis, paths, permute, indices, transposition
    from field import mul8
    from gram import path, tableaux

    prefix = (3, 3, 3)
    total = (4, 3, 3)
    assert (tableaux(prefix), tableaux(total)) == (42, 210)
    W = indices((), total)
    weights = np.array([path((), w) for w in W], dtype=np.int64)
    assert len(W) == 210 and weights.min() > 0
    for pos in range(9):
        src, coef, dst = transposition((), total, pos)
        # Gather from the transposed path, as in review_slots.permute.
        rows = np.flatnonzero(dst >= 0)
        assert not (
            (coef[rows] * weights[rows] - coef[dst[rows]] * weights[dst[rows]]) % P
        ).any()
    top = (5, 5, 5)
    a = paths(prefix, top, (2, 2, 2))
    b = paths(prefix, top, (3, 3))
    assert len(a) == len(b) == 1
    L = basis(prefix, top, (2, 2, 2), a)[0]
    R = basis(prefix, top, (3, 3), b)[1]
    values = []
    for order in permutations(range(3)):
        h = sum(i > j for k, i in enumerate(order) for j in order[k + 1 :])
        slots = tuple(2 * i + k for i in order for k in range(2))
        v = int(mul8(R, permute(prefix, top, L, slots)).item())
        assert v == -((-1) ** h)
        values.append(v)
    print("Taylor exchanges", len(W) * 9, "ordered 222 contractions", values)


def review(H):
    slots()
    x, y = inputs(H, J)
    labels, out, U, V, A = maps(J)
    assert np.array_equal(U @ x.T % P, x.T)
    assert np.array_equal(V @ x.T % P, x.T)
    p = paths(J, J, 3)
    assert tuple(((b, i), (c, j), (J, k)) for b, c, i, j, k in labels) == p
    q = paths(J, J, 2)
    assert tuple(((b, i), (J, j)) for b, i, j in out) == q
    B, _, D, lam = native()
    assert lam
    raw = D.reshape(14, 14, 14, 14, 14)
    assert not ((raw + raw.transpose(1, 0, 4, 3, 2)) % P).any()
    F = (D - raw.swapaxes(0, 1).reshape(D.shape)) % P
    M = np.hstack([tree(J, r, I) for r in p])
    L = np.hstack([tree(J, r, I) for r in q])
    i, back = solve_columns(L)
    scale = 12 * lam**2 % P
    assert not ((F @ M - scale * (L @ A % P)) % P).any()
    print("ordered adjoint path check", F.shape, M.shape, L.shape, lam, scale)
    # Work before reduction to the five two-colour channels.
    X = (M @ x.T % P).reshape(14, 14, 14, -1)
    Y = (M @ y.T % P).reshape(14, 14, 14, -1)
    assert np.array_equal(X, X.swapaxes(0, 1))
    assert np.array_equal(X, X.swapaxes(1, 2))
    assert out[0] == ((0, 2), 0, 0) and x.shape == y.shape == (9, 16)
    columns = []
    for Z in (Y, Y.swapaxes(0, 1), Y.swapaxes(1, 2), X):
        R = F @ Z.reshape(14**3, -1) % P
        W = back @ R[i] % P
        assert np.array_equal(L @ W % P, R)
        columns.append(W * pow(int(scale), -1, P) % P)
    for Z, R in zip((y.T, U @ y.T, V @ y.T, x.T), columns):
        assert np.array_equal(A @ Z % P, R)
    minor = np.column_stack([v[0, :4] for v in columns])
    d = int(fmpz_mat(minor.tolist()).det())
    print("first four rows in the first two-colour channel")
    print(minor)
    print("representative determinant", d, "residue", d % P)
    assert d % P == 87
    # Splitting the second, negative dotted square uses the full bracket
    # inclusion, independently verified to have trivial kernel.
    ix, Q = solve_columns(B)
    assert len(ix) == 14 and np.array_equal(Q @ B[ix] % P, np.eye(14, dtype=np.int64))
    print("rank of the final split", len(ix))


if __name__ == "__main__":
    with np.load(dir1 / "harmonic.npz") as f:
        review(dict(f))
