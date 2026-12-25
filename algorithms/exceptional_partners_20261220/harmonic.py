"""Rational free radial projection onto the pure exceptional target."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

import numpy as np
from flint import fmpq_mat
import action as a
from edges import g


def fm(X):
    return fmpq_mat([list(map(str, row)) for row in X])


def arr(X):
    return np.array([[F(str(x)) for x in row] for row in X.tolist()], object)


def null(X):
    mat, r = fm(X).rref()
    mat = arr(mat)
    cols = [next(j for j, x in enumerate(row) if x) for row in mat[:r]]
    n = X.shape[1]
    free = [j for j in range(n) if j not in cols]
    out = np.eye(n, dtype=object)[:, free]
    out[cols] = -mat[:r, free]
    assert not (X @ out).any()
    return out


def independent(X):
    M, r = fm(X).rref()
    return [next(j for j, x in enumerate(row) if x) for row in M.tolist()[:r]]


def lift(v):
    for d in range(1, 6):
        n = int(v) * d % 251
        if min(n, 251 - n) <= 6:
            return F(n if n < 126 else n - 251, d)
    raise ValueError(v)


def exact_adjoint():
    # The finite matrices are used only to propose coordinates.
    # Check every defining relation again over Q.
    E, Fm = [
        [fm(np.vectorize(lift, otypes=[object])(X)) for X in V] for V in (a.E, a.F)
    ]
    for i in range(a.rank):
        H = fm(np.diag([w[i] for w in a.wl]))
        for j in range(a.rank):
            assert E[i] * Fm[j] - Fm[j] * E[i] == (int(i == j) * H)
            for matrices, s in [(E, 1), (Fm, -1)]:
                assert (
                    H * matrices[j] - matrices[j] * H == (s * a.A[j][i]) * matrices[j]
                )
                if i != j:
                    t = matrices[j]
                    for _ in range(1 - a.A[j][i]):
                        t = matrices[i] * t - t * matrices[i]
                    assert t == 0 * H
    return E, Fm


def norms(group, p):
    a.setup(group, 251)
    roots = a.positives
    metric = arr(fm(np.array(a.wl).T @ np.array(a.wl)).inv())
    rho = (1,) * a.rank

    def cas(w):
        return sum(
            w[i] * metric[i, j] * (w[j] + 2)
            for i, j in product(range(a.rank), repeat=2)
        )

    def dimension(w):
        def dot(u, v):
            return np.array(u) @ metric @ np.array(v)

        dim = prod(dot(a.add(rho, w), v) / dot(rho, v) for v in roots)
        assert dim.denominator == 1
        return int(dim)

    def exterior(k):
        # Exponential of the signed adjoint power sums.
        total = Counter()
        for cyc in g.partitions(k):
            x = {rho: F((-1) ** (k - len(cyc)), g.z(cyc))}
            for m in cyc:
                y = Counter()
                for v, t in x.items():
                    for u, f in g.moves(group, v, m):
                        y[u] += f * t
                x = y
            total.update(x)
        total = {a.sub(key, rho): v for key, v in total.items() if v}
        assert all(
            v.denominator == 1 and v > 0 and cas(w) <= k for w, v in total.items()
        )
        from math import comb

        assert sum(v * dimension(w) for w, v in total.items()) == comb(a.dimA, k)
        assert all(v == 1 for w, v in total.items() if cas(w) == k)
        return [(w, dimension(w)) for w in sorted(total) if cas(w) == k]

    [(parent, dp)] = exterior(p - 1)
    components = exterior(p)
    E, L = exact_adjoint()
    pairs = a.slots[a.I]
    n = len(pairs)
    powers = []
    coeval = []
    for i, t in enumerate(parent):
        data = np.eye(n, dtype=object)
        X = arr(E[i])
        w = a.I
        for u in range(t + 1):
            v = a.add(w, a.A[i])
            D = np.array(
                [
                    [X[j, k] * (l == m) + X[l, m] * (j == k) for k, m in a.slots[w]]
                    for j, l in a.slots[v]
                ],
                object,
            ).reshape((len(a.slots[v]), len(a.slots[w])))
            if not u:
                coeval.append(D)
            data = D @ data
            w = v
        powers.append(data)
    V = null(np.vstack(powers))
    C = null(np.vstack(coeval))
    assert C.shape == (n, 1)
    # The projected coupling of the parent and first adjoint.
    Q = np.diag([np.array(parent) @ metric @ np.array(a.wl[i]) for i, j in pairs])
    hi = dict(zip(a.A, E))
    lo = dict(zip(a.A, L))
    for r in roots:
        if r not in hi:
            i, x = next(
                (i, a.sub(r, v)) for i, v in enumerate(a.A) if a.sub(r, v) in hi
            )
            hi[r] = E[i] * hi[x] - hi[x] * E[i]
            lo[r] = lo[x] * L[i] - L[i] * lo[x]
        M = lo[r] * hi[r]
        trace = sum(M[i, i] for i in range(a.dimA))
        assert trace
        d = 1 / F(str(trace))
        e, f, m = arr(hi[r]), arr(lo[r]), arr(M)
        for row, (i, j) in enumerate(pairs):
            for col, (k, l) in enumerate(pairs):
                Q[row, col] -= d * (m[i, k] * (j == l) + f[i, k] * e[j, l])
    # The zero eigenspace is exactly the required exterior channels.
    assert V.shape[1] == sum(m * m for _, m in g.moves(group, a.add(parent, rho), 1))
    Z = V @ null(Q @ V)
    assert Z.shape[1] == len(components)
    indices = []
    for w, d in components:
        u = a.sub(w, parent)
        assert u != a.I
        indices.append(pairs.index((a.wd[u][0], a.wd[a.sub(a.I, u)][0])))
    Z = Z @ arr(fm(Z[indices]).inv())
    for j, (w, d) in enumerate(components):
        for k, (h, l) in enumerate(pairs):
            if Z[k, j]:
                assert min(a.shift(a.sub(a.sub(w, parent), a.wl[h]))) >= 0
    M = Q @ V
    B = np.hstack((Z, M[:, independent(M)]))
    assert B.shape == V.shape
    rows = independent(B.T)
    X = arr(fm(B[rows]).solve(fm(C[rows])))
    assert np.array_equal(B @ X, C)
    images = Z * X[: len(components), 0]
    assert all(X[: len(components), 0])
    cross = np.zeros((a.rank, len(components)), object)
    for k, (h, l) in enumerate(pairs):
        u = a.wl[h]
        if u == a.I:
            continue
        for j, x in enumerate(u):
            cross[j] += x * images[k] / C[k, 0]
    result = null(cross)
    assert result.shape[1] == 1
    line = result[:, 0]
    sizes = np.array([d for w, d in components], object)
    assert sizes @ line != 0
    projection = line * F(sizes @ line, sizes @ (line * line))
    norm = factorial(p) ** 2 * (sizes @ projection)
    assert norm > 0 and (sizes @ projection) == (sizes @ (projection * projection))
    from math import comb

    return dict(
        group=group,
        p=p,
        parent=parent,
        parent_size=dp,
        components=components,
        zero_weight=n,
        paths=V.shape[1],
        cross=[list(map(str, row)) for row in cross],
        coefficients=list(map(str, projection)),
        harmonic=str(norm),
        raw=factorial(p) ** 2 * comb(a.dimA, p),
    )


if __name__ == "__main__":
    import json

    for group, p in [("G2", 3), ("F4", 5)]:
        print(json.dumps(norms(group, p)), flush=True)
