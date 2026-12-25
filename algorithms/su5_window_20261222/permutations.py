"""Rational S5 coupling paths for the four independent diagonal eigenvalues."""

from itertools import combinations, permutations, product
from pathlib import Path
from functools import cache
from collections import Counter
import sys, os, flint, numpy as np
from math import prod

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "su_windows_20261220"))
import characters as c


def matrices():
    pairs = list(combinations(range(5), 2))
    incidence = np.array([[int(i in y) for i in range(5)] for y in pairs], np.int64)
    hit = flint.fmpz_mat(incidence.T.tolist()).rref()
    assert hit[2] == 5
    rows = [next(i for i, b in enumerate(row) if b) for row in hit[0].tolist()]
    if int(sys.argv[1]) == 239:
        rows = [9 - i for i in rows]
        if flint.fmpz_mat(incidence[rows].tolist()).det() == 0:
            rows = [0, 1, 2, 3, 4]
    free = sorted(set(range(10)) - set(rows))
    a = flint.fmpq_mat(incidence[rows].tolist())
    b = flint.fmpq_mat(incidence[free].tolist()) * a.inv()
    assert all(q.denominator == 1 for row in b.tolist() for q in row)
    W = np.eye(10, dtype=np.int64)[free, :]
    W[:, rows] = -np.array(
        [[int(q.numerator) for q in row] for row in b.tolist()], np.int64
    )
    assert not (W @ incidence).any()
    two = list(combinations(range(4), 2))
    one = np.ones((1, 1), np.int64)
    for perm in permutations(range(5)):
        sgn = (-1) ** sum(perm[i] > perm[j] for i, j in pairs)
        v = np.eye(5, dtype=np.int64)[:, list(perm)]
        z = v[:4, :4] - v[:4, 4, None]
        wedge = np.array(
            [[z[i, k] * z[j, l] - z[i, l] * z[j, k] for k, l in two] for i, j in two],
            np.int64,
        )
        u = W[:, [pairs.index(tuple(sorted((perm[i], perm[j])))) for i, j in pairs]]
        q = u[:, free]
        assert np.array_equal(q @ W, u)
        rep = [one, z, q, wedge, sgn * q, sgn * z, sgn * one]
        seen = set()
        cycles = []
        for i in range(5):
            if i in seen:
                continue
            k = 0
            while i not in seen:
                seen.add(i)
                i = perm[i]
                k += 1
            cycles.append(k)
        yield tuple(sorted(cycles, reverse=True)), rep


G = list(matrices())
D = [len(a) for a in G[0][1]]
assert D == [1, 4, 5, 6, 5, 4, 1]


@cache
def inclusion(a, b):
    n = sum(int(g[a].trace() * g[1].trace() * g[b].trace()) for z, g in G)
    if not n:
        return None
    assert n == 120
    L = np.array([np.kron(g[a], g[1]) for z, g in G])
    R = np.array([np.linalg.matrix_power(g[b], 59) for z, g in G])
    inds = list(product(range(4 * D[a]), range(D[b])))
    if int(sys.argv[1]) == 239:
        inds.reverse()
    for i, j in inds:
        M = L[:, :, i].T @ R[:, j, :]
        if np.any(M):
            assert all(np.array_equal(T @ M, M @ g[b]) for T, (z, g) in zip(L, G))
            return M
    raise ArithmeticError


def steps(a):
    return [b for b in range(7) if inclusion(a, b) is not None]


def exchange(a, b, p):
    paths = []
    for i in steps(a):
        if b not in steps(i):
            continue
        f = np.kron(inclusion(a, i), np.eye(4, dtype=np.int64)) @ inclusion(i, b)
        paths.append(f.reshape((D[a], 4, 4, D[b])))
    if not paths:
        return []
    mat = np.stack(paths, axis=-1)
    U = mat.reshape((-1, len(paths)))
    V = mat.swapaxes(1, 2).reshape(U.shape)
    X = flint.fmpq_mat((U.T @ U).tolist()).inv() * flint.fmpq_mat((U.T @ V).tolist())
    assert flint.fmpq_mat(U.tolist()) * X == flint.fmpq_mat(V.tolist())
    return [
        [int(x.numerator) * pow(int(x.denominator), -1, p) % p for x in row]
        for row in X.tolist()
    ]


@cache
def colours(_, cycles):
    n = sum(
        120 // c.cen(z) * prod(sum(l for l in z if not k % l) - 1 for k in cycles)
        for z in c.partitions(5)
    )
    assert n % 120 == 0
    return n // 120, 0


def prefix(t):
    u = [
        sum(c.jacobi(t, c.complete(z, True)) * int(g[i].trace()) for z, g in G)
        for i in range(7)
    ]
    assert all(x >= 0 and x % 120 == 0 for x in u)
    return [x // 120 for x in u]


def make(shapes, p):
    chi = np.asarray([[g[i].trace() for i in range(7)] for z, g in G])
    assert np.array_equal(chi.T @ chi, 120 * np.eye(7, dtype=np.int64))
    c.ad = colours
    diagrams = sorted(
        set().union(*(c.shapes(t) for t in shapes)), key=lambda t: (sum(t), t)
    )
    print(max(map(sum, diagrams)), p, 0, 5, 7)
    assert Counter(z for z, g in G) == {z: 120 // c.cen(z) for z in c.partitions(5)}
    for i, d in enumerate((0, 1, 2, 2, 3, 3, 4)):
        assert sum(D[b] for b in steps(i)) == 4 * D[i]
        print(i, d, len(steps(i)))
        for b in steps(i):
            print(b, 0, 1, 1)
    for a, b in product(range(7), repeat=2):
        x = exchange(a, b, p)
        if x:
            w = int(b in steps(a))
            print(a, b, len(x), w)
            for row in x:
                print(*(row + [0] * w))
    print(-1)
    print(len(diagrams))
    for t in diagrams:
        v = prefix(t)
        counts = c.cochains("S5", t)
        assert counts[-1][0] == v[0]
        print(len(t), *t, v[0], *v, *(k for z in counts for k in z))


if __name__ == "__main__":
    assert int(sys.argv[1]) in (251, 239)
    c.LIMIT["A"] = int(sys.argv[2])
    make(list(c.diagrams("A")), int(sys.argv[1]))
