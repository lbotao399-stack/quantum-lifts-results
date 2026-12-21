"""The five rational multiplicity-free frames of the tetrahedral group."""

from itertools import permutations, product
from functools import cache
from math import prod
from pathlib import Path
import sys, numpy as np, flint
from collections import Counter

ALG = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ALG / "su3_window_20261221"))
import s4

sys.path.insert(0, str(ALG / "su_windows_20261220"))
import characters as c


def elements(p):
    one = np.ones((1, 1), np.int64)
    basis = np.eye(3, dtype=np.int64)
    u = np.array([[1, 0], [0, 1], [-1, -1]], np.int64)
    tetra = np.array([p for p in product([-1, 1], repeat=3) if prod(p) == 1], np.int64)
    for perm in permutations(range(3)):
        m = basis[:, perm]
        sign = (-1) ** sum(a > b for i, a in enumerate(perm) for b in perm[i + 1 :])
        for w in tetra:
            v = m * w
            a = [
                next(j for j, y in enumerate(tetra) if np.array_equal(v @ x, y))
                for x in tetra
            ]
            cycles = []
            seen = set()
            for i in range(4):
                if i not in seen:
                    l = 0
                    while i not in seen:
                        seen.add(i)
                        i = a[i]
                        l += 1
                    cycles.append(l)
            assert v.trace() == cycles.count(1) - 1
            if p == 251:
                rep = [one, v, (m @ u)[:2, :], sign * v, sign * one]
            else:
                rep = s4.representations(tuple(a))
            yield tuple(sorted(cycles, reverse=True)), rep


G = list(elements(int(sys.argv[1])))
D = [len(a) for a in G[0][1]]


@cache
def inclusion(a, b):
    # Average the matrix units for V_b -> V_a tensor V_1.
    n = sum(int(g[a].trace() * g[1].trace() * g[b].trace()) for z, g in G)
    if not n:
        return None
    assert n == 24
    for i, j in product(range(3 * D[a]), range(D[b])):
        M = sum(
            np.outer(np.kron(g[a], g[1])[:, i], np.linalg.matrix_power(g[b], 11)[j])
            for z, g in G
        )
        if np.any(M):
            assert all(np.array_equal(np.kron(g[a], g[1]) @ M, M @ g[b]) for z, g in G)
            return M
    raise ArithmeticError


def steps(a):
    return [b for b in range(5) if inclusion(a, b) is not None]


def exchange(a, b, p):
    paths = []
    for i in steps(a):
        if b not in steps(i):
            continue
        f = np.kron(inclusion(a, i), np.eye(3, dtype=np.int64)) @ inclusion(i, b)
        paths.append(f.reshape((D[a], 3, 3, D[b])))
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
        24 // c.cen(z) * prod(sum(l for l in z if not k % l) - 1 for k in cycles)
        for z in c.partitions(4)
    )
    assert n % 24 == 0
    return n // 24, 0


def prefix(t):
    u = [
        sum(c.jacobi(t, c.complete(z, True)) * int(g[i].trace()) for z, g in G)
        for i in range(5)
    ]
    assert all(x >= 0 and x % 24 == 0 for x in u)
    return [x // 24 for x in u]


def make(shapes, p):
    chi = np.asarray([[g[i].trace() for i in range(5)] for z, g in G])
    assert np.array_equal(chi.T @ chi, 24 * np.eye(5, dtype=np.int64))
    c.ad = colours
    diagrams = sorted(
        set().union(*(c.shapes(t) for t in shapes)), key=lambda t: (sum(t), t)
    )
    print(max(map(sum, diagrams)), p, 0, 4, 5)
    assert Counter(z for z, g in G) == {z: 24 // c.cen(z) for z in c.partitions(4)}
    for i, d in enumerate((0, 1, 2, 2, 3)):
        assert sum(D[b] for b in steps(i)) == 3 * D[i]
        print(i, d, len(steps(i)))
        for b in steps(i):
            print(b, 0, 1, 1)
    for a, b in product(range(5), repeat=2):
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
        counts = c.cochains("S4", t)
        assert counts[-1][0] == v[0]
        print(len(t), *t, v[0], *v, *(k for z in counts for k in z))


if __name__ == "__main__":
    assert int(sys.argv[1]) in (251, 239)
    from compare import SP, diagram

    make(list(diagram(SP, "sp3")), int(sys.argv[1]))
