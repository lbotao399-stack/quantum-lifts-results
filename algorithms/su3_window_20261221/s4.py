"""Four-colour Cartan matrices from the actual Weyl permutation action."""

from itertools import permutations
from functools import cache
from contextlib import redirect_stdout
from math import gcd, prod
import sys

import numpy as np
from flint import fmpz_mat, fmpq_mat
from replay import BASE

sys.path.insert(0, str(BASE.parent / "su_windows_20261220"))
import characters as c


def standard(p):
    a = np.eye(len(p), dtype=np.int64)[:, list(p)]
    return a[:-1, :-1] - a[:-1, -1:]


def representations(p):
    s = (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
    # Image of each unordered partition into two pairs, labelled
    # by the partner of point 0.
    q = tuple(
        (p[i] if p[0] == 0 else p[0] if p[i] == 0 else 6 - p[0] - p[i]) - 1
        for i in range(1, 4)
    )
    assert sorted(q) == [0, 1, 2]
    w = standard(p)
    return np.array([[1]]), w, standard(q), s * w, np.array([[s]])


rep = {p: representations(p) for p in permutations(range(4))}
inverse = {p: rep[tuple(p.index(i) for i in range(4))] for p in rep}
chi = np.array([[np.trace(x) for x in v] for v in rep.values()])
assert np.array_equal(chi.T @ chi, 24 * np.eye(5))
dim = chi[0]


@cache
def inclusion(i, j):
    n = int(sum(chi[:, i] * chi[:, 1] * chi[:, j]))
    if not n:
        return None
    assert n == 24
    # Reynolds operator on Hom(j,i tensor W).
    z = sum(np.kron(np.kron(a[i], a[1]), inverse[p][j].T) for p, a in rep.items())
    assert np.array_equal(z @ z, 24 * z)
    w = z[:, next(k for k in range(len(z)) if z[:, k].any())]
    w = w // gcd(*map(int, w))
    w = w.reshape(-1, dim[j])
    for a in rep.values():
        assert np.array_equal(np.kron(a[i], a[1]) @ w, w @ a[j])
    return w


def steps(i):
    return [j for j in range(5) if inclusion(i, j) is not None]


def intmat(v):
    return fmpz_mat(v.tolist())


def exchange(i, j):
    x = [
        np.kron(inclusion(i, k), np.eye(3, dtype=np.int64)) @ inclusion(k, j)
        for k in steps(i)
        if j in steps(k)
    ]
    if not x:
        return []
    u = intmat(np.array(x).reshape(len(x), -1).T)
    v = intmat(
        np.array(x)
        .reshape(len(x), dim[i], 3, 3, dim[j])
        .swapaxes(2, 3)
        .reshape(len(x), -1)
        .T
    )
    t = (u.transpose() * u).inv() * fmpq_mat(u.transpose() * v)
    assert fmpq_mat(u) * t == fmpq_mat(v)
    return [
        [int(f.p) * pow(int(f.q), -1, 251) % 251 for f in row] for row in t.tolist()
    ]


def chars(z):
    s = (-1) ** (4 - len(z))
    w = z.count(1) - 1
    return [1, w, c.character((2, 2), z), s * w, s]


@cache
def colours(_, cycles):
    a = sum(
        24 // c.cen(z) * prod(sum(i for i in z if k % i == 0) - 1 for k in cycles)
        for z in c.partitions(4)
    )
    assert a % 24 == 0
    return a // 24, 0


def make(top):
    c.ad = colours
    shapes = sorted(c.shapes(top), key=lambda t: (sum(t), t))
    print(sum(top), 251, 0, 4, 5)
    for i, d in enumerate((0, 1, 2, 2, 3)):
        v = steps(i)
        assert sum(dim[j] for j in v) == 3 * dim[i]
        print(i, d, len(v))
        for j in v:
            print(j, 0, 1, 1)
    for i in range(5):
        for j in range(5):
            rows = exchange(i, j)
            if rows:
                n = int(j in steps(i))
                print(i, j, len(rows), n)
                for row in rows:
                    print(*(row + [0] * n))
    print(-1)
    print(len(shapes))
    for t in shapes:
        a = [
            sum(
                24 // c.cen(z) * c.jacobi(t, c.complete(z, True)) * chars(z)[i]
                for z in c.partitions(4)
            )
            for i in range(5)
        ]
        assert all(m >= 0 and m % 24 == 0 for m in a)
        h = c.cochains("S4", t)
        assert h[-1][0] == a[0] // 24
        print(len(t), *t, a[0] // 24, *(m // 24 for m in a), *(k for r in h for k in r))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with open(sys.argv[1], "w") as out, redirect_stdout(out):
        make((5, 3, 3, 2))
