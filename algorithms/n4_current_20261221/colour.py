"""Integer minors for current uniqueness. No floating point operations."""

from itertools import combinations, product
import numpy as np
from flint import fmpz_mat


def bases(n):
    t = np.eye(n * n, dtype=np.int64).reshape(n, n, n, n)
    if n == 3:
        return [t[i, j] for i, j in product(range(n), repeat=2) if i != j] + [
            t[0, 0] - t[1, 1],
            t[1, 1] - t[2, 2],
        ]
    assert n == 5
    return [t[i, j] - t[j, i] for i, j in combinations(range(n), 2)]


def L(a, b):
    return a @ b - b @ a


def h(a, b):
    return int((a * b.T).sum())


def pair(x, y, z, t):
    return [h(L(x, z), L(y, t)), h(L(y, z), L(x, t))]


def six(x, y, u, v, w):
    return sum(
        [pair(x, y, L(a, b), c) for a, b, c in ((u, v, w), (v, w, u), (w, u, v))], []
    )


def four(s, t, u, z, w, j):
    def test(z, w):
        if j == 0:
            return pair(s, t, z, L(w, t))
        assert j == 1
        return [
            sum(col)
            for col in zip(
                *[
                    pair(s, L(a, b), z, L(w, c))
                    for c, a, b in ((s, t, u), (t, u, s), (u, s, t))
                ]
            )
        ]

    return test(z, w) + test(w, z)


tests = {
    3: (
        [
            (1, 6, 5, 4, 3),
            (4, 6, 2, 0, 1),
            (0, 6, 7, 4, 3),
            (6, 7, 5, 1, 2),
            (0, 6, 4, 3, 6),
        ],
        [
            (0, 6, 4, 4, 3, 0),
            (3, 7, 6, 7, 5, 0),
            (4, 7, 1, 3, 0, 0),
            (7, 3, 1, 5, 4, 1),
        ],
        (-11, -144),
    ),
    5: (
        [
            (9, 9, 7, 2, 1),
            (1, 2, 2, 0, 4),
            (2, 5, 4, 2, 7),
            (1, 3, 2, 9, 1),
            (9, 1, 2, 6, 4),
        ],
        [
            (4, 8, 3, 7, 5, 0),
            (1, 2, 3, 8, 7, 1),
            (1, 9, 6, 0, 2, 1),
            (0, 7, 3, 2, 8, 1),
        ],
        (32, 16),
    ),
}


def check(n):
    B = bases(n)
    T, R, answer = tests[n]
    a = [six(*(B[i] for i in t)) for t in T]
    b = [four(*(B[i] for i in t[:5]), t[5]) for t in R]
    assert (fmpz_mat([q[:5] for q in a]).det(), fmpz_mat(b).det()) == answer
    mat = fmpz_mat(a)
    assert mat.rank() == 5 and not any(mat * fmpz_mat(6, 1, [1, -1] * 3))
    assert all(fmpz_mat([r[:j] + r[j + 2 :] for r in a]).rank() == 4 for j in (0, 2, 4))
    h0 = fmpz_mat([[h(x, y) for y in B] for x in B])
    assert h0.det() and fmpz_mat(
        [[h(L(x, y), z) for z in B] for x, y in combinations(B, 2)]
    ).rank() == len(B)
    print("matrix size", n, "cyclic cuts", a, "scalar tests", b, "minors", *answer)


if __name__ == "__main__":
    for size in (3, 5):
        check(size)
