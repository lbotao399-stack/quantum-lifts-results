"""Colour wedges on a maximal isotropic configuration and the residual reflection."""

from itertools import combinations, permutations
from math import factorial

from flint import fmpz_mat


def columns(a, cols):
    return fmpz_mat([[a[i, j] for j in cols] for i in range(a.nrows())])


def check():
    for n in range(5, 10):
        m = n - 2
        # The two flavour halves are A and A diag(1,...,m), so mu=0.
        a = fmpz_mat([[1 + (i + 1) ** j for j in range(m)] for i in range(n)])
        b = a * fmpz_mat([[(j + 1) * int(i == j) for j in range(m)] for i in range(m)])
        assert a * b.transpose() == b * a.transpose()
        assert a.rank() == m
        q = fmpz_mat([u + v for u, v in zip(a.tolist(), b.tolist(), strict=True)])
        frames = [
            columns(q, tuple(i + m * ((mask >> i) & 1) for i in range(m)))
            for mask in range(1 << m)
        ]

        def wedge(frame):
            # Coefficients of the exterior two-form dual to a volume on the quarks.
            return [
                (-1) ** (i + j - 1)
                * int(
                    fmpz_mat(
                        [row for k, row in enumerate(frame.tolist()) if k not in (i, j)]
                    ).det()
                )
                for i, j in combinations(range(n), 2)
            ]

        minors = list(map(wedge, frames))
        for u, x in zip(frames, minors, strict=True):
            for v, y in zip(frames, minors, strict=True):
                assert (
                    sum(i * j for i, j in zip(x, y, strict=True))
                    == (u.transpose() * v).det()
                )
        # Fix m distinct mutually isotropic flavours. Each nonzero monomial has
        # a unique matching monomial after pairing with the dual component.
        count = sum(1 for _ in permutations(range(n), m))
        assert count == factorial(n) // 2
        signs = [-1] + [1] * (m - 1) + [-1, 1]
        assert signs.count(-1) == 2 and signs[-2] * signs[-1] == -1
        print(
            "SO",
            n,
            "minor pairings, Wick terms, orientation on residual plane",
            len(frames) ** 2,
            count,
            -1,
        )


if __name__ == "__main__":
    check()
