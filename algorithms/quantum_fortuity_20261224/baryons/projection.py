"""Rank changes on projecting negative baryon modes to a physical R weight."""

from collections import Counter
from functools import cache
from math import comb, factorial, prod
from flint import fmpz_mat


def placed(n, k):
    # The finite-separation Ward identity. Act on the dual split pair.
    @cache
    def row(m, left, i, j):
        if m == 0:
            return int(i == 0 and j == 0)
        r = left - m + 1
        a = sum(comb(r + t - 1, t) * row(m - 1, m - 1, i - t, j) for t in range(i + 1))
        b = sum(comb(r + t - 1, t) * row(m - 1, m - 1, i, j - t) for t in range(j + 1))
        return (-1) ** r * n * (a - b)

    mat = []
    for m in range(1, k + 1):
        col = []
        for i in range(k + 1):
            z = sum(
                comb(n + t - 1, t) * comb(n + u - 1, u) * row(m, k, i - t, k - i - u)
                for t in range(i + 1)
                for u in range(k - i + 1)
            )
            col.append(z)
        assert not sum(col)
        mat.append(col)
    row.cache_clear()
    return mat


def mode_orders(k):
    for m in range(1, k + 1):
        yield (1,) * (m - 1) + (k - m + 1,)


def lowered(n, k, orders):
    """Act with the positive modes on the actual divided-derivative placements."""
    z = []
    for i in range(k + 1):
        s = {(i, k - i): 1}
        for r in orders:
            t = Counter()
            for (a, b), x in s.items():
                if a >= r:
                    t[a - r, b] += n * x
                if b >= r:
                    t[a, b - r] -= n * x
            s = t
        z.append(s.get((0, 0), 0))
    return z


def run():
    cases = 0
    for n in (3, 4, 5, 6, 12):
        for k in range(1, 17):
            cols = placed(n, k)
            v = [lowered(n, k, r) for r in mode_orders(k)]
            assert all(not sum(x) for x in v)
            small = factorial(k) * n ** (k * (k + 1) // 2)
            assert fmpz_mat([x[1:] for x in v]).det() == small
            det = fmpz_mat([x[1:] for x in cols]).det()
            assert det == (-1) ** k * small * prod(
                comb(2 * n + 2 * k - 1, t) for t in range(k)
            )
            # Pair each split placement with b_k tilde b - b tilde b_k.
            for i, value in enumerate(cols[0]):
                w = comb(n + k + i - 1, i) * comb(n + k - i - 1, k - i) - comb(
                    n + i - 1, i
                ) * comb(n + 2 * k - i - 1, k - i)
                assert value == (-1) ** k * n * w
            cases += 1
            if n == 3 and k <= 4:
                print("Orders", k, "mode minor", small, "finite-separation minor", det)
    print(
        "Mode and finite-separation minors, including signs, passed in", cases, "cases."
    )


if __name__ == "__main__":
    run()
