"""Check finite degree inequalities, maximum weights, and joint jet interpolation."""

from functools import cache
from itertools import product
from math import comb
from flint import fmpz_mat

# theta2=theta3=b, both dotted orders u, cochain degree h, first flavour at k=24.
SPACES = (
    ("base", 6, 0, 3, 22),
    ("source", 8, 0, 3, 34),
    ("first image", 7, 1, 4, 33),
    ("first correction", 7, 1, 3, 33),
    ("second image", 6, 2, 4, 32),
)


@cache
def maxima(b, u, h, mode):
    # Associate a colour to each single-jet species, including differentiated ghosts.
    # Exterior and symmetric powers use distinct or repeated components respectively.
    weights = {"G": (2, 1, 1, 0, 0, -1, -1, -2), "L": (1, 0, 0, -1), "H": (0, 0)}[mode]
    target = (b, b, u, u, h)
    q = {(0,) * 5: (0, 0)}
    for i, j, k, r, s in product(
        range(2), range(2), range(2), range(u + 1), range(u + 1)
    ):
        if j + k + r + s == 0:
            continue
        step = (j, k, r, s, 1 - i)
        odd = (i + j + k) % 2 == 0
        nextq = {}
        for key, (high, length) in q.items():
            cap = min((total - x) // y for x, y, total in zip(key, step, target) if y)
            if odd:
                cap = min(cap, len(weights))
            for n in range(cap + 1):
                dest = tuple(x + n * y for x, y in zip(key, step))
                best = high + n * i + (sum(weights[:n]) if odd else n * weights[0])
                a, l0 = nextq.get(dest, (-1, -1))
                nextq[dest] = (max(a, best), max(l0, length + n))
        q = nextq
    return q[target]


def shifts():
    print("two adjacent degrees: maximum weight bounds G, L, H against theta1+4")
    for name, b, u, h, first in SPACES:
        cost = 2 * (b + u)
        high = []
        for i in (h - 2, h - 1):
            g = maxima(b, u, i, "G")[0]
            block = maxima(b, u, i, "L")[0] + 2
            diag = maxima(b, u, i, "H")[0] + 3
            assert g <= (3 * cost + i + 6 * u + 10) // 2
            assert block <= cost + 2 * u + 10 and diag <= cost + 3
            high.append((g, block, diag))
        print(name, high, first + 4)
        assert (3 * cost + h - 1 + 6 * u + 10) // 2 <= first + 4
        assert cost + 2 * u + 10 <= first + 4
    for b, u, h, y in ((8, 0, 2, 36), (7, 1, 3, 36), (6, 2, 3, 35), (8, 0, 3, 37)):
        n = maxima(b, u, h, "H")[1]
        assert n == (2 * (b + u) + h + 4 + 2 * u) // 2
        assert y >= 3 * n - 4
        print("wall (b,u,h), n, Y, required:", (b, u, h), n, y, 3 * n - 4)
    # The independent Euler check uses every undotted length at k=24,25,26,27.
    for h in range(17):
        assert (3 * 16 + h - 1 + 10) // 2 <= 34 + 4
        for i in (h - 1, h):
            if i >= 0:
                n = min(16, (16 + i + 4) // 2)
                assert 34 + i >= 3 * n - 4


def jet_rank(n, i):
    # Rational rank of the full data at the three points, before Weyl averaging.
    # An integer matrix suffices. x=a/t and y=central/traceless.
    r = n - 2 * i
    degree = max(2 * n - 4, r)
    order = r + i - 1
    if order <= 0:
        return 0, 0
    rows = []
    for x, y in ((0, 0), (3, -1), (-3, 1)):
        for j in range(min(r + 1, order)):
            for k in range(order - j):
                rows.append(
                    [
                        comb(p, k) * x ** (p - k) * comb(q, j) * y ** (q - j)
                        if p >= k and q >= j
                        else 0
                        for p in range(degree + 1)
                        for q in range(r + 1)
                    ]
                )
    matrix = fmpz_mat(rows)
    rank = matrix.rank()
    assert rank == len(rows)
    return rank, len(rows[0])


def interpolate():
    sizes = [jet_rank(n, i) for n in range(17) for i in range(n // 2 + 1)]
    print(
        "joint jet matrices, rows, largest matrix:",
        sum(a > 0 for a, b in sizes),
        sum(a for a, b in sizes),
        max(sizes),
    )


def run():
    shifts()
    interpolate()


if __name__ == "__main__":
    run()
