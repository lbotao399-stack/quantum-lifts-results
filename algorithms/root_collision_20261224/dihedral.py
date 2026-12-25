"""Two simultaneous wall restrictions for the Weyl groups of orders eight and twelve."""

from collections import Counter
from functools import cache
from pathlib import Path
import sys

from flint import fmpz, nmod_mat
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
from walls import PRIME, coefficient, label, pairs, tensor, transform, weights, words  # noqa: E402


@cache
def easy(m, side, n, b, det, Y):
    # A tensor of two groups of slots, graded by traceless singleton count.
    D = Y - n
    for i in range(b // 2 + 1):
        for j in range(det, (n - b) // 2 + 1):
            if Y >= m * n - (m - 2) * (i + j) - m - 1 and D >= n - 2 * (i + j):
                continue
            dims = D, b - 2 * i, n - b - 2 * j
            args = weights(dims)
            cols = [
                x
                for x in args
                if (2 * sum(x) - sum(dims)) % (2 * m) == side
                and x <= tuple(a - z for a, z in zip(dims, x))
            ]
            rows = [
                (d, v, w)
                for d, v, w in args
                if (d + v + w + i + j) % 2 == 0 and d < w + j + (v + i) % 2
            ]
            if not rows:
                continue
            matrix = nmod_mat([[tensor(dims, x, y) for x in cols] for y in rows], PRIME)
            if matrix.rank() != len(rows):
                return False
    return True


def verify(m, side, w, Y):
    D = Y - len(w)
    cnt = Counter(w)
    doubled = tuple(label(t) for t, n in cnt.items() if n == 2 and sum(t[:3]) % 2 == 0)
    spec = sorted(
        [(n, label(t)) for t, n in cnt.items() if label(t) not in doubled], reverse=True
    )
    dims = tuple(n for n, t in spec)
    vals, a = transform(dims)
    limits = []
    for v in vals:
        traceless = tuple(
            sorted(doubled + tuple(t for (_, t), r in zip(spec, v) for _ in range(r)))
        )
        limits.append(len(traceless) - 2 * pairs(traceless, False))
    rows = [(y, j) for j, r in enumerate(limits) for y in range(r % 2, r, 2)]
    if not rows:
        return 0
    order = np.array([sum(v) for v in vals])
    positions = np.arange(len(vals))
    columns = [
        (x, j)
        for x in range(D // 2 + 1)
        for j in positions[(2 * (order + x) - D - sum(dims)) % (2 * m) == side]
        if 2 * x < D or 2 * j <= len(vals) - 1
    ]
    assert D >= max(y for y, j in rows) and D + sum(dims) <= Y < 60
    b = np.array(
        [[coefficient(D, x, y) for x in range(D + 1)] for y in range(D + 1)],
        dtype=np.int64,
    )
    y, left = np.asarray(rows).T
    x, right = np.asarray(columns).T
    c = a[left[:, None], right[None, :]] * b[y[:, None], x[None, :]]
    rank = nmod_mat((c % PRIME).tolist(), PRIME).rank()
    assert rank == len(rows)
    return rank


def orbit_test(m, u, h):
    Y = 8 * m
    totals = []
    for side in (0, m):
        count = refined = rows = 0
        for w in words(u, h):
            count += 1
            n = len(w)
            assert Y - n >= n
            b = sum(i == 0 and j + k + p + q == 1 for i, j, k, p, q in w)
            det = sum(
                v == 2 and sum(t[:3]) % 2 == 0 and not (t[0] == 0 and sum(t[1:]) == 1)
                for t, v in Counter(w).items()
            )
            if easy(m, side, n, b, det, Y):
                continue
            rows += verify(m, side, w, Y)
            refined += 1
        totals.append(refined)
        print(
            "m,u,h,Y, sector; lists, refined matrices, independent rows:",
            m,
            u,
            h,
            Y,
            side,
            count,
            refined,
            rows,
            flush=True,
        )
    assert (
        totals
        == {(4, 0): [3, 1], (4, 1): [138, 83], (6, 0): [3, 0], (6, 1): [132, 8]}[m, u]
    )


def reflection_test(m):
    # Use a real root-coordinate calculation to check the two orbit factors.
    p = m // 2

    def move(i, j):
        return (p - 1) * i - j, p * i - j

    # Action of the rotation on coroot coordinates, from the two Cartan rows.
    for start in [(1, 0), (0, 1)]:
        v = start
        orbit = []
        for _ in range(m):
            orbit.append(v)
            v = move(*v)
        assert v == start and len(set(orbit)) == m
        assert orbit[m // 2] == tuple(-t for t in start)
    # Simple roots alpha short and beta long. Cartan rows against the coroot basis.
    # alpha(x,y)=2x-y, beta(x,y)=-p*x+2y.
    orthogonal = ((1, 2), (1, 1)) if m == 4 else ((1, 2), (2, 3))
    short = [(1, 0), (1, 1)] + ([(2, 1)] if m == 6 else [])
    long = [(0, 1), (p, 1)] + ([(3, 2)] if m == 6 else [])
    coeff = []
    for which, ((x, y), orbit) in enumerate(zip(orthogonal, (short, long))):
        v = 2 * x - y, -p * x + 2 * y
        assert v[which] == 0
        value = 4
        for a, b in orbit[1:]:
            value *= (a * v[0] + b * v[1]) ** 2
        coeff.append(value)
    assert coeff == {4: [16, 16], 6: [4, 324]}[m]
    print(
        "m; coefficients and paired values before inherited form factors:",
        m,
        coeff,
        [e * e * 1981808640 for e in coeff],
    )


def run():
    assert fmpz(PRIME).is_prime()
    for m in (4, 6):
        reflection_test(m)
        orbit_test(m, 0, 2)
        orbit_test(m, 1, 3)


if __name__ == "__main__":
    run()
