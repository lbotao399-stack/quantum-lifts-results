"""Reconstruct the transferred rows and check every marked coefficient by convolution."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import factorial as fac, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "power_rule_20261220"))
from marked import eliminate, matrix, positions  # noqa: E402


# Each entry uses every allowed marked row, or only the unmarked rows.
CASES = (
    (11, 6, 3, False, 4),
    (17, 10, 4, True, -6),
    (17, 9, 5, True, 4),
    (19, 10, 7, False, 16),
    (25, 13, 9, False, 1),
    (26, 14, 9, False, 720),
    (13, 7, 3, False, 1),
    (21, 12, 5, True, -440),
)


def sign(p):
    return (-1) ** sum(i > j for z, j in enumerate(p) for i in p[:z])


DET = [
    (tuple(int(p[i] == j) for i in range(3) for j in range(3)), sign(p))
    for p in permutations(range(3))
]


def clean(x):
    return {k: v for k, v in x.items() if v}


def times_det(x, differentiate):
    out = Counter()
    for a, v in x.items():
        for b, sg in DET:
            if differentiate:
                c = prod(i for i, j in zip(a, b) if j)
                if c:
                    out[tuple(i - j for i, j in zip(a, b))] += v * sg * c
            else:
                out[tuple(i + j for i, j in zip(a, b))] += v * sg
    return clean(out)


def pairing(j, k):
    return fac(j) * fac(j + 1) * fac(j + 2 * k + 2) // fac(2 * k + 2)


def cayley():
    total = 0
    for k in (0, 1, 2, 3, 7):
        x = {(0, k, k, 0, 0, 0, 0, 0, 0): 1}
        for j in range(1, 11):
            y = times_det(x, False)
            z = times_det(y, True)
            a, b = pairing(j, k), pairing(j - 1, k)
            assert z == {key: v * (a // b) for key, v in x.items()}
            assert a == b * j * (j + 1) * (j + 2 * k + 2)
            total += len(z)
            x = y
    print("Cayley polynomial coefficients", total)


def convolution(delta, m, w):
    poly = {(0, 0): F(1)}
    for n, terms in (
        (delta, ((0, 0, 1), (1, 0, 2))),
        (m, ((0, 0, 1), (1, 0, 1))),
        (w, ((0, 1, 1), (1, 0, -1), (2, 0, F(-2, 3)))),
    ):
        for _ in range(n):
            new = Counter()
            for (a, b), x in poly.items():
                for i, j, z in terms:
                    new[a + i, b + j] += x * z
            poly = new
    return poly


def case(N, p, r, marked, determinant):
    c, d = N - p - 2, 2 * p - N
    rows, cols = positions(c, d, r)
    if not marked:
        rows = [x for x in rows if x[1] == 0]
        cols = [x for x in cols if x[1] == 0]
    A = matrix(c, d, rows, cols)
    x, det = eliminate(list(zip(*A)), [1] + [0] * (len(cols) - 1))
    assert det == determinant and any(z and j == r for (j, w), z in zip(rows, x))
    for k in (0, 1, 2, 3):
        sums = Counter()
        for (j, w), z in zip(rows, x):
            m, delta = p - j - 3 - w, 2 * j - c - w
            assert 3 * j + 2 * k + 6 + m == N + 2 * k + 1 + delta
            coeff = convolution(delta, m, w)
            native = z * F(fac(w) * fac(m), 2**m * pairing(j, k))
            for s, i in cols:
                if s > j:
                    continue
                factor = prod(
                    h * (h + 1) * (h + 2 + 2 * k) for h in range(s + 1, j + 1)
                )
                sums[s, i] += (
                    native
                    * F(2**m, fac(m) * fac(w))
                    * coeff[j - s, i]
                    * factor
                    * pairing(s, k)
                )
        assert clean(sums) == {(0, 0): 1}
    print("block", N, p, r, "det", det, "coefficients", *x)
    return rows, x


def weights(N, p, r, k, q):
    u = (r + 2 * k + 2 * q, r + q, r + q, p - r, p - r, 2 * p + 2 * k + r - 1 + 2 * q)
    v = (2 * k + 2 * q, q, q, p, p, 2 * p + 2 * k + 2 * q)
    j = 6 * p + 4 * k + 8 * q
    for a in (u, v):
        assert 2 * sum(a[:3]) + 3 * sum(a[3:5]) == j
    assert tuple(y - x for x, y in zip(u, v)) == (-r, -r, -r, r, r, 1 - r)
    assert p - r < 2 * (N + 2 * k - 2)
    return j, u, v


def run():
    cayley()
    for t in CASES:
        case(*t)
    for N, p, r, *_ in CASES[:6]:
        j, u, v = weights(N, p, r, 1, r + 1)
        print("SO", N + 2, "level", j, u, v, "free coefficient", 2 ** (r - 1))
    for N, p, r, scalar in ((13, 7, 3, 4320), (21, 12, 5, F(-1, 4))):
        j, u, v = weights(N, p, r, 0, r + 1)
        print(
            "original",
            N,
            "level",
            j,
            u,
            v,
            "free coefficient",
            scalar * 2 ** (r + 2) * p,
        )
    for a in range(3, 100):
        N, p = 4 * a + 3, 2 * a + 2
        assert (N - p - 1) // 2 == a and 2 * p - N == 1
        j, _, _ = weights(N, p, 2 * a - 1, a, 2 * a)
        assert N + 2 * a == 6 * a + 3 and j == 32 * a + 12


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run()
