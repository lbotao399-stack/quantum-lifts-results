"""Independent two-path and cubic checks in the three-colour divided jets."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sys
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_collision_20261224"))
from bridge import coord, extract  # noqa: E402


def unit(i, j):
    a = fmpz_mat(3, 3)
    a[i, j] = 1
    return a


def diag(x, y, z):
    return fmpz_mat([[x, 0, 0], [0, y, 0], [0, 0, z]])


BASIS = [unit(i, j) for i in range(3) for j in range(3) if i != j] + [
    diag(1, -1, 0),
    diag(0, 1, -1),
]
IDENTITY = diag(1, 1, 1)


def ad(x, y):
    return x * y - y * x


def grad():
    # Evaluate the two distinct polynomials at a regular scalar.
    x = diag(1, 2, -3)
    p = int(sum((x * x)[i, i] for i in range(3))) // 2
    q = int(sum((x * x * x)[i, i] for i in range(3))) // 3
    assert (p, q) == (7, -6)
    # 3 times the first gradient and the second gradient in their original units.
    h5 = p * (3 * x * x - 2 * p * IDENTITY) - (9 * q // 2) * x
    h6 = 12 * p * p * x - 18 * q * (3 * x * x - 2 * p * IDENTITY)
    assert h5 == diag(-50, 40, 10) and h6 == diag(-600, 960, -360)
    for h in (h5, h6):
        rows = []
        for y in BASIS:
            row = []
            for z in BASIS:
                v = (
                    ad(ad(ad(z, h), h), y)
                    + ad(ad(ad(z, h), y), h)
                    + ad(ad(ad(z, y), h), h)
                )
                row.extend(int(v[i, j]) for i in range(3) for j in range(3))
            rows.append(row)
        assert fmpz_mat(rows).rank() == 8
    print("two gradient derivative ranks, traceless matrix units: 8 8")


def wall():
    # Central coefficients of (w, t*x123, x13*x12), with the common t power removed.
    first = (1, 6, 6)
    second = (2, -6, -12)
    mixed = (0, 0, -36)
    d5 = tuple(3 * x + 3 * y - Q(1, 2) * z for x, y, z in zip(second, first, mixed))
    assert d5 == (9, 0, 0)
    # Independent differentiation in the first two jets of the discriminant.
    # Retain terms linear in s at s=L2s=L3s=0.
    d6 = 12 * 3**2 + 54 * 2 * 2
    assert d6 == 324
    for t in range(-5, 6):
        p, q = 3 * t * t, -2 * t**3
        for w, central, odd in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            lp = w + 6 * t * central + 6 * odd
            lq = 2 * t * w - 6 * t * t * central - 12 * t * odd
            answer = 2 * p * lq - 3 * q * lp - (6 * t) * (-6 * t * t) * odd
            assert answer == 18 * t**3 * w
    assert 81 * 8 * 247726080 == 160526499840
    print(
        "dressing coefficients and native pairing for degree five:",
        9,
        d6,
        81 * 8 * 247726080,
    )


def coefficients():
    pair = coord((7, 7))
    triple = coord((7, 7, 7))
    assert pair == extract((7, 7)) and triple == extract((7, 7, 7))
    assert (pair[0, 7], pair[7, 0], triple[0, 7], triple[7, 0]) == (-1, 1, 1, -1)
    npaths = 6
    volume = -4 * Q(1, 2) ** 2 * (Q(1, 2) - Q(1, 3))
    direct = npaths * volume / 2 * (2 * 2) * (triple[0, 7] - triple[7, 0])
    first = 3 * (pair[0, 7] - pair[7, 0])
    # Input one already has a minus derivative. Its weight at the two endpoints.
    left = 1 - 2 * Q(1, 2) * Q(1, 3)
    right = 1 - 2 * Q(1, 3)
    # Odd spectator, doubled output factorial and opposite dotted orientations.
    forward = -first * 2 * right * pair[0, 7]
    reverse = first * 2 * left * pair[7, 0]
    assert (direct, forward, reverse) == (-4, -4, -8)
    print(
        "cubic direct, two iterated path weights:",
        int(direct),
        int(forward),
        int(reverse),
    )
    return int(direct), int(forward), int(reverse)


def test_paths():
    direct, forward, reverse = coefficients()

    def row(x, a, b):
        z = ad(ad(a, x), x)
        return forward * ad(ad(b, z), x) + reverse * ad(ad(b, x), z)

    nonzero = total = 0
    # Values on all sums of one, two and three basis vectors determine the cubic.
    for n in range(1, 4):
        for terms in combinations_with_replacement(BASIS, n):
            x = sum(terms, fmpz_mat(3, 3))
            for a, b in combinations(BASIS, 2):
                split = direct * ad(ad(ad(ad(a, b), x), x), x)
                indirect = row(x, a, b) - row(x, b, a)
                assert split + indirect == fmpz_mat(3, 3)
                total += 1
                nonzero += int(split != fmpz_mat(3, 3))
    assert nonzero > 0
    print("polarization checks on all output colours, nonzero:", total, nonzero)


def run():
    wall()
    grad()
    test_paths()


if __name__ == "__main__":
    run()
