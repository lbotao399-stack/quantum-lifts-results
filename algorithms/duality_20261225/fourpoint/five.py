"""Charge five in the symplectic theory with both anchor factors retained."""

from flint import fmpq as R, fmpq_series as S, ctx
from math import prod
from fractions import Fraction as Q
from signed import root_sums, simple_values

ctx.cap = 24
e = S([0, 1])


def two(U, m):
    u = [R(x.numerator, x.denominator) for x in U]
    mu = m * e
    ep = (1 + e, 1 - e, -1 + mu, -1 - mu)

    def P(x):
        return prod(x * x - a * a for a in u)

    def Vres(c):
        t = c * c
        return (
            e**3
            * t
            * (t - 4)
            * (t - (e + mu) ** 2)
            * (t - (e - mu) ** 2)
            / (2 * c * prod(t - x * x for x in ep if x != c))
        )

    V = [(c, Vres(c)) for c in ep]
    fixed = [x / 2 for x in ep[:2]]

    def pref(x):
        t = x * x
        return (t - (e + mu) ** 2 / 4) * (t - (e - mu) ** 2 / 4)

    def num(x):
        return pref(x) * P(x + mu) * P(x - mu)

    def fx(x):
        return (
            e
            * num(x)
            / (
                2
                * x
                * prod(x * x - z * z for z in fixed if z != x)
                * P(x + 1)
                * P(x - 1)
            )
        )

    def mov(a):
        x = 1 + a
        return (
            e
            * num(x)
            / (
                2
                * a
                * prod(a * a - r * r for r in u if r * r != a * a)
                * prod(x * x - z * z for z in fixed)
                * P(x + 1)
            )
        )

    F = [(x, fx(x)) for x in fixed] + [
        (S([1 + s * r]), mov(s * r)) for r in u for s in [1, -1]
    ]

    def VV(x):
        t = x * x
        return (
            t
            * (t - 4)
            * (t - (e + mu) ** 2)
            * (t - (e - mu) ** 2)
            / prod(t - y * y for y in ep)
        )

    def FF(x):
        return num(x) / (prod(x * x - z * z for z in fixed) * P(x + 1) * P(x - 1))

    F = [(a, b * e**2 * VV(a)) for a, b in F] + [(c, v * FF(c)) for c, v in V]
    # The axial and diagonal residues have e^3 cleared. Each circuit can cost one further power.
    f = sum(b for a, b in F)
    v = sum(b for a, b in V)
    acc = e**8 * (f * f + 4 * f * v + v * v / 2)
    for a, A in F:
        for c, C in V:
            w = sum(e * B / (a + b + c) for b, B in F)
            z = sum(e * D / (2 * a + c + d) for d, D in V)
            acc += 4 * A * C * (2 * w * z - e**4 * w - e**4 * z)
    assert acc.prec > 10
    part = (
        -acc
        * (1 - m * m) ** 3
        / 4
        / ((1 - e**2) ** 3 * (1 - mu**2) ** 2)
        * P(mu)
        / P(1)
    )
    chain = (
        8
        * e**8
        * sum(vv**2 * FF(c) * FF(2 * c) * VV(2 * c) * VV(3 * c) for c, vv in V[2:])
    )
    assert chain.prec > 10
    assert all(acc[j] == chain[j] for j in range(11))
    assert not any(part[j] for j in range(10))
    return Q(int(part[10].p), int(part[10].q)) * Q(-2, m * m - 1)


def reduced(u):
    def P(x):
        return prod(x * x - a * a for a in u)

    def L(x):
        return sum(2 * x / (x * x - a * a) for a in u)

    return -P(2) / P(3) * (6 + 12 * L(2) - 8 * L(3)) / 5


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    for r in range(2, 9):
        for j in (1, 2):
            u = [Q(3 * i**j + 11, 2003) for i in range(1, r + 1)]
            a = root_sums("C", simple_values("C", u), 5)[5]
            v = reduced(u)
            assert v - a == Q(-6, 5)
            for m in (2, 3, 4):
                assert two(u, m) == v
        print(
            "USp",
            2 * r,
            "charge 5 difference",
            v - a,
            "2 points, 3 paths, chain and reduced expression",
        )
