"""Exact Fourier evaluation of the two-variable ADHM contour and a separate reduction."""

from flint import fmpq as R, fmpq_series as S, ctx
from math import prod
from fractions import Fraction as Q
from signed import root_sums, simple_values

ctx.cap = 17
e = S([0, 1])


def two(g, U, m=3):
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
    fixed = [x / 2 for x in (ep[:2] if g == "C" else ep[2:])]

    def pref(x):
        t = x * x
        if g == "C":
            return (t - (e + mu) ** 2 / 4) * (t - (e - mu) ** 2 / 4)
        return t * (t - (mu * mu if g == "B" else 1))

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
    f = sum(b for a, b in F)
    v = sum(b for a, b in V)
    # The residues carry e and e^3, respectively. One extra e clears a possible triple denominator.
    # acc is e^9 times the full contour, hence part is e^5 times the instanton coefficient.
    acc = e * (f * f * e**6 + 4 * f * v * e**4 + v * v * e**2 / 2)
    for a, A in F:
        for c, C in V:
            w = sum(e * B / (a + b + c) for b, B in F)
            z = sum(D / (2 * a + c + d) for d, D in V)
            acc += 4 * A * C * (2 * w * z - e**3 * w - e**2 * z)
    assert acc.prec > 7
    part = acc * (1 - m * m) ** 2 / 2 / ((1 - e**2) * (1 - mu**2)) ** 2
    return [
        (j - 5, Q(int(r.p), int(r.q)) * Q(-2, m * m - 1))
        for j in range(8)
        if (r := part[j])
    ]


def reduced(g, U):
    u = [R(x.numerator, x.denominator) for x in U]
    h = 3 + e
    p = 1 - e
    q = 2 + 2 * e
    d = q - p
    sign = 1 if g == "C" else -1
    z = h if g == "D" else d

    def P(x):
        return prod(x * x - a * a for a in u)

    def fixed(a, b):
        return (
            a
            * (a * a - z * z)
            / (2 * (a * a - b * b))
            * P((2 * a - b) / 2)
            / P((2 * a + b) / 2)
        )

    def moving(a):
        w = h + 2 * a
        return (
            w
            * w
            * (w * w - z * z)
            / ((w * w - p * p) * (w * w - q * q))
            * P(a + p)
            * P(a + q)
            / (a * prod(a * a - v * v for v in u if a * a != v * v) * P(a + h))
        )

    v = sign * (fixed(p, q) + fixed(q, p)) + sum(
        moving(s * x) for x in u for s in (1, -1)
    )

    def conv(x):
        return Q(int(x.p), int(x.q))

    extra = {"B": -1, "C": Q(1, 2), "D": 0}[g] * conv(P(0) / P(2))
    return -Q(5, 4) * conv(v[0]) - Q(3, 8) * conv(v[1]) + extra


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    for g, start, charge, offset in [("B", 2, 2, 1), ("D", 4, 2, -3), ("C", 2, 4, -5)]:
        for r in range(start, 9):
            for j in (1, 2):
                u = [Q(3 * i**j + 11, 607) for i in range(1, r + 1)]
                a = root_sums(g, simple_values(g, u), charge)[charge]
                delta = -3 * r + Q(offset, 8)
                val = reduced(g, u)
                assert val - a == delta, (g, r, val - a, delta)
                for m in (2, 3, 4):
                    b = two(g, u, m)
                    assert b == [(2, val)], (g, r, j, m, b)
            print(
                g + str(r),
                "charge",
                charge,
                "difference",
                delta,
                "2 points, 3 paths, reduced integral and roots",
            )
