"""Charge-one comparisons before the Gaussian integral. Rational specializations."""

from fractions import Fraction as Q
from functools import cache
from math import comb, prod

from marginal import system, dot, multiply


@cache
def euler(n):
    # n-th derivative of sech at zero
    if n == 0:
        return 1
    return -sum(comb(n, j) * euler(j) for j in range(n % 2, n, 2))


def continued(family, simple):
    """Minus the right-hand side of (2.52), evaluated in simple-root coordinates on ia."""
    form, groups = system(family, len(simple))
    length = max(groups)
    roots = [
        tuple(s * j for j in v) for g in groups.values() for v in g for s in (-1, 1)
    ]
    value = {v: dot(v, simple) for v in roots}
    result = Q()
    for alpha in groups[length]:
        z = tuple(dot(r, alpha) for r in form)
        pair = [v for v in roots if 2 * dot(v, z) == length]
        p = [1]
        for beta in pair:
            p = multiply(p, 1, Q(1, value[beta]))
        # Opposite root has the same even coefficients
        h = value[alpha]
        result -= 4 * sum(c * euler(n) for n, c in enumerate(p)) / (h * h - 4)
    return result


def unitary(u):
    return -2 * sum(
        prod((x - y - 1) ** 2 / ((x - y) * (x - y - 2)) for y in u if x != y) for x in u
    )


def symplectic(u):
    return -prod(x**2 / (x**2 - 1) for x in u)


def orthogonal(u, odd):
    v = [s * x for x in u for s in (1, -1)]
    if odd:
        v.append(Q(0))

    def P(x):
        return prod(x - j for j in v)

    def logP(x):
        return sum(1 / (x - j) for j in v)

    def g(x):
        return P(x) ** 2 / (P(x - 1) * P(x + 1))

    def fixed():
        x = Q(-1, 2)
        return g(x) * (Q(1, 8) - Q(3, 16) * (2 * logP(x) - logP(x - 1) - logP(x + 1)))

    def moving(a):
        x = a + 1
        return (
            16
            * x
            * x
            * (x * x - 1)
            / (4 * x * x - 1) ** 2
            * P(x) ** 2
            / (prod(a - j for j in v if j != a) * P(x + 1))
        )

    return -2 * (fixed() + sum(moving(a) for a in v if a))


def G2(x, y):
    # x=ia_1/sqrt(2), y=i sqrt(3/2)a_2, in (A.15).
    u, v = -2 * x * x, -Q(2, 3) * y * y
    printed = (
        -18
        * (3 * u + 3 * v + 2) ** 2
        / ((3 * v + 2) * (9 * (3 * u - v) ** 2 + 48 * (3 * u + v) + 64))
    )
    return printed, continued("G", (2 * x, y - 3 * x))


def check(g, r, u):
    a = [x - y for x, y in zip(u[:-1], u[1:], strict=True)]
    if g == "A":
        result, constant = unitary(u), -2 * (r + 1)
    elif g == "C":
        a.append(2 * u[-1])
        result, constant = symplectic(u), -1
    else:
        odd = int(g == "B")
        a.append(u[-1] if odd else u[-1] + u[-2])
        result, constant = orthogonal(u, odd), -2 * r - Q(1, 4) + odd
    assert result == continued(g, tuple(a)) + constant, (
        g,
        r,
        result,
        continued(g, tuple(a)),
        constant,
    )
    return constant


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    for g, first in [("A", 2), ("B", 2), ("C", 2), ("D", 4)]:
        for r in range(first, 11):
            for m in range(1, 4):
                u = [
                    Q(5 * j**m + 2 * m, 7 * m + 1024)
                    for j in range(1, r + 1 + int(g == "A"))
                ]
                c = check(g, r, u)
            print(g + str(r), "ADHM - continued root", c, "at 3 points")
    for j in range(1, 6):
        x, y = Q(j, 23), Q(j * j + 5, 29)
        printed, actual = G2(x, y)
        print("G2", x, y, "printed (2.60)", printed, "continued", actual)
        assert printed == -actual
