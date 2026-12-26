"""Exact weak magnetic expansion for the defining three-colour orbit."""

import sympy as sp

s, r, u, t = sp.symbols("s r u t")
pi = sp.pi
zeta = sp.zeta
active = (3 * r + s / 2, 3 * r - s / 2)
order = 5


def moment(k, var):
    return 0 if k % 2 else sp.factorial2(k - 1) * var ** (k // 2)


def ave(p, shift):
    q = sp.Poly(p, s, r)
    return sp.expand(
        sum(
            c
            * moment(i, u / 2)
            * sum(
                sp.binomial(j, d) * moment(d, u / 24) * shift ** (j - d)
                for d in range(j + 1)
            )
            for (i, j), c in q.terms()
        )
    )


def response(shifted):
    # From the polygamma Taylor series, using the half-argument recurrence
    # on the two active roots.
    G = 0
    if shifted:
        G = (pi**2 / sp.cosh(pi * s) ** 2).series(
            s, 0, 2 * order + 1
        ).removeO() - 8 * sp.log(2)
    for j in range(1, order + 1):
        c = 4 * (-1) ** (j + 1) * (2 * j + 1) * zeta(2 * j + 1)
        if shifted:
            c *= 2 ** (2 * j + 1) - 1
        G += c * s ** (2 * j)
    return G


def main():
    inactive = response(False)
    root = response(True)
    bare = s**2 * sp.prod(x**2 for x in active)
    shifted = s**2 * sp.prod(x**2 + sp.Rational(1, 4) for x in active)
    Z = ave(bare, 0)
    D = ave(shifted, t * u / 6)
    assert Z == 3 * u**3 / 16
    Y = 1 / u + t**2 * u
    assert sp.expand(D / Z - 1 - Y - Y**2 / 6) == 0
    vac = ave(bare * (inactive + sum(inactive.subs(s, x) for x in active)), 0) / Z
    mag = ave(shifted * (inactive + sum(root.subs(s, x) for x in active)), t * u / 6)
    num = sp.expand((mag - D * vac) / Z * u**2)
    denom = sp.expand(D / Z * u**2)
    co = []
    for k in range(order + 1):
        value = sp.expand(
            (num.coeff(u, k) - sum(denom.coeff(u, k - j) * co[j] for j in range(k)))
            / denom.coeff(u, 0)
        )
        co.append(value)
        print("power", k, "coefficient", value)
    a = 2 * pi**2 - 16 * sp.log(2)
    b = 72 * zeta(3) - 3 * pi**4 / 2
    assert co[0] == a and co[1] == b
    assert sp.expand(6 * num.coeff(u, 0) - a) == 0
    assert sp.expand(6 * num.coeff(u, 1) - 6 * a - b) == 0
    print("printed (34) / direct, each displayed numerator coefficient", 6)


if __name__ == "__main__":
    main()
