"""Pauli contractions, the two differences and the first six axial degrees."""

from itertools import product

import sympy as sy


def check_pauli():
    H = sy.diag(1, -1)
    matrices = (
        H,
        sy.Matrix([[0, 1], [1, 0]]),
        sy.Matrix([[0, -sy.I], [sy.I, 0]]),
    )
    unit = sy.eye(2)
    a, b, c, d = sy.symbols("a b c d")
    M = sy.Matrix([[a, b], [c, d]])
    for i in range(3):
        rhs = sy.I * (M.trace() * matrices[i] - (matrices[i] * M).trace() * unit)
        lhs = sy.zeros(2)
        for j, k in product(range(3), repeat=2):
            lhs += sy.LeviCivita(j, i, k) * matrices[k] * M * matrices[j]
        assert (lhs - rhs).expand() == sy.zeros(2)
    p, q, s, f, g = sy.symbols("D00 D02 slope f2 g")
    beta1, beta3 = s * p - g, s * q - f
    assert sy.expand(q * beta1 - p * beta3) == f * p - g * q


def differences_and_width():
    u, a, zeta, mean_l, mean, P = sy.symbols("u a zeta ell meanQ P")
    v, w = 2 * zeta * a + u, 2 * zeta * a - u
    z = -zeta

    def values(s, t):
        g = a * (t + zeta * a)
        l1 = mean_l + zeta * a**2 * t
        Q = mean + 2 * zeta * a * t * P
        f2 = s * l1 + z * g**2
        df3 = s * Q + 2 * z * P * (s * g - l1)
        exchange = 2 * z * (P * f2 - g * (Q - 2 * l1))
        return g, l1, Q, f2, df3, exchange

    g, l1, Q, f2, df3, exchange = values(v, u)
    _, _, _, f2w, df3w, exchangew = values(w, -u)
    delta3 = sy.expand(u * (f2 + f2w))
    delta4 = sy.expand(u * (df3 + df3w))
    assert delta3 == 4 * zeta * a * u * mean_l - 2 * zeta**3 * a**4 * u
    assert (
        delta4
        == 4 * zeta * a * u * mean
        + 4 * zeta * P * mean_l * u
        - 8 * zeta**3 * a**3 * u * P
    )
    delta = delta4 - 5 * delta3 + exchange - exchangew
    assert (
        sy.expand(delta)
        == 8 * zeta * a * u * mean - 28 * zeta * a * u * mean_l + 2 * zeta**3 * a**4 * u
    )

    f4, h, x, b, q, y, eta, error = sy.symbols("f4 h x b q y eta error")
    l3 = (f4 - z * (2 * g * f2 - l1**2)) / v
    df5 = 5 * f4 + h**5 * error
    dl4 = (df5 - 2 * z * (g * df3 + v * f2 * P - P * l3 - l1 * Q)) / v
    raw = dl4 - 5 * l3 + exchange
    # h counts original axial slots, including the ones in zeta.
    sub = {
        mean_l: u**2 * a * h**2 * (-b + sy.Rational(2, 3) * x**2),
        mean: u**2 * a * q * h**2,
        P: a * (1 + h**2 * (y - 1)),
        zeta: u * x * h / a,
        f4: u**5 * a * eta * h**4,
    }

    def part(poly, i):
        return sy.expand(poly).coeff(h, i)

    lead = (df3 - 3 * f2).subs(sub, simultaneous=True) / (u**3 * a)
    assert part(lead, 2) == 3 * b + q - 2 * x**2
    axial = sy.cancel((raw / (u**4 * a)).subs(sub, simultaneous=True))
    truncated = sy.series(axial, h, 0, 5).removeO()
    assert part(truncated, 0) == part(truncated, 2) == 0
    assert (
        part(truncated, 4)
        == 8 * b * x**2
        + 2 * q * x**2
        - sy.Rational(10, 3) * x**4
        + 4 * x**2 * y
        - 4 * x**2
    )
    even = part(truncated, 4) - 4 * x**2 * y - q**2
    assert (
        sy.expand(even.subs(q, 2 * x**2 - 3 * b))
        == -9 * b**2 - 4 * x**2 + 14 * x**2 * b - sy.Rational(10, 3) * x**4
    )
    odd = (delta / 2 - 4 * zeta * a * u * mean) / (u**4 * a)
    assert (
        sy.cancel(
            odd.subs(sub, simultaneous=True)
            - h**3 * (14 * x * b - sy.Rational(25, 3) * x**3)
        )
        == 0
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_pauli()
    differences_and_width()
    print("Pauli contractions, two resolvent differences and six-slot bound passed")
