"""Independent linear factors, telescoped rectangles and root-system evaluation."""

from itertools import combinations, product
from math import prod

from flint import fmpq as Q, fmpq_series as Series

from grid import columns
from signed import simple_values, system, dot, root_sums


def divisors(area):
    if area:
        for p in range(1, area + 1):
            if area % p == 0:
                yield p, area // p


def signed(u):
    return [t * x for x in u for t in [1, -1]]


def sizes(g, k):
    return (k if g != "C" else (k // 2 if k % 2 == 0 else 0)), (
        2 * k if g != "C" else k
    )


def raw(g, p, q, e, u, v=None):
    """Use the factors of PINCH, removing individual vanishing linear factors."""
    E, F = 1 + e, 1 - e
    moving = v is not None
    K, nu = (p * q, 0) if moving else divmod(p * q, 2)
    assert not nu or g == "C"

    def bracket(x):
        return x if x else Q(1)

    def square(x, w):
        return bracket(x - w) * bracket(x + w)

    def P(x):
        return prod(square(x, w) for w in u)

    def V(x):
        return (
            square(x, 0) ** 2
            * square(x, 2)
            * square(x, 2 * e)
            / (square(x, E) * square(x, F)) ** 2
        )

    def single(x):
        h = square(x, 0) * square(x, 1 if g == "D" else e)
        return (
            h
            / (square(x, E / 2) * square(x, F / 2))
            * P(x + e)
            * P(x - e)
            / (P(x + 1) * P(x - 1))
        )

    sites = []
    for i, j in product(range(p), range(q)):
        if moving:
            sites.append(v + 1 + i * E + j * F)
        elif (i, j) > (p - 1 - i, q - 1 - j):
            sites.append(((2 * i - p + 1) * E + (2 * j - q + 1) * F) / 2)
    assert len(sites) == K
    result = (
        (-1) ** (K + nu)
        * 2 ** (K + 1 - nu)
        * (2 * e) ** (K + nu - 1)
        / (E * F) ** (2 * K + nu)
    )
    weight = columns(p, q, "A" if moving else g, 1, -1)
    result *= Q(weight.numerator, weight.denominator) / (2 if moving else 1)
    if nu:
        result *= P(e) / P(1)
    for x in sites:
        result *= single(x) * (V(x) if nu else 1)
    for x, y in combinations(sites, 2):
        result *= V(y - x) * V(x + y)
    return result


def closed(g, p, q, e, u, v=None):
    """Return e times the normalized contribution. This is regular at e=0."""
    s, t = p * (1 + e), q * (1 - e)
    h, d = s + t, t - s

    def P(x):
        return prod(x * x - w * w for w in u)

    if v is not None:
        w = 2 * v + h
        z = h if g == "D" else d
        Pd = prod(v - w for w in signed(u) if v != w)
        return (
            (t * t - s * s)
            / (2 * s**2 * t**2)
            * w**2
            * (w**2 - z**2)
            / ((w**2 - s**2) * (w**2 - t**2))
            * P(v + s)
            * P(v + t)
            / (Pd * P(v + h))
        )
    if p % 2 and q % 2:
        assert g == "C"
        value = (t - s) / 2
    elif (p + q) % 2:
        if g == "D":
            value = (1 if p % 2 else -1) * h / 4
        else:
            value = (1 if g == "B" else -1) * (s - t) / 4
    else:
        value = (t - s) / 2 if g == "B" else 0
    return value / (s * t) * P(d / 2) / P(h / 2)


def assemble(g, k, e, u, compare=False):
    result = 0
    checks = 0
    moving, fixed = sizes(g, k)
    for area, roots in [(moving, signed(u)), (fixed, [None])]:
        for p, q in divisors(area):
            for v in roots:
                term = closed(g, p, q, e, u, v)
                if compare:
                    expected = e * raw(g, p, q, e, u, v)
                    assert expected == term, (g, k, p, q, v, expected, term)
                    checks += 1
                result += term
    return result, checks


def generic_roots(g, e, u, top):
    simple = simple_values(g, u)
    form, groups = system(g, len(simple))
    roots = [v for h in groups.values() for v in h]
    vals = {v: dot(v, simple) for v in roots}
    result = [0] * (top + 1)
    for length, orbit in groups.items():
        n = max(groups) // length
        for alpha in orbit:
            row = [dot(x, alpha) for x in form]
            for sign in [1, -1]:
                v = sign * vals[alpha]
                data = [
                    2 * sign * dot(beta, row) / (length * vals[beta])
                    for beta in roots
                    if beta != alpha and dot(beta, row)
                ]
                for p in range(1, top // n + 1):
                    s = p * (1 + e)
                    W = prod(1 + s * x for x in data)
                    for q in range(1, top // (p * n) + 1):
                        t = q * (1 - e)
                        h = s + t
                        result[p * q * n] += (s - t) * W / (h * (v + h))
    return result


def constant(g, k, e, r):
    moving, _ = sizes(g, k)
    axial = k if g == "C" else k // 2 if g == "B" and k % 2 == 0 else 0

    def part(area):
        return sum(
            (Q(1, p) / (1 + e) - Q(1, q) / (1 - e)) / 2 for p, q in divisors(area)
        )

    return (2 * r + (Q(1, 4) if g == "D" else Q(-3, 4))) * part(moving) + part(axial)


def test():
    from fractions import Fraction

    for g, r, top, limit in [
        ("B", 3, 48, 18),
        ("C", 3, 96, 37),
        ("D", 4, 48, 18),
        ("B", 6, 24, 6),
        ("C", 6, 48, 13),
        ("D", 6, 24, 6),
    ]:
        u = [Q(11 * i**2 + 19, 5003) for i in range(1, r + 1)]
        points = [Q(1, 101), Q(-3, 211)]
        count = 0
        for e in points:
            roots = generic_roots(g, e, u, top)
            for k in range(1, top + 1):
                value, checks = assemble(g, k, e, u, k <= limit)
                assert value == roots[k] + constant(g, k, e, r), (
                    g,
                    k,
                    e,
                    value,
                    roots[k] + constant(g, k, e, r),
                )
                count += checks
        print(g, r, "generic", top * len(points), "direct products", count)
        series = Series([0, 1], prec=2)
        values = [Fraction(int(x.p), int(x.q)) for x in u]
        predicted = root_sums(g, simple_values(g, values), top)
        for k in range(1, top + 1):
            v, _ = assemble(g, k, series, u)
            assert not v[0]
            z = predicted[k]
            assert (
                v[1] == Q(z.numerator, z.denominator) + constant(g, k, series, r)[1]
            ), (g, k)
        print(g, r, "round coefficient checks", top)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    test()
