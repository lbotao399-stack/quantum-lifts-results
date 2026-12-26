"""Root marginals and their rational Laplace kernels. Exact arithmetic only."""

from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from functools import cache
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "root_collision_20261224"))
from roots import cartan, orbits


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


@cache
def system(family, rank):
    a = cartan(family, rank)
    lengths = [1] * rank
    if family == "B":
        lengths[:-1] = [2] * (rank - 1)
    if family == "C":
        lengths[-1] = 2
    if family == "G":
        lengths[-1] = 3
    if family == "F":
        lengths[:2] = [2, 2]
    form = [[h * x for x in r] for h, r in zip(lengths, a, strict=True)]
    assert all(tuple(x) == z for x, z in zip(form, zip(*form), strict=True))
    groups = {}
    for orbit in orbits(a):
        pos = sorted(v for v in orbit if min(v) >= 0)
        d = {dot(x, tuple(dot(u, x) for u in form)) for x in pos}
        assert len(d) == 1
        (squared,) = d
        assert squared not in groups
        groups[squared] = pos
    assert min(groups) == 2 and max(groups) == 2 * max(lengths)
    return form, groups


def multiply(p, a, b):
    return [a * u + b * v for u, v in zip([*p, 0], [0, *p], strict=True)]


def marginal(family, rank, x):
    form, groups = system(family, rank)
    roots = [v for g in groups.values() for v in g]
    value = {v: dot(v, x) for v in roots}
    assert min(value.values()) > 0
    result = {}
    for squared, group in groups.items():
        out = None
        for alpha in group:
            z = tuple(dot(r, alpha) for r in form)
            p = [1]
            den = 1
            for beta in roots:
                m = dot(beta, z)
                if not m:
                    continue
                if squared == max(groups) and beta != alpha:
                    assert 2 * abs(m) == squared
                a, b = squared * value[beta], m * value[alpha]
                p = multiply(p, a - b, b)
                den *= a
            if out is None:
                out = [Q(0)] * len(p)
            assert len(p) == len(out)
            for i, h in enumerate(p):
                if h:
                    out[i] += Q(h, den)
        assert sum(out) == len(group)
        assert all(n >= 0 for n in out) and not any(out[::2])
        result[squared // 2] = tuple(out[1::2])
    return result


def D(p, m, a):
    v = [0] * (len(p) + 1)
    for j, f in enumerate(p):
        v[j] += (j + a) * f
        v[j + 1] += (j + a - m) * f
    return v


def kernel(weights):
    n = 2 * len(weights) - 1
    p = [Q(0)] * (n + 1)
    for j, h in enumerate(weights):
        k = 2 * j + 1
        u = [h / 2]
        for i in range(n):
            u = multiply(u, -1 if i < k else 1, 1)
        p = [a + b for a, b in zip(p, u, strict=True)]
    for i, a in enumerate((Q(1, 2), 0, 1)):
        p = D(p, n + 1 + i, a)
    assert not p[-1] and not p[0] and p[-2]
    assert p == p[::-1] and p[1]
    return p


def laguerre(weights):
    n = 2 * len(weights) - 1
    z = [Q(0)] * (n + 4)
    for k in range(n + 1):
        v = sum(h * comb(2 * j + 1, k) for j, h in enumerate(weights)) * Q(
            (-2) ** k, factorial(k)
        )
        # x^(3/2) d [x^(3/2) d] on exp(-x) times a monomial
        for j, w in [(k + 1, k * (k + Q(1, 2))), (k + 2, -2 * k - Q(3, 2)), (k + 3, 1)]:
            for i in range(n + 4 - j):
                z[i + 1] += -Q(1, 2) * w * v * factorial(j) * comb(n + 3 - j, i)
    return z


def moment(n):
    return Q(factorial(2 * n), 4**n * factorial(n))


def integrals(p):
    m = len(p)
    # Integral with measure dt and with dt/sqrt(t), respectively.
    a = sum(
        c * Q(factorial(j) * factorial(m - 2 - j), factorial(m - 1))
        for j, c in enumerate(p)
        if c
    )
    b = sum(
        c * moment(j) * moment(m - 1 - j) / factorial(m - 1)
        for j, c in enumerate(p)
        if c
    )
    return a, b


def weak(weights, n):
    # First n terms, omitting the positive-charge exponential.
    f = [Q(0)] * (n + 1)
    for i in range(n + 1):
        for j, w in enumerate(weights[: i + 1]):
            f[i] += w * Q(
                (-1) ** (i - j) * factorial(2 * i + 1),
                16**i * factorial(j) * factorial(i - j),
            )
    return [(k + 1) * f[k + 1] + Q(k * (k + 1), 4) * f[k] for k in range(n)]


def published(g, p):
    if g not in ["G2", "F4", "E6"]:
        return
    a, v = {
        "G2": (Q(63, 2), [0, 1, -11, 24, -12]),
        "F4": (234, [0, 1, -26, 198, -768, 1923, -4128, 6438, -8070, 4560]),
        "E6": (
            702,
            [
                0,
                1,
                -25,
                226,
                -1390,
                5110,
                -Q(30227, 2),
                Q(67925, 2),
                -67036,
                105190,
                -150220,
                179578,
                -95900,
            ],
        ),
    }[g]
    v += [0] * (len(v) - 1)
    assert p == [a * (b + c) for b, c in zip(v, v[::-1], strict=True)], (g, p)


def run(g, r, show=False):
    a = marginal(g, r, (1,) * r)
    assert a == marginal(g, r, tuple(range(2, r + 2)))
    name = g + str(r)
    for label, w in a.items():
        p = kernel(w)
        assert p == laguerre(w)
        assert integrals(p) == (sum(w) / 4, 0)
        if label == max(a):
            published(name, p)
            u = weak(w, 6)
            assert u[0] == 2 * sum(p) / 2 ** len(p)
            print(name, "long", sum(w), "height", len(w), "charge one", *u[:4])
            if show:
                print("weights", *w)
        if g == "C" and label == max(a):
            assert w == (1,) * r
            u = weak(w, r + 1)
            assert not any(u[: r - 1]) and u[r - 1] == -r * moment(r + 1) * 2 / 4**r
        if len(a) > 1:
            b = marginal({"C": "B", "B": "C", "F": "F", "G": "G"}[g], r, (1,) * r)
            assert b[max(a) // label] == w
    return a


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    for g, low, hi in [
        ("A", 2, 9),
        ("B", 2, 10),
        ("C", 2, 10),
        ("D", 4, 10),
        ("E", 6, 8),
        ("F", 4, 4),
        ("G", 2, 2),
    ]:
        for r in range(low, hi + 1):
            run(g, r, g in "EFG")
