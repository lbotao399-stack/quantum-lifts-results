"""Independent exact integrations, retaining 1 and the scaled complementary error function."""

from fractions import Fraction as Q
from functools import cache
from math import factorial, comb
from diagrams import pairs
from marginal import kernel
from printed import add, shift


@cache
def moments(h, n):
    if n == 0:
        return {(0, 1): Q(1)}
    if n == 1:
        return {(1, 0): Q(2), (1, 1): -2 * h}
    return shift(add((2 * (n - 1), moments(h, n - 2)), (-2 * h, moments(h, n - 1))), 1)


def derivative(h, P):
    terms = []
    for (e, m), c in P.items():
        terms.append((e * c, {(e - 1, m): 1}))
        if m:
            terms.append((c, {(e - 1, 1): Q(1, 2), (e, 1): h * h, (e, 0): -h}))
    return add(*terms)


def sphere(p, q, n):
    h = p + q
    k = p * q
    d2 = h * h - 4 * k
    terms = []
    for j in range(n // 2 + 1):
        b = n // 2 - j
        a = Q(2 * k * k * d2**b, h * 4**j * factorial(j) * factorial(2 * b + 1))
        # d2 times the h derivative at fixed k
        f = shift(moments(h, n), -j)
        df = add(((2 * b * h - Q(d2, h)), f), (-d2, shift(moments(h, n + 1), -j)))
        terms.extend([(4 * (h * h - 2 * k) * a, f), (2 * h * a, df)])
    m = add((Q(1, k * k * (1 + (p == q))), add(*terms)))
    v = derivative(h, m)
    return shift(add((Q(1, 4), derivative(h, v)), (-k, v)), 2)


@cache
def fractions(n):
    a = kernel((Q(),) * (n // 2) + (Q(1),))
    return {
        len(a) - j: sum(
            c * comb(i, j) * (-1) ** (i - j) for i, c in enumerate(a) if i >= j
        )
        for j in range(len(a))
    }


def lattice(p, q, top):
    J = [{(0, 0): Q(1, q)}, {(0, 1): Q(1)}]
    K = {(0, 0): Q(1, p)}
    for r in range(1, top + 4):
        K = add((1, K), (-1, J[r]))
        J.append(
            add(
                (1 - Q(1, 2 * r), J[r]),
                (Q(q * q, r), shift(add((1, J[r - 1]), (-1, J[r])), 1)),
                (-Q(p * p, r), shift(K, 1)),
            )
        )
    return {
        n: add(*[(Q(4, 1 + (p == q)) * v, J[i]) for i, v in fractions(n).items()])
        for n in range(1, top + 1, 2)
    }


def run(top, last):
    count = 0
    for k in range(1, last + 1):
        for p, q in pairs(k):
            actual = lattice(p, q, top)
            assert actual == lattice(q, p, top)
            for n, a in actual.items():
                b = sphere(p, q, n)
                assert a == b, (p, q, n, add((1, a), (-1, b)))
                count += 1
    print(
        "charges", last, "odd levels through", top, "full integral comparisons", count
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    run(19, 36)
