"""Two first derivatives of the adjoint blowup equation. No use of a lattice correlator."""

from fractions import Fraction
from math import prod, isqrt, ceil
from functools import cache
from flint import fmpq as Q, nmod
from marginal import system, dot


def monomial(x, b):
    return prod(u**i for u, i in zip(x, b, strict=True))


@cache
def group(g, r):
    form, sets = system(g, r)
    high = max(sets)
    roots = {a: high // length for length, seq in sets.items() for a in seq}
    simple = [tuple(int(i == j) for j in range(r)) for i in range(r)]
    action = [tuple(2 * v // form[i][i] for v in row) for i, row in enumerate(form)]
    metric = [
        [a * roots[x] for a, x in zip(row, simple, strict=True)] for row in action
    ]
    assert all(tuple(row) == b for row, b in zip(metric, zip(*metric), strict=True))
    coroot = {}
    for a, n in roots.items():
        row = tuple(dot(u, a) for u in form)
        coroot[a] = tuple(2 * i // dot(row, a) for i in row)
        assert dot(coroot[a], a) == 2
    return roots, coroot, action, metric


def lattice(matrix, bound):
    # Complete the square in the first coordinate and recurse on the Schur complement.
    if not matrix:
        yield ()
        return
    d = matrix[0][0]
    assert d > 0
    rest = [
        [x - a * b / d for x, b in zip(row[1:], matrix[0][1:], strict=True)]
        for row, a in zip(matrix[1:], matrix[0][1:], strict=True)
    ]
    for v in lattice(rest, bound):
        mid = -dot(matrix[0][1:], v) / d
        rem = bound - dot(v, tuple(dot(row, v) for row in rest))
        radius = isqrt(int(rem / d)) + 1
        for i in range(ceil(mid) - radius, ceil(mid) + radius + 1):
            if d * (i - mid) ** 2 <= rem:
                yield (i, *v)


def fluxes(g, r, top):
    _, _, action, metric = group(g, r)
    for nu in lattice([[Fraction(c) for c in row] for row in metric], 2 * top):
        k = dot(nu, tuple(dot(row, nu) for row in metric))
        assert 0 <= k <= 2 * top and not k % 2
        shift = tuple(dot(v, nu) for v in zip(*action))
        yield k // 2, shift, sum(nu)


def bracket(x):
    return x - 1 / x


def shift(z, w, powers):
    return tuple(u * w**i for u, i in zip(z, powers, strict=True))


def answers(g, r, z, A, B, top):
    # A=e^(E/2), B=e^(F/2), z_i=e^(alpha_i.u/2).
    roots, coroot, _, _ = group(g, r)
    zero = A * 0
    d = [zero] * (top + 1)
    response = [zero] * (top + 1)
    if not top:
        return d, response
    zroot = {a: monomial(z, a) for a in roots}
    for a, n in roots.items():
        if n > top:
            continue
        h = coroot[a]
        string = [(x, dot(b, h)) for b, x in zroot.items() if b != a and dot(b, h)]
        for sign in (1, -1):
            v = zroot[a] ** sign
            for p in range(1, top // n + 1):
                s = A**p
                ratio = prod(
                    bracket(x * s ** (sign * m)) / bracket(x) for x, m in string
                )
                high = s ** sum(m for x, m in string) if sign == 1 else 0
                for q in range(1, top // (p * n) + 1):
                    k = n * p * q
                    t = B**q
                    wall = 1 / (1 - (v * s * t) ** (-2))
                    d[k] += wall - int(sign > 0)
                    response[k] += bracket(t / s) / bracket(s * t) * (ratio * wall - high)
    return d, response


def edge(z, A, B, M, roots, c):
    # Direct finite edge products. M is exp(adjoint mass shift).
    X, Y = A ** (-2), B ** (-2)
    value, deriv = A**0, A * 0
    for b in roots:
        a = dot(c, b)
        if not a:
            continue
        sign = 1 if a > 0 else -1
        v = monomial(z, b) ** (-2)
        for j in (0, 1):
            power = sign * (1 - 2 * j)
            for i in range(abs(a) - j):
                for h in range(abs(a) - j - i):
                    s = v * X ** (sign * (i + j)) * Y ** (sign * (h + j))
                    w = s * M**power
                    value *= (1 - w) / (1 - s)
                    deriv -= power * w / (1 - w)
    return value, deriv


def run(g, r, top, prime=0):
    cast = (lambda x: nmod(x, prime)) if prime else Q
    z = tuple(map(cast, [5, 7, 11, 13, 17, 19, 23, 29][:r]))
    A, B = cast(2), cast(3)
    roots, _, _, _ = group(g, r)
    z0 = A * 0
    d, response = answers(g, r, z, A, B, top)
    assert d[1] and response[1]
    counts = [0] * (top + 1)
    value = [z0] * (top + 1)
    test0 = [z0] * (top + 1)
    test1 = [z0] * (top + 1)
    for k, c, h in fluxes(g, r, top):
        counts[k] += 1
        v, w = edge(z, A, B, A**0, roots, c)
        assert v == 1
        y = B ** (-2)
        b, f = edge(z, A, B, y, roots, c)
        zS = shift(z, B, c)
        zN = shift(z, A, c)
        assert b == prod(
            (1 - monomial(zS, a) ** (-2)) / (1 - monomial(z, a) ** (-2)) for a in roots
        )
        value[k] += (b - 1) * y ** (-h)
        test0[k] += w
        test1[k] += (b * (f - h) + h) * y ** (-h)
        dS, lS = answers(g, r, zS, A / B, B, top - k)
        dN, _ = answers(g, r, zN, A, B / A, top - k)
        for i in range(1, top - k + 1):
            test0[k + i] += dS[i] + dN[i] - d[i]
            test1[k + i] += (b * (lS[i] - dN[i]) - response[i]) * y ** (-h)
    assert counts[0] == 1 and counts[1] == 2 * sum(n == 1 for n in roots.values())
    for j, vec in enumerate((value, test0, test1)):
        for k, x in enumerate(vec):
            assert not x, (g, r, j, k, str(x)[:250])
    print(
        g + str(r),
        prime or "rational",
        "through",
        top,
        "flux shells",
        *counts,
        "all zero",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for g, r, top in [
        ("A", 3, 5),
        ("B", 4, 4),
        ("C", 4, 5),
        ("D", 4, 4),
        ("G", 2, 9),
        ("F", 4, 4),
    ]:
        run(g, r, top)
    for prime in (1000000007, 1000000009):
        for g, r, top in [
            ("G", 2, 15),
            ("F", 4, 6),
            ("E", 6, 3),
            ("E", 7, 2),
            ("E", 8, 2),
        ]:
            run(g, r, top, prime)
