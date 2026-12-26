"""Cartesian adjoint fibres, orbit Euler factors and the first Fourier coefficients."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import factorial, prod
from marginal import dot, marginal, kernel, published


def signed(n, k):
    for indices in combinations(range(n), k):
        for w in product((-1, 1), repeat=k):
            u = [0] * n
            for i, x in zip(indices, w, strict=True):
                u[i] = x
            yield tuple(u)


def scale(a, n):
    return tuple(n * x for x in a)


def cartesian(g, r):
    if g in "EF":
        n = 8 if g == "E" else 4
        a = [scale(u, 2) for u in signed(n, 2)]
        a.extend(u for u in signed(n, n) if g == "F" or prod(u) == 1)
        if g == "F":
            a.extend(scale(u, 2) for u in signed(n, 1))
        if g == "E" and r < 8:
            a = [u for u in a if u[6] + u[7] == 0]
            if r == 6:
                a = [u for u in a if u[5] == u[6]]
    elif g in "AG":
        n = r + 1
        a = [u for u in signed(n, 2) if not sum(u)]
        if g == "G":
            a.extend(tuple(3 * x - sum(u) for x in u) for u in signed(n, 1))
    else:
        n = r
        a = list(signed(r, 2))
        if g in "BC":
            a.extend(scale(u, 1 if g == "B" else 2) for u in signed(r, 1))
    assert len(set(a)) == len(a) and set(a) == {scale(u, -1) for u in a}
    lengths = {dot(u, u) for u in a}
    # Squared norm of the ray after orthogonal projection to the root span.
    u = [43**j for j in range(n)]
    norm = Q(dot(u, u))
    if g in "AG":
        norm -= Q(sum(u) ** 2, n)
    elif g == "E" and r < 8:
        if r == 7:
            norm -= Q((u[6] + u[7]) ** 2, 2)
        else:
            norm += Q((u[5] + u[6] - u[7]) ** 2, 3) - dot(u[5:], u[5:])
    norm *= Q(min(lengths), 2)
    ray = {b: dot(b, u) for b in a}
    assert 0 not in ray.values() and len(set(ray.values())) == len(a)
    return ray, norm, max(lengths)


def orbit(alpha, ray, p, q, dim):
    # On the wall, store characters (perpendicular, E, F) multiplied by |alpha|^2.
    d = dot(alpha, alpha)
    v = ray[alpha]
    tangent = []
    counts = Counter()
    numerator = Counter()
    for beta, b in ray.items():
        pairing = dot(beta, alpha)
        perp = d * b - pairing * v
        numerator[perp, -pairing * p, -pairing * q] += 1
        numerator[perp, pairing * p, -pairing * q] -= 1
        m, rem = divmod(2 * pairing, d)
        assert not rem
        if m <= 0:
            continue
        if beta != alpha:
            counts[m] += 1
        for i in range(1, m * p + 1):
            for j in range(1, m * q + 1):
                tangent.append((perp, d * i - pairing * p, d * j - pairing * q))
    assert len(tangent) == dim
    got = Counter()
    for x, i, j in tangent:
        got[x, i, j] += 1
        got[x, i - d, j] -= 1
        got[x, i, j - d] -= 1
        got[x, i - d, j - d] += 1
    assert got == numerator
    assert tangent.count((0, 0, 0)) == tangent.count((0, 0, d)) == 1
    assert tangent.count((0, d, 0)) == tangent.count((0, d, d)) == 1
    assert Counter(tangent) == Counter((-x, d - i, d - j) for x, i, j in tangent)
    return tangent, tuple(counts[i] for i in (1, 2, 3))


def linear_product(factors):
    # First two nonzero-order slots about e=0 and an independent value at e=1/113.
    order, a, b, value = 0, 1, 0, 1
    for x, y in factors:
        value *= 113 * x + y
        if x == 0:
            order += 1
            assert y
            x, y = y, 0
        a, b = a * x, b * x + a * y
    assert value
    return order, a, b, value


def residue(alpha, ray, p, q, tangent):
    v = ray[alpha]
    d = dot(alpha, alpha)
    h = p + q
    delta = p - q
    num = []
    den = []
    # Set u = -(pE+qF) times the test ray divided by its alpha coordinate.
    # One missing numerator (derivative) and one missing denominator (orbit).
    for x, i, j in tangent:
        a = (i + j) * v - x * h
        b = (i - j) * v - x * delta
        if (x, i, j) != (0, 0, d):
            num.append((a - d * v, b + d * v))
        if (x, i, j) != (0, 0, 0):
            den.append((a, b))
    i, x, y, a = linear_product(num)
    j, z, w, b = linear_product(den)
    assert i == j + (p == q)
    # Compare at a separate non-round value using just the discriminant.
    s, t = 114 * p, 112 * q
    r = Q(t - s, t + s)
    for beta, u in ray.items():
        if beta > scale(beta, -1) and beta not in (alpha, scale(alpha, -1)):
            r *= 1 - Q(s * 2 * dot(alpha, beta) * v, (s + t) * d * u)
    assert Q(a, b) == r
    # Coefficient of the square of the ray parameter in -Z'_k(-F)/e.
    pole = -Q(v * v * x, h**3 * z)
    if i > j:
        return Q(0), pole
    return pole, pole * (Q(y, x) - Q(w, z) - Q(3 * delta, h))


def check(g, r, areas):
    ray, norm, high = cartesian(g, r)
    weights = marginal(g, r, (1,) * r)
    dim = len(ray) + r
    name = g + str(r)
    dual = {"A": r + 1, "B": 2 * r - 1, "C": r + 1, "D": 2 * r - 2, "F": 9, "G": 4}
    hv = {6: 12, 7: 18, 8: 30}[r] if g == "E" else dual[g]
    leading = Counter()
    total = 0
    for length in sorted(weights, reverse=True):
        n = max(weights) // length
        roots = [a for a in ray if dot(a, a) * n == high]
        assert len(roots) == 2 * sum(weights[length])
        K = kernel(weights[length])
        if n == 1 or g in "FG":
            published(name, K)
        counts = set()
        values = []
        for area in areas:
            k = n * area
            pole = quadratic = lattice = 0
            for p in range(1, area + 1):
                q, rem = divmod(area, p)
                if rem:
                    continue
                for alpha in roots:
                    tangent, c = orbit(alpha, ray, p, q, 2 * hv * k)
                    counts.add(c)
                    a, b = residue(alpha, ray, p, q, tangent)
                    pole += a
                    quadratic += b
                    total += 1
                t = Q(p, q)
                lattice += (
                    2 * sum(x * t**j for j, x in enumerate(K)) / (q * (1 + t) ** len(K))
                )
            assert not pole
            geom = -k * dim * quadratic / (4 * max(weights) * norm)
            assert geom == lattice, (name, k, geom, lattice)
            values.append(str(k) + "=" + str(geom))
            leading[k] += geom
        (c,) = counts
        print(name, "index", n, "roots", len(roots), "strings", *c, "leading", *values)
    if g in "FG":
        k = max(weights)
        print(name, "first simultaneous charge", k, "total", leading[k])
    return total


@cache
def partitions(k, low=1):
    if not k:
        return ((),)
    return tuple((i, *p) for i in range(low, k + 1) for p in partitions(k - i, i))


def bubbles(N):
    f = [1]
    for k in range(1, 26):
        sig = sum(Q(1, d) for d in range(1, k + 1) if not k % d)
        # Coloured partitions by positive part sizes.
        f.append(
            sum(
                prod(
                    factorial(m + N - 1) // (factorial(m) * factorial(N - 1))
                    for m in Counter(p).values()
                )
                for p in partitions(k)
            )
        )
        plain = coloured = 0
        for p in partitions(k):
            d = len(p)
            a = Q(
                (-1) ** (d - 1) * factorial(d - 1),
                prod(factorial(x) for x in Counter(p).values()),
            )
            plain += a
            coloured += a * prod(f[j] for j in p)
        assert plain == Q(1, k) and coloured == N * sig


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    checks = 0
    for g, r in (
        ("A", 3),
        ("B", 4),
        ("C", 4),
        ("D", 5),
        ("F", 4),
        ("G", 2),
        ("E", 6),
        ("E", 7),
        ("E", 8),
    ):
        checks += check(g, r, range(1, 7))
    print("signed orbit checks", checks)
    for N in (3, 4, 7):
        bubbles(N)
    print("point weights through 25 for 3, 4, 7 colours")
