"""Evaluate the three functionals on labelled trace slots without enumerating trace polynomials."""

from itertools import permutations, product
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import comb, factorial, prod


def s(p):
    return (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])


@cache
def symmetric(x):
    if not x:
        return {(): Q(1)}
    z = Counter()
    for j in range(1, len(x)):
        for t, f in symmetric(x[1:j] + x[j + 1 :]).items():
            z[tuple(sorted((tuple(sorted((x[0], x[j]))),) + t))] += f / (len(x) - 1)
    return z


@cache
def pairing(pairs):
    # Differentiate by the ordered two determinant factors and r copies of G_11.
    r = len(pairs) - 3

    def deriv(p, q, k):
        h = [0] * 9
        for i in range(3):
            h[3 * i + p[i]] += 1
            h[3 * i + q[i]] += 1
        h[0] += 2 * k
        h[1] += r - k
        h[2] += r - k
        return tuple(h), s(p) * s(q) * 2**r * comb(r, k) * prod(factorial(i) for i in h)

    f = Counter()
    for p in permutations(range(3)):
        for q in permutations(range(3)):
            for k in range(r + 1):
                h, m = deriv(p, q, k)
                f[h] += m
    z = 0
    for orient in product(range(3), repeat=len(pairs)):
        h = [0] * 9
        for (i, j), k in zip(pairs, orient):
            h[i * 3 + k] += 1
            h[j * 3 + (0, 2, 1)[k]] += 1
        z += f[tuple(h)] * 2 ** orient.count(0)
    return Q(z, 2 ** len(pairs))


def one(shape, d, b, kind):
    # d carries two fourth labels, b the optional quadratic spectator
    if d >= 4 or d == b or (kind == 0 and shape[d] != 2):
        return 0
    V = [j for j in range(len(shape)) if j not in (d, b)]
    if b is not None and shape[b] != 2:
        return 0
    denom = prod(factorial(k) for k in Counter(shape[j] for j in V).values())
    coeff = Q((-1) ** len(V), denom * prod(shape[j] for j in V))
    if kind:
        coeff *= Q(2, comb(shape[d], 2))
    value = 0
    for p in permutations(range(3)):
        for q in permutations(range(3)):
            z = {(): Q(1)}
            for i, l in enumerate(shape):
                if i >= 4 or i == d:
                    terms = (0,) * (l - 2 * (i == d))
                else:
                    j = i - int(i > d)
                    terms = (p[j], q[j]) + (0,) * (l - 2)
                if i == b:
                    if any(terms):
                        z = {}
                        break
                    continue
                a = Counter()
                for x, n in z.items():
                    for y, m in symmetric(terms).items():
                        a[tuple(sorted(x + y))] += n * m
                z = a
            value += s(p) * s(q) * sum(n * pairing(x) for x, n in z.items())
    return value * coeff


def entry(shape, kind):
    # choice of marked length contributes once. All its placements are averaged.
    # Distinct powers allow the marker on any length, so group by marked length.
    out = 0
    for l in set(shape):
        if kind == 0 and l != 2:
            continue
        blocks = []
        for i, a in enumerate(shape):
            if a != l:
                continue
            for j in range(len(shape)) if kind == 2 else [None]:
                if i == j or (j is not None and shape[j] != 2):
                    continue
                blocks.append(one(shape, i, j, kind))
        if blocks:
            out += sum(blocks, Q(0)) / len(blocks)
    return out


def second():
    return [
        [entry(shape, k) for k in range(3)]
        for shape in [(2,) * 6, (6, 2, 2, 2), (4, 4, 2, 2)]
    ]


if __name__ == "__main__":
    print(second())
