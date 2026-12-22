"""Independent Cartan evaluations of two scalar classes and all polarized products."""

from itertools import product
from math import prod
from random import Random
from flint import fmpz_mat
from functools import cache


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


roots = {x for x in product((-2, 0, 2), repeat=4) if dot(x, x) in (4, 8)}
roots.update(product((-1, 1), repeat=4))
assert len(roots) == 48


def string(u, v, sign):
    n = 1
    while tuple(x + sign * n * y for x, y in zip(v, u)) in roots:
        n += 1
    return n - 1


pairs = {
    (u, v): dot(u, u) * (string(u, v, -1) + 1) * string(u, v, 1)
    for u in roots
    for v in roots
    if string(u, v, 1)
}
assert all(pairs[v, u] == w for (u, v), w in pairs.items())


@cache
def products(n, m, last=(2, 0)):
    if n < 0 or m < 0:
        return []
    if not n and not m:
        return [()]
    return [
        ((d, i),) + t
        for d in (2, 6, 8, 12)
        if d <= n
        for i in range(min(m, d) + 1)
        if (d, i) >= last
        for t in products(n - d, m - i, (d, i))
    ]


def rows(x, y, n, m):
    a = {u: dot(u, x) for u in roots}
    b = {u: dot(u, y) for u in roots}
    p = {
        (d, i): sum(a[u] ** (d - i) * b[u] ** i for u in roots)
        for d in (2, 6, 8, 12)
        for i in range(min(m, d) + 1)
    }
    q = [prod(p[i] for i in t) for t in products(n, m)]
    add = [
        sum(
            w * (a[u] * b[v] - b[u] * a[v]) ** m * a[u] ** k * a[v] ** (n - 2 * m - k)
            for (u, v), w in pairs.items()
        )
        for k in range(1 + n - 2 * m)
    ]
    return q, add


if __name__ == "__main__":
    rng = Random(7114)

    def variable():
        return tuple(rng.randrange(-5, 6) for _ in range(4))

    points = [(variable(), variable()) for i in range(40)]
    for n, m in [(8, 4), (12, 3)]:
        q, a = zip(*(rows(x, y, n, m) for x, y in points))
        start = fmpz_mat(q).rank()
        test = [
            fmpz_mat([v + [w[k]] for v, w in zip(q, a)]).rank()
            for k in range(len(a[0]))
        ]
        print(n, m, len(q[0]), start, test)
        assert start == len(q[0]) and test[0 if n == 8 else 1] == start + 1
