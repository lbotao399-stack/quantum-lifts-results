"""Second image and the isolated cubic on the chosen three-colour products.

The calculation over the integers tests the two independent polarization
steps. The Q0 Q2 calculation on the initial cochain is in su3_edge_20261224.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb
from groups import GROUPS, fixed, tag, eigen
from mixed import rank, basis


def counts(x):
    return tuple(x.count(i) for i in range(3))


@cache
def mon(n):
    return tuple(counts(x) for x in basis(n))


def shift(w, i, k=1):
    return tuple(v + (j == i) * k for j, v in enumerate(w))


def test_column(x, order):
    """Polarize x^alpha with q the identity form. Clear the denominators."""
    a = sum(x)
    v = Counter()
    for i in range(3):
        # Key is the resulting x monomial and the new y labels.
        if order == 1:
            v[shift(x, i), (i,)] += a
        else:
            v[x, (i, i)] += a * (a - 1)
        if not x[i]:
            continue
        z = shift(x, i, -1)
        for j in range(3):
            if order == 1:
                v[shift(z, j, 2), (i,)] -= x[i]
            else:
                t = tuple(sorted((i, j)))
                v[shift(z, j), t] -= 2 * (a - 1) * x[i]
                if z[j]:
                    r = shift(z, j, -1)
                    for k in range(3):
                        v[shift(r, k, 2), t] += x[i] * z[j]
    return v


def gram(a):
    n = len(mon(a))
    r = [rank([test_column(x, k) for x in mon(a)]) for k in [1, 2]]
    assert r == [n - int(a % 2 == 0), n]
    print("Gram", a, n, *r)


def square(a):
    # Count the choices of two labelled slots of the FIRST monomial left
    # on the simple block. All remaining slots and the quadratic are free.
    blocks = defaultdict(list)
    for x, y in product(basis(a), basis(2)):
        blocks[counts(x + y)].append((x, y))
    assert len(blocks) == comb(a + 4, 2)
    total = [0, 0, 0]
    size = 0
    for w, labels in sorted(blocks.items()):
        ts = []
        for x, y in labels:
            c = Counter()
            for i in range(a):
                for j in range(i):
                    c[
                        tuple(sorted(x[:j] + x[j + 1 : i] + x[i + 1 :] + y)),
                        (x[j], x[i]),
                    ] += 1
            assert set(c) <= set(labels) and c.total() == comb(a, 2)
            ts.append(c)
        assert rank(ts) == len(labels)
        # Separate the three rational eigenvalues on each weight.
        mult = []
        for i in range(3):
            e = (-1) ** i * comb(a - i, 2 - i)
            adj = []
            for z, c in zip(labels, ts):
                v = c.copy()
                v[z] -= e
                adj.append(v)
            m = len(labels) - rank(adj)
            total[i] += m
            mult.append(m)
        assert sum(mult) == len(labels)
        if a == 12 and w == (5, 5, 4):
            assert mult == [1, 2, 3]
            print("balanced", w, len(labels), mult, comb(a, 2) * (a - 1) ** 2)
        size += len(labels)
    assert size == 6 * comb(a + 2, 2)
    assert total == [(a + 3 - 2 * i) * (i + 1) * (a + 4 - i) // 2 for i in range(3)]
    print("two-slot map", a, len(blocks), size, total)


def projected(g, a):
    # First take the orbit alone, then the three irreducible product types.
    n = fixed(g, a, 0)
    t = [fixed(g, a + 2 - 2 * i, i) for i in range(3)]

    def key(x):
        return x[0] - x[1]

    assert n == sum(eigen(g, key(x)) for x in mon(a))
    assert sum(t) == sum(eigen(g, key(x) + key(y)) for x, y in product(mon(a), mon(2)))
    return (n, *t, sum(t))


def octahedral():
    # Direct signed permutations on monomial orbits, including signs on
    # repeated powers. No use of a rotation character.
    from itertools import permutations

    elements = []
    for p in permutations(range(3)):
        for z in product((-1, 1), repeat=3):
            sign = (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i))
            if sign * z[0] * z[1] * z[2] == 1:
                elements.append((p, z))
    assert len(elements) == 24

    def direct(m):
        columns = []
        for x, y in product(mon(12), mon(m)):
            v = Counter()
            for p, z in elements:
                k = tuple((x[i], y[i]) for i in p)
                v[k] += (
                    z[0] ** (x[0] + y[0])
                    * z[1] ** (x[1] + y[1])
                    * z[2] ** (x[2] + y[2])
                )
            columns.append(v)
        return rank(columns)

    n, *_, h = projected(("O", 0), 12)
    assert (direct(0), direct(2)) == (n, h)
    print("octahedral direct", n, h)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for a in (3, 12, 13, 16):
        gram(a)
        square(a)
    print("group at 72 then three channels and total at 76")
    for g in GROUPS:
        print(tag(g), *projected(g, 12))
    octahedral()
