"""Direct tests of the two dimension arguments and the remaining low probes."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial, prod

import sympy as sp

import poles as po
from axial_tests import edges, grad
from projection import weights


def extra_bound():
    """One more equation on a dual annihilating the exceptional row at e=5."""
    B = {}
    cols = 0
    a = po.variable((3, 0, 0), 1)
    b = po.variable((3, 0, 0), 2)
    k = po.variable((2, 0, 0), 3)
    s = po.variable((4, 0, 0), 0)
    mon, sign = po.normal((a, b, k, k))
    cubic = po.normal((s, k, k, k))[0]
    for t in po.types(5, 3):
        count = 3 - sum(g for n, g in t) // 2
        for graph in po.basis(t):
            col = {}
            for w, c in graph.items():
                col = po.add(col, po.scale(po.high(w + (po.T,) * count, 8), c))
            x = 0 if count else 16 * sign * graph.get(mon, 0) - 36 * graph.get(cubic, 0)
            col = po.add(col, {(1000, ()): x})
            po.insert(B, col)
            cols += 1
    assert (cols, len(B)) == (47, 3)
    return [cols, len(B), cols - len(B)]


def gram_check(s):
    # Use the expanded determinant of X and sum over all literal colour-free
    # row assignments in monomials of X^t X. No Gram derivative formula used.
    U = {(): 1}
    for _ in range(s):
        a = Counter()
        for p in permutations(range(3)):
            sign = (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
            for u, c in U.items():
                a[tuple(sorted(u + tuple(3 * i + j for i, j in enumerate(p))))] += (
                    c * sign
                )
        U = a
    z = {k: c * prod(factorial(x) for x in Counter(k).values()) for k, c in U.items()}
    norm = sum(z[k] * v for k, v in U.items())
    n = 0
    # Symmetry under permuting the three columns.
    for key, x in grad(s).items():
        t = [edges[int(j)] for j in key]
        variants = [
            "".join(sorted(str(edges.index(tuple(sorted((p[a], p[b]))))) for a, b in t))
            for p in permutations(range(3))
        ]
        assert all(grad(s)[q] == x for q in variants)
        if min(variants) != key:
            continue
        v = 0
        for r in product(range(3), repeat=len(t)):
            w = tuple(sorted(3 * k + j for k, p in zip(r, t) for j in p))
            v += z.get(w, 0)
        assert F(v, norm) == x
        n += 1
    return n


def pairings(v):
    if not v:
        yield ()
        return
    for j in range(1, len(v)):
        for tail in pairings(v[1:j] + v[j + 1 :]):
            yield ((v[0], v[j]),) + tail


@cache
def power(t):
    # The angular operator in projection.py determines this independent
    # value directly from the three eigenvalues on the normalized slice.
    h = 9 - sum(t)
    return F((-1) ** h, factorial(h)) * sum(
        w * sum(p) ** h * prod(sum(x**i for x in p) for i in t) for p, w in weights(6)
    )


def cycles(a, b):
    # Overlay the two complete matchings. Each cycle contributes one trace.
    p = {j: i for i, j in a}
    p.update(a)
    q = {j: i for i, j in b}
    q.update(b)
    u = set(p)
    lengths = []
    while u:
        i = min(u)
        n = 0
        while i in u:
            u.remove(i)
            u.remove(p[i])
            i = q[p[i]]
            n += 1
        lengths.append(n)
    return tuple(sorted(lengths))


def polarization(t):
    # A pairing orbit under within-vertex symmetry and permutations of
    # indistinguishable labels. A pair of single ghosts is symmetric here
    # because exchanging them changes both exterior and alternating signs.
    order = tuple(i for i, (n, g) in enumerate(t) for _ in range(n))
    perms = [p for p in permutations(range(len(t))) if tuple(t[i] for i in p) == t]
    groups = {}
    for m in pairings(tuple(range(len(order)))):
        k = min(
            tuple(sorted(tuple(sorted((p[order[i]], p[order[j]]))) for i, j in m))
            for p in perms
        )
        groups.setdefault(k, []).append(m)
    orbits = list(groups.values())
    A = sp.Matrix(
        [[sum(power(cycles(a[0], x)) for x in b) for b in orbits] for a in orbits]
    )
    return A.rank()


def rank_checks():
    out = {}
    for e in range(5):
        for t in po.types(e, 4):
            if sum(g for n, g in t) == 8:
                continue
            degree = sum(n for n, g in t)
            assert degree <= 8
            out[str(t)] = polarization(t)
    assert sum(out.values()) == 26
    return out


def elementary(data):
    # At the pure specialization the paired-resolvent solution is determined
    # by v=1=u+2z/u^2. Independent series arithmetic over rational numbers.
    from projection import Series

    R = Series(7)
    z = [0, 1] + [0] * 6
    u = R.make(1)
    for _ in range(8):
        y = R.inv(u)
        u = R.add(1, R.mul(-2, z, y, y))
    y = R.inv(u)
    g = R.mul(y, R.add(1, R.mul(z, y, y, y)))
    c = R.mul(y, y)

    def log(a):
        f = R.add(a, -1)
        return R.add(*(R.mul(F((-1) ** (i + 1), i), *([f] * i)) for i in range(1, 8)))

    for N in (25, 26):
        T = R.add(R.mul(N, log(u)), R.mul(-1, log(R.add(1, R.mul(-4, z, y, y, y)))))
        for i in range(1, 8):
            k, w = data[i, "L"]
            assert (N * (i + 1) * k + w) * (-2) ** i == T[i]
            assert -3 * i * k * (-2) ** i == g[i]
            assert data[i, "00"][0] * (-2) ** i == c[i]
    return 42
