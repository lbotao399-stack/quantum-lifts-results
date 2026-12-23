"""Separate the mixed scalar product from the unique terminal relation."""

from blocks import ALG
import sys

sys.path.insert(0, str(ALG / "sp_product_family_20261221"))
from marked import t, power, evaluate, INV, vol2, area, G, factor  # noqa: E402
from math import factorial, prod
from fractions import Fraction as Q
from itertools import permutations
from collections import Counter
from flint import fmpq_mat

m = (6, 2, 2)
XY = (1, 1, 0, 0)
WW = (0, 0, 0, 2)
XW = (1, 0, 0, 1)
YW = (0, 1, 0, 1)


def test(shape, i, j, d):
    Z = (0,) * 4
    n = len(shape)
    mult = prod(factorial(k) for k in Counter(shape).values())
    f = Counter()
    for p in permutations(range(4)):
        u = [Z] * n
        for a, b in zip(d, p):
            u[a] = t.sing(4, b)
        for q in permutations(range(4)):
            v = u[:]
            for a, b in zip(d, q):
                v[a] = t.add(v[a], t.sing(4, b))
            for x, y, sg in [(i, j, 1), (j, i, -1)]:
                w = v[:]
                w[x] = t.add(w[x], t.sing(4, 0))
                w[y] = t.add(w[y], t.sing(4, 1))
                z = tuple(
                    t.add(h, t.sing(4, 0, length - sum(h)))
                    for h, length in zip(w, shape)
                )
                if min(min(h) for h in z) < 0:
                    continue
                repeats = prod(factorial(k) for k in Counter(z).values())
                f[t.trmul(z, ())] += Q(
                    sg * t.sign(p) * t.sign(q) * repeats, mult * prod(map(t.multi, z))
                )
    return {k: v for k, v in f.items() if v}


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def build(poly, kind):
    o = Counter()
    # All retained profiles contain at least five traces.
    # kind 0 spectator XY times mixed WW. 1,2 two mixed paths.
    first, second = (WW, XY) if kind < 2 else (XW, YW)
    for w, v in t.labels(m).items():
        if sum(w) > 4:
            continue
        for h, p in t.expand(sub(m, w)).items():
            if len(h) < 3:
                continue
            c = evaluate(poly, t.times(v, p)) * Q(1, 32)
            if not c:
                continue
            d = t.add(w + (0,), first)
            if not kind:
                o[t.trmul(h, (d, second))] += c
            else:
                o[t.trmul(h, (t.add(d, second),))] -= (sum(w) + 1) * c
        if not kind:
            continue
        for z, u in t.labels(sub(m, w)).items():
            if sum(w) + sum(z) > 4:
                continue
            for h, p in t.expand(sub(sub(m, w), z)).items():
                if len(h) < 3:
                    continue
                c = evaluate(poly, t.times(t.times(v, u), p)) * Q(1, 32)
                if c:
                    o[
                        t.trmul(h, (t.add(w + (0,), first), t.add(z + (0,), second)))
                    ] += c
    return o


def lower(poly):
    out = Counter()
    for w, n in poly.items():
        for k, c in G[0, 0].items():
            u = sub(w, k)
            if min(u) >= 0:
                out[u] += (
                    c * n * prod(factorial(i) // factorial(j) for i, j in zip(w, u))
                )
    return out


def run():
    shape = (4, 2, 2, 2, 2, 2)
    first = test(shape, 0, 4, (0, 1, 2, 3))
    second = test(shape, 0, 5, (1, 2, 3, 4))

    def readings(poly, kind):
        col = build(poly, kind)
        return tuple(
            sum(f.get(k, 0) * v for k, v in col.items()) for f in [first, second]
        )

    initial = t.times(vol2, power(INV[0, 0], 2))
    radial = t.times(area, power(INV[0, 0], 3))
    x, y = readings(initial, 0), readings(radial, 0)
    relation = readings(initial, 1)
    assert relation == readings(initial, 2)
    assert (
        relation == (Q(-21, 32), 0)
        and x == (Q(-21, 2), Q(-63, 4))
        and y == (Q(-63, 4), Q(-189, 8))
    )
    for col in (x, y):
        m = fmpq_mat([[str(a), str(b)] for a, b in zip(relation, col)])
        assert m.det() > 0
        print("two scalar probes", *relation, *col, "minor", m.det())
    for q in range(2, 10):
        a, b = 1, 0
        poly = t.times(vol2, power(G[0, 0], q))
        for j in range(q, 2, -1):
            a, b = 2 * j * (2 * j + 5) * a, a + 2 * (j + 1) * (2 * j + 3) * b
            poly = lower(poly)
        assert a > 0 and b >= 0 and factor(q) > 0
        # Direct differentiation uses the original H,E,F differential.
        assert readings(poly, 0) == tuple(
            factor(q) * (a * i + b * k) for i, k in zip(x, y)
        )
        print("orthogonal rank", q + 3, "coefficients", a, b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
