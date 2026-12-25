"""Isolate the double-trace coefficient and the anomalous trace for any symmetric cubic."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from checks12 import words, representatives, relations
from couplings import add
from covariant import leading, traceless
from leigh import normal, split
from massey.konishi import anomaly
from singlet12 import operators
from traces18 import rank, integral

MONOMIALS = tuple(combinations_with_replacement(range(3), 3))


def sign(t):
    if sorted(t) != [0, 1, 2]:
        return 0
    return 1 if tuple(t) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1


def current(w):
    """Coefficient matrix of H times the ordinary length-two current."""
    if sorted(map(len, w)) != [2, 3]:
        return {}
    t, u = sorted(w, key=len)
    i, j = sorted(k for k, p, m in t)
    if not i < 3 <= j < 6:
        return {}
    a = sign([k for k, p, m in u])
    return {(j - 3, i): Fraction(a, 2)} if a else {}


def witness(w):
    """The two dotted functionals in coordinates T and HS."""
    scalars = [i for t in w for i, p, m in t if i < 3]
    spins = [p - m for t in w for i, p, m in t if i == 7]
    assert spins in ([-1, 1], [1, -1])
    s = sign(scalars) * spins[1]
    if len(w) == 1:
        return Fraction(s, 12), 0
    if all(len({k < 3 for k, p, m in t}) == 1 for t in w):
        return 0, Fraction(s, 2)
    return 0, 0


def pair(v):
    a = b = 0
    for w, x in v.items():
        t, d = witness(w)
        a += x * t
        b += x * d
    return a, b


def jet_test():
    x = representatives((3, 1, 1), 4)
    raw = representatives((3, 1, 1), 5)
    t, s = operators()[2:5:2]
    assert pair(t) == (1, 0) and pair(s) == (0, 1)
    cols = []
    for v in x:
        a = {}
        for w, c in v.items():
            add(a, c, split(w, 4, None, 0))
        cols.append(integral(a))
        if a:
            assert pair(a) == (0, 0)
    assert (
        rank(cols) == 26 and rank(cols + [integral(t), integral(s)]) == len(raw) == 28
    )
    print(
        "Derivative relations alone",
        rank(cols),
        "out of",
        len(raw),
        "remaining coordinates T, H S",
    )
    # One dual and four scalars. Test every unprojected trace position.
    src = words((6, 0, 0), 5)
    for w in src:
        u = current(w)
        trace = sum(a for (i, j), a in u.items() if i == j)
        for n in (4, 5, 8):
            a, b = pair(anomaly(w, n))
            assert n * b - 6 * a == 4 * n * n * trace
            if len(w) > 1:
                assert not a
            else:
                assert not trace and n * b == 6 * a
        assert pair(anomaly(w, 4))[1] == pair(anomaly(w, 5))[1] or len(w) > 1
    print("Trace test on all", len(src), "source words at three colour parameters")


def potential(w, mon):
    """Contribution of one symmetrized cubic to the split on the two source rows."""
    out = {}
    for j, t in enumerate(w):
        for k, (i, p, m) in enumerate(t):
            if not 3 <= i < 6:
                continue
            assert not p + m
            weight = mon.count(i - 3)
            if not weight:
                return out
            s = list(mon)
            s.remove(i - 3)
            e = (-1) ** sum(x == 7 for tr in w[:j] + (t[:k],) for x, p, m in tr)
            for a, b in (s, s[::-1]):
                h = ((a, 0, 0), (b, 0, 0))
                for u, c in (
                    ((t[:k] + h + t[k + 1 :],), 1),
                    ((t[:k] + t[k + 1 :], h), -Fraction(1, 4)),
                ):
                    z, f = normal(w[:j] + u + w[j + 1 :])
                    if f:
                        add(out, Fraction(f * e * weight, 2) * c, {z: 1})
    return out


def variation(v, terms):
    out = {}
    for w, c in v.items():
        for mon, y in terms.items():
            add(out, c * y, potential(w, mon))
    return out


def orbit(w, include_trace):
    def image(i, j):
        out = {}
        for m, c in w.items():
            if i in m:
                x = list(m)
                x.remove(i)
                add(out, c * m.count(i), {tuple(sorted(x + [j])): 1})
        return out

    a = [image(i, j) for i, j in permutations(range(3), 2)]
    d = [image(i, i) for i in range(3)]
    return a + (
        d if include_trace else [add(d[i].copy(), -1, d[i + 1]) for i in range(2)]
    )


def length_three(w):
    """Read the H coefficient of a pair of cubic traces by antisymmetrizing one."""
    out = {}
    if sorted(map(len, w)) == [3, 3]:
        for x, y in (w, w[::-1]):
            e = sign([i for i, p, m in x])
            if e:
                key = tuple(sorted(i for i, p, m in y))
                add(out, Fraction(e, 2), {key: 1})
    return out


def coefficients():
    for w in words((3, 1, 1), 4):
        for m in MONOMIALS:
            assert pair(potential(w, m)) == (0, 0)
    for w in words((6, 0, 0), 5):
        for m in MONOMIALS:
            v = {}
            for k, c in potential(w, m).items():
                add(v, c, length_three(k))
            compare = {}
            for (i, j), x in current(w).items():
                if i not in m:
                    continue
                q = list(m)
                q.remove(i)
                add(compare, x * m.count(i), {tuple(sorted(q + [j])): 1})
            assert v == compare
    print(
        "Both projections tested for each of the ten coefficients on both source rows."
    )


def dim(v):
    return rank(list(map(integral, v)))


def singular():
    a = representatives((6, 0, 0), 5)
    rel = relations((6, 0, 0), 6, 4)
    cov = traceless(leading)

    def mon(s):
        return tuple(sorted("XYZ".index(i) for i in s))

    measured = []
    for name, terms in [
        ("smooth", ["XXX", "YYY", "ZZZ"]),
        ("node", ["XXX", "YYY", "XYZ"]),
        ("cusp", ["XXX", "YYZ"]),
        ("conic and secant", ["XYZ", "ZZZ"]),
        ("conic and tangent", ["XXY", "XZZ"]),
        ("triangle", ["XYZ"]),
        ("concurrent lines", ["XXX", "YYY"]),
        ("double line", ["XXY"]),
        ("triple line", ["XXX"]),
        ("zero", []),
    ]:
        w = Counter(mon(s) for s in terms)
        d = [variation(v, w) for v in a]
        f = []
        for v, q in zip(a, d, strict=True):
            x = {}
            for k, c in v.items():
                add(x, c, anomaly(k, 4))
            t, s = pair(x)
            f.append(q | {(): t, ((),): s})
        classical = dim(d) + 10 - dim(d + rel)
        quantum = dim(f) + 10 - dim(f + rel)
        assert classical == dim(orbit(w, True))
        assert quantum == dim(orbit(w, False)) == dim([variation(v, w) for v in cov])
        measured.append((classical, quantum))
        print(name, "tree and quantum outside", classical, quantum)
    assert measured == [
        (9, 8),
        (9, 8),
        (8, 8),
        (8, 7),
        (7, 7),
        (7, 6),
        (6, 6),
        (5, 5),
        (3, 3),
        (0, 0),
    ]


def run():
    jet_test()
    coefficients()
    singular()


if __name__ == "__main__":
    run()
