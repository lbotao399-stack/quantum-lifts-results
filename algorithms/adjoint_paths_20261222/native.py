"""Independent native cochain counts by Euclidean Weyl denominators."""

from collections import Counter
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "frontier_20261220"))
from native_counts import terms, decompositions, decompose


@cache
def roots(group):
    if group == "C3":
        return tuple(
            a
            for a in product(range(-2, 3), repeat=3)
            if sum(i * i for i in a) in (2, 4)
        )
    assert group in ("D4", "F4")
    long = tuple(a for a in product((-2, 0, 2), repeat=4) if sum(i * i for i in a) == 8)
    if group == "D4":
        return long
    short = tuple(
        a for a in product((-2, 0, 2), repeat=4) if sum(i * i for i in a) == 4
    )
    return long + short + tuple(product((-1, 1), repeat=4))


def orbit(w):
    return tuple(sorted(map(abs, w), reverse=True))


@cache
def denominator(group):
    z = (0,) * len(roots(group)[0])
    q = Counter({z: 1})
    for a in roots(group):
        if a > z:
            for x, n in list(q.items()):
                if n:
                    q[tuple(i + j for i, j in zip(a, x))] -= n
            q = Counter({k: v for k, v in q.items() if v})
    assert len(q) == dict(C3=48, D4=192, F4=1152)[group] and set(q.values()) == {-1, 1}
    r = Counter()
    for x, n in q.items():
        r[orbit(x)] += n
    return tuple((a, m) for a, m in r.items() if m)


@cache
def offsets(group, k):
    if group == "C3":
        # A reflection interchanges the two roots differing in their last entry.
        r = [(a, 1) for a in roots(group) if max(map(abs, a)) == 1]
        if k % 2 == 0:
            r.extend(
                (a, 2) for a in product((-1, 0, 1), repeat=3) if sum(map(abs, a)) == 1
            )
    else:
        r = [(a, 1) for a in roots(group)]
    return tuple((tuple(i * k for i in a), m) for a, m in r)


@cache
def advance(group, k, w):
    n = Counter({w: 2 if group == "C3" and k % 2 else 4})
    for a, m in offsets(group, k):
        n[orbit(tuple(i + j for i, j in zip(a, w)))] += m
    return n.items()


@cache
def coefficient(group, cycles, w):
    if not cycles:
        return int(not any(w))
    r = sum(cycles) * (1 if group == "C3" else 2)
    if w[0] > r or sum(w) > 2 * r:
        return 0
    k = cycles[0]
    return sum(m * coefficient(group, cycles[1:], v) for v, m in advance(group, k, w))


@cache
def colour(group, cycles):
    return sum(m * coefficient(group, cycles, w) for w, m in denominator(group))


@cache
def mult(group, y):
    n = Counter()
    for c in decompositions(y):
        v = (-1) ** (y - len(c)) * colour(group, c) * factorial(y)
        for k, r in Counter(c).items():
            v //= k**r * factorial(r)
        for bits in product((0, 1), repeat=len(c)):
            u = tuple(k for k, b in zip(c, bits) if b)
            n[u] += (-1) ** (len(c) - len(u)) * v
    return [(v, *terms(k)) for k, v in n.items() if v]


@cache
def raw(group, y, q):
    r, s, i, j, k = q
    n = sum(v * a[r] * a[s] * b[i] * b[j] * b[k] for v, a, b in mult(group, y))
    assert n % factorial(y) == 0
    return n // factorial(y)


def native(group, y, q, sign):
    n = raw(group, y, q)
    if group == "D4":
        n += sign * raw("C3", y, q)
        assert not n % 2
        n //= 2
    else:
        assert sign == 1
    assert n >= 0
    return n


if __name__ == "__main__":
    for group in ("D4", "C3", "F4"):
        for y in range(15):
            mult(group, y)
            print(
                group, y, colour(group, (1,) * y), coefficient.cache_info(), flush=True
            )
