"""Leigh–Strassler one-loop pair from the two Jacobians and ordered triangle."""

from collections import Counter
from fractions import Fraction
from functools import cache
from leigh import q, h, terms, split, ferm, normal
from math import factorial, comb
from itertools import product, combinations


def vertices(k, q, h):
    if k == 7:
        yield 7, 7, 1, False
    else:
        yield 7, k, 1, False
        yield k, 7, 2 * ferm[k] - 1, False
        for a, b, x, p in terms(k, 0, 0, q, h):
            yield a[0], b[0], x, p


dual = (3, 4, 5, 0, 1, 2, 7, 6)


@cache
def jac(k, last, q, h):
    # right derivative of split k, left derivative of split last
    d = Counter()
    for (a, b, r, p), (c, e, t, g) in product(vertices(k, q, h), vertices(last, q, h)):
        for i, j in product(range(2), repeat=2):
            u, v = (b, a) if i else (a, b)
            x, y = (e, c) if j else (c, e)
            if dual[u] != x:
                continue
            s = (-1) ** (ferm[u] * ferm[v] * (1 - i) + ferm[x] * ferm[y] * j)
            d[(v, i, p), (y, j, g)] += r * t * s * (1 if u in (3, 4, 5, 6) else -1)
    return tuple((a, b, c) for (a, b), c in d.items() if c)


def beta(w, x, y, z):
    # 2 int_{0<a<b<1} (1-a)^w a^x (1-b)^y b^z da db
    return sum(
        (-1) ** (i + j)
        * comb(w, i)
        * comb(y, j)
        * Fraction(2, (x + i + 1) * (x + i + z + j + 2))
        for i in range(w + 1)
        for j in range(y + 1)
    )


@cache
def coefficient(p, m, r, s):
    z = Counter()
    for i, j, k, last in product(
        range(p + 1), range(m + 1), range(r + 1), range(s + 1)
    ):
        a = i + k
        b = j + last
        c = p + r - a
        d = m + s - b
        f = beta(i + j, k + last, p + m - i - j, r + s - k - last)
        f /= (
            factorial(i)
            * factorial(j)
            * factorial(k)
            * factorial(last)
            * factorial(p - i)
            * factorial(m - j)
            * factorial(r - k)
            * factorial(s - last)
        )
        for x, y, t in [(1, 0, 1), (0, 1, -1)]:
            u = (a + x, b + y, c + y, d + x)
            z[u] += t * f * prod_fact(u)
    return tuple((k, r) for k, r in z.items() if r)


def prod_fact(u):
    x = 1
    for r in u:
        x *= factorial(r)
    return x


@cache
def wire(w, i, j, li, lj, pi, pj, n):
    # slot labels are integers, internal edges use -1 and -2
    seed = [([], 1)]
    for t in w:
        for f, x in seed:
            f.append([])
        for a in t:
            if a not in (i, j):
                for f, x in seed:
                    f[-1].append(a)
                continue
            u, r, p = (-1, li, pi) if a == i else (-2, lj, pj)
            block = [a, u] if r else [u, a]
            extra = []
            for f, x in seed:
                if p:
                    extra.append(([[u, a]] + [t.copy() for t in f], -Fraction(x, n)))
                f[-1].extend(block)
            seed += extra
    z = Counter()
    for f, r in seed:
        a = next(t for t in f if -1 in t)
        b = next(t for t in f if -2 in t)
        rest = [t for t in f if t is not a and t is not b]

        def after(v, i):
            k = v.index(i)
            return v[k + 1 :] + v[:k]

        if a is b:
            t = after(a, -1)
            k = t.index(-2)
            t0, t1 = t[:k], t[k + 1 :]
            concat = [t0, t1]
            tr = [t0 + t1]
        else:
            t0, t1 = after(a, -1), after(b, -2)
            concat = [t0 + t1]
            tr = [t0, t1]
        for v, y in [(concat, r), (tr, -Fraction(r, n))]:
            ts = rest + v
            if any(len(t) == 1 for t in ts):
                continue
            z[tuple(tuple(t) for t in ts if t)] += y * n ** ts.count([])
    return [(w, x) for w, x in z.items() if x]


def order(seq, par):
    return (-1) ** sum(
        a > b and par[a] and par[b] for j, a in enumerate(seq) for b in seq[j + 1 :]
    )


@cache
def one(v, n, q=q, h=h):
    typ = [a for t in v for a in t]
    par = [ferm[a[0]] for a in typ]
    it = iter(range(len(typ)))
    words = tuple(tuple(next(it) for _ in t) for t in v)
    z = Counter()
    for i, j in combinations(range(len(typ)), 2):
        k, p, m = typ[i]
        last, r, s = typ[j]
        ids = [i, j] + [x for x in range(len(typ)) if x not in (i, j)]
        perm = {k: a for a, k in enumerate(ids)}
        idx = order(ids, par)
        for (a, u, f), (b, w, g), c in jac(k, last, q, h):
            for (a1, a2, b1, b2), e in coefficient(p, m, r, s):
                nt = typ.copy()
                nt[i] = (a, a1, a2)
                nt[j] = (b, b1, b2)
                parity = [ferm[nt[k][0]] for k in ids]
                for st, d in wire(words, i, j, u, w, f, g, n):
                    sg = order([perm[k] for t in st for k in t], parity)
                    name, rr = normal(tuple(tuple(nt[k] for k in t) for t in st))
                    if rr:
                        z[name] += idx * c * e * d * sg * rr
    return {w: x for w, x in z.items() if x}


def anti(v, n, q=q, h=h):
    z = Counter()
    for w, x in one(v, n, q, h).items():
        for u, y in split(w, n, q, h).items():
            z[u] += x * y
    for w, x in split(v, n, q, h).items():
        for u, y in one(w, n, q, h).items():
            z[u] += x * y
    return {w: x for w, x in z.items() if x}
