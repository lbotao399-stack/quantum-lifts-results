"""Products of divided Taylor jets on independent Cartan planes."""

from slots import O, sg, change, decode
from conventions import PRIME as P
from collections import Counter
from itertools import product
from functools import cache
import math
from fractions import Fraction as Q
from itertools import combinations


@cache
def unit(t):
    odds = [x for x in t if O[x]]
    if len(set(odds)) != len(odds):
        return 0, b""
    return sg(sum(x > y for i, x in enumerate(odds) for y in odds[i + 1 :])), bytes(
        sorted(t)
    )


@cache
def sortpoly(t):
    z = 1
    odd = []
    out = []
    for u in t:
        c, v = unit(u)
        if not c:
            return 0, ()
        z *= c
        if sum(O[x] for x in v) % 2:
            if v in odd:
                return 0, ()
            z *= sg(sum(q > v for q in odd))
            odd.append(v)
        out.append(v)
    return z, tuple(sorted(out))


idc = [40, 8, 1, 2, 4]


def flat(w):
    return bytes(sorted(x for i, x in enumerate(idc) for _ in range(w[i])))


@cache
def groups(w):
    for i in w:
        assert i >= 0
    ans = []
    for t in product(
        *(range(z + 1) if i >= 2 else range(min(1, z) + 1) for i, z in enumerate(w))
    ):
        if sum(t) > 0 and sum(t) % 2 == 0:
            ans.append((flat(t), tuple(x - y for x, y in zip(w, t))))
    return ans


@cache
def unmarked(w):
    if not any(w):
        return [()]
    r = []
    for t, e in groups(w):
        h = sum(O[x] for x in t)
        for s in unmarked(e):
            if s and (t > s[0] or (h % 2 and t == s[0])):
                continue
            r.append((t,) + s)
    return r


def ops(w):
    for i, x in enumerate(idc):
        if not w[i]:
            continue
        d = list(w)
        d[i] -= 1
        for t, r in groups(tuple(d)):
            for m in unmarked(r):
                row = Counter()
                a = 0
                for j, l in enumerate(t):
                    if i >= 2:
                        if l == x:
                            continue
                        c = sg(a + (l % 8).bit_count() + (l & (x - 1)).bit_count())
                    else:
                        c = 1 + (x == l)
                    s, f = sortpoly((t[:j] + bytes([l + x]) + t[j + 1 :],) + m)
                    if s:
                        row[f] += s * c
                    a += O[l]
                if row:
                    yield row


@cache
def act1(v, i, j):
    h = Counter()
    for a, t in enumerate(v):
        for b, l in enumerate(t):
            c, x = change(l, i, j)
            if c:
                s, w = sortpoly(v[:a] + (t[:b] + bytes([x]) + t[b + 1 :],) + v[a + 1 :])
                if s:
                    h[w] += s * c
    return [(w, n) for w, n in h.items() if n]


def act(z, i, j):
    h = Counter()
    for v, n in z.items():
        for w, m in act1(v, i, j):
            h[w] += n * m
    return {v: n % P for v, n in h.items() if n % P}


def project(a, w):
    h = w[2:] + w[:2]
    for i, j, x in ((3, 4, 2), (1, 2, 2), (0, 2, 3), (0, 1, 2)):
        out = Counter(a)
        z = a
        k = 0
        n = 1
        while z:
            k += 1
            z = act(z, i, j)
            if not z:
                break
            c = z
            n = -n * pow(k * (h[i] - h[j] + x + k - 1), -1, P) % P
            for _ in range(k):
                c = act(c, j, i)
            for t, r in c.items():
                out[t] += n * r
        a = {t: r % P for t, r in out.items() if r % P}
        if not a:
            return a
    assert not act(a, 3, 4) and not act(a, 1, 2) and not act(a, 0, 1)
    return a


class Rows:
    def __init__(self):
        self.rows = {}

    def add(self, z):
        z = {t: n % P for t, n in z.items() if n % P}
        while z:
            x = min(z)
            m = z[x]
            if x not in self.rows:
                k = pow(m, -1, P)
                self.rows[x] = {t: (n * k) % P for t, n in z.items()}
                return True
            for t, a in self.rows[x].items():
                n = (z.get(t, 0) - m * a) % P
                if n:
                    z[t] = n
                elif t in z:
                    del z[t]
        return False


# orbit coordinates given by sums over ordered distinct planes
@cache
def distinct(v, rank=4):
    if not v:
        return {(): 1}
    x, *rest = v
    r = Counter()
    for w, n in distinct(tuple(rest), rank).items():
        if len(w) < rank:
            s, y = sortpoly((x,) + w)
            if s:
                r[y] += s * n
        a = 0
        h = sum(O[i] for i in x)
        for j, t in enumerate(w):
            s, y = sortpoly(w[:j] + (x + t,) + w[j + 1 :])
            if s:
                r[y] += s * n * sg(a * h)
            a += sum(O[i] for i in t)
    return r


def finite(z, rank=4):
    h = Counter()
    for v, n in z.items():
        for w, m in distinct(v, rank).items():
            h[w] += n * m * 2 ** len(v)
    return {v: n % P for v, n in h.items() if n % P}


def tx(t, i):
    a = 0
    x = idc[i]
    for h, l in enumerate(t):
        if i >= 2:
            if l & x:
                a += O[l]
                continue
            c = sg(a + (l % 8).bit_count() + (l & (x - 1)).bit_count())
        else:
            c = 1 + decode(l)[i]
        s, u = unit(t[:h] + bytes([l + x]) + t[h + 1 :])
        if s:
            yield u, s * c
        a += O[l]


@cache
def translated(t, I):
    if not I:
        return ((t, 1),)
    h = Counter()
    for q, n in translated(t, I[:-1]):
        for v, r in tx(q, I[-1]):
            h[v] += n * r
    return tuple((x, n) for x, n in h.items() if n)


def rows(w):
    for i in range(5):
        for j in range(i, 5):
            if w[i] < 1 or w[j] < 1 + (i == j):
                continue
            v = list(w)
            v[i] -= 1
            v[j] -= 1
            for t, r in groups(tuple(v)):
                if i != j or i < 2:
                    k = translated(t, (i, j))
                    if k:
                        for m in unmarked(r):
                            z = Counter()
                            for x, a in k:
                                s, f = sortpoly((x,) + m)
                                if s:
                                    z[f] += s * a
                            if z:
                                yield ((t, (i, j)),), m, z
                A = translated(t, (i,))
                if A:
                    for u, b in groups(r):
                        if i == j and u < t:
                            continue
                        B = translated(u, (j,))
                        if B:
                            for m in unmarked(b):
                                z = Counter()
                                for x, a in A:
                                    for y, c in B:
                                        s, f = sortpoly((x, y) + m)
                                        if s:
                                            z[f] += s * a * c
                                if z:
                                    yield ((t, (i,)), (u, (j,))), m, z


def iact(z, i, j):
    h = Counter()
    for v, n in z.items():
        for w, m in act1(v, i, j):
            h[w] += n * m
    return {v: n for v, n in h.items() if n}


def prim(z):
    if not z:
        return z
    k = math.gcd(*z.values())
    if z[min(z)] < 0:
        k = -k
    return {t: n // k for t, n in z.items()}


def iproj(a, w):
    h = w[2:] + w[:2]
    for i, j, x in ((3, 4, 2), (1, 2, 2), (0, 2, 3), (0, 1, 2)):
        out = Counter(a)
        z = a
        k = 0
        while z:
            k += 1
            z = iact(z, i, j)
            if not z:
                break
            c = z
            for _ in range(k):
                c = iact(c, j, i)
            out = Counter(
                {t: n * k * (h[i] - h[j] + x + k - 1) for t, n in out.items()}
            )
            for t, r in c.items():
                out[t] += (-1) ** k * r
        a = prim({t: r for t, r in out.items() if r})
        if not a:
            return a
    assert not iact(a, 3, 4) and not iact(a, 1, 2) and not iact(a, 0, 1)
    return a


def cart(z, rank=4):
    h = Counter()
    for v, n in z.items():
        for w, m in distinct(v, rank).items():
            h[w] += n * m * 2 ** len(v)
    return {v: n for v, n in h.items() if n}


def shadow(z):
    letters = tuple(sorted(s for k in range(1, 4) for s in combinations(range(3), k)))
    code = [sum(1 << i for i in t) for t in letters]
    h = Counter()
    for w, m in z.items():
        if any(len(t) % 2 for t in w):
            continue
        s, v = sortpoly(tuple(bytes(code[l] for l in t) for t in w))
        if s:
            h[v] += m * s
    return {t: n for t, n in h.items() if n}


def test(s):
    v = [
        (bytes([1, 1]),) * 3 + tuple(bytes.fromhex(a) for a in t.split())
        for t in ("0202 0205 0405", "0106 0202 0405", "0101 0206 0406")
    ]
    t = [s.get(a, 0) for a in v]
    return t, Q(6 * t[0] - 3 * t[1] + t[2], 6)
