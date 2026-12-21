"""Transpose check. Cut each closed word into paths and include the dihedral stabilizers."""

from shared import HERE
from detector import can, detector, preimage, q
from collections import Counter
from functools import cache
from math import factorial, prod
from itertools import product
from fractions import Fraction as F
import math
import json

X = (0, 0, (0,))
XX = X, X


def grow(det, k):
    r = {}
    for w, n in det.items():
        sign, v = can(w + (XX,) * k)
        assert sign
        r[v] = sign * n * math.comb(v.count(XX), k)
    return r


def to_bmask(w):
    # get the original scalar-first order of the signed cell
    b = []
    sg = 1
    for t in w:
        z = []
        for a, l, S in t:
            assert a == l == 0 and S
            m = sum(1 << i for i in S)
            z.append(m)
            if len(S) > 2:
                sg = -sg
        b.append(tuple(z))
    odd = lambda t: sum(1 - (int(n).bit_count() & 1) for n in t)

    def canon(t):
        d = odd(t)
        m = {}
        for v, c in [(t, 1), (t[::-1], (-1) ** (len(t) + d * (d - 1) // 2))]:
            for j in range(len(t)):
                x = v[j:] + v[:j]
                s = c * (-1) ** (odd(v[:j]) * (d - 1))
                assert m.setdefault(x, s) == s
        x = min(m)
        return x, m[x]

    h = []
    for t in b:
        u, q = canon(t)
        sg *= q * (-1) ** (odd(u) * sum(odd(x) for x in h if x > u))
        h.append(u)
    return "t" + "".join("." + "".join(map(str, x)) for x in sorted(h)), sg


@cache
def odd(t):
    return sum((int(i).bit_count() + 1) % 2 for i in t)


def sign(v):
    return 1 - 2 * (v % 2)


@cache
def flip(t):
    return sign(len(t) + odd(t) * (odd(t) - 1) // 2)


@cache
def inv(ts):
    k = [t for t in ts if odd(t) % 2]
    if len(set(k)) < len(k):
        return 0
    return sign(sum(x > y for i, x in enumerate(k) for y in k[i + 1 :]))


@cache
def segments(n):
    if n < 1:
        return [()]
    return [(i,) + t for i in (2, 3, 4) if i <= n for t in segments(n - i)]


@cache
def cuts(t):
    L = len(t)
    s = sum((x[i:] + x[:i]) == t for x in (t, t[::-1]) for i in range(L))
    rows = Counter()
    for k in segments(L):
        if L > 2 * len(k) + 2:
            continue
        for i in range(k[-1]):
            d = t[i:] + t[:i]
            n = sign(odd(t[:i]) * odd(t[i:]) + len(k) - 1)
            out = []
            for h in k:
                z = d[:h]
                d = d[h:]
                a = z[::-1]
                if a == z:
                    n *= 1 + flip(z)
                if z > a:
                    n *= flip(z)
                    z = a
                out.append(z)
            if not n:
                continue
            u = tuple(out)
            rows[tuple(sorted(u))] += F(inv(u) * n, s)
    return [(w, v) for w, v in rows.items() if v]


@cache
def paths(w):
    r = Counter()
    for p in [None] + list(dict.fromkeys(x for x in w if len(x) == 2)):
        if p:
            j = w.index(p)
            x = w[:j] + w[j + 1 :]
            sg = sign(odd(p) * sum(map(odd, w[:j])))
        else:
            x = w
            sg = 1
        mult = prod(factorial(n) for n in Counter(x).values())
        for z in product(*(cuts(t) for t in x)):
            m = sum((v for v, a in z), ())
            if sum(len(t) - 2 for t in m) != (0 if p else 2):
                continue
            y = "." + (p or "") + "." + ".".join(sorted(m))
            c = prod(v for u, v in z) * prod(factorial(n) for n in Counter(m).values())
            v = c * inv(m) * sg / mult
            assert v.denominator == 1, (w, y, v)
            r[y] += int(v)
    return {k: v for k, v in r.items() if v}


def value(t, z):
    return sum(z.get(x, 0) * a for x, a in paths(tuple(t.split(".")[1:])).items())


def dual(h, size):
    inputs = preimage(h)
    assert len(inputs) == 2785
    out = {}
    for w in sorted(inputs):
        z = 0
        for v, n in q.Q1_multi(w, size, "Sp").items():
            s, t = can(v)
            if s:
                z += s * n * h.get(t, 0)
        if z:
            raw, phase = to_bmask(w)
            assert raw not in out
            out[raw] = phase * z
    print(
        "defining dimension", size, "inverse inputs", len(inputs), "nonzero", len(out)
    )
    return out


def verify():
    recipe = json.loads((HERE / "relation.json").read_text())
    h = detector()
    original = dual(h, 8)
    down = {}
    for word, c in original.items():
        cols = sorted(word.split(".")[1:] + ["11"])
        down["t." + ".".join(cols)] = c * cols.count("11")
    full = dual(grow(h, 1), 10)
    assert (len(down), len(full)) == (2567, 2565)
    direct = sum(c * value(w, recipe) for w, c in full.items())
    reduced = sum(c * value(w, recipe) for w, c in down.items())
    print("ten colours then deletion", direct, "deletion then eight colours", reduced)
    assert reduced == direct == 18247680


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify()
