"""Symmetric open monomials, a polarization certificate and two exact cut sections."""

from pathlib import Path
from math import prod, comb, gcd, lcm
from functools import cache
from itertools import product, permutations, combinations
from collections import Counter
from fractions import Fraction as F
import json
from words import shuf


@cache
def parts(x):
    return tuple((x >> s) & 15 for s in range(0, 20, 4))


@cache
def deg(x):
    return sum(parts(x))


@cache
def spl(x):
    n = deg(x)
    out = []
    for a in product(*(range(k + 1) for k in parts(x))):
        h = sum(a)
        if not h or h % 2 or h == n:
            continue
        v = sum(k << (4 * i) for i, k in enumerate(a))
        w = F(prod(comb(k, j) for k, j in zip(parts(x), a)), comb(n, h))
        out.append((v, x - v, w))
    return out


def orient(w):
    a = [x for step, x in w if step == "B"]
    if len(a) != len(set(a)):
        return 0
    return shuf(a)


@cache
def local(gen, op):
    s, x = gen
    n = deg(x)
    if op == "delta":
        if s == "L":
            return [((("B", x),), 2 * n)]
        if s == "A":
            return [((("A", v), ("B", w)), 2 * h) for v, w, h in spl(x)]
        if s == "C":
            return [((("B", v), ("C", w)), -2 * h) for v, w, h in spl(x)]
        if s == "B" and n % 2:
            return [((("A", v), ("C", w)), h) for v, w, h in spl(x)]
    if op == "u":
        if s == "A":
            return [((("B", x),), 2)]
        if s == "B" and n % 2:
            return [((("C", x),), 1)]
    if op == "a":
        if s == "C":
            return [((("B", x),), 2)]
        if s == "B" and not n % 2:
            return [((("A", x),), 1)]
    if op == "del":
        if s == "L" and x == 32:
            return [((), 1)]
    if op.startswith("raise"):
        i = int(op[5:])
        if j := parts(x)[i + 1]:
            return [(((s, x - 15 * 16**i),), j)]
    return []


def diff(H, op):
    z = Counter()
    for w, g in H.items():
        c = g
        for i, h in enumerate(w):
            for step, f in local(h, op):
                v = w[:i] + step + w[i + 1 :]
                s = orient(v)
                if s:
                    z[tuple(sorted(v))] += s * c * f
            if op in ("a", "u", "delta") and h[0] == "B":
                c = -c
    return {v: u for v, u in z.items() if u}


def combine(W, h):
    z = Counter()
    for v, c in zip(W, h, strict=True):
        if c:
            for x, f in v.items():
                z[x] += f * c
    return {v: u for v, u in z.items() if u}


def primitive(v):
    d = lcm(*(x.denominator for x in v))
    a = [int(d * x) for x in v]
    g = gcd(*a) or 1
    return [x // g for x in a]


def reduce(v):
    a = primitive(v.values())
    return {x: k for x, k in zip(v, a) if k}


@cache
def antisym(k):
    return [(p, shuf(p)) for p in permutations(range(k))]


def mono(factors, data):
    # Each group of four bits counts one letter.
    poly = {(0,) * len(factors): 1}
    for col in data:
        classes = Counter()
        for h, s in antisym(len(col)):
            inc = [0] * len(factors)
            for i, x in zip(col, h):
                inc[i] = 1 << (x * 4)
            classes[tuple(inc)] += s
        buf = Counter()
        for v, g in poly.items():
            for u, h in classes.items():
                buf[tuple(a + b for a, b in zip(v, u))] += g * h
        poly = {i: g for i, g in buf.items() if g}
    out = Counter()
    for v, g in poly.items():
        w = []
        b = []
        for i, (_, k) in zip(v, factors):
            if k == "B":
                b.append(i)
            w.append((k, i))
        if len(set(b)) != len(b):
            continue
        out[tuple(sorted(w))] += g * shuf(b)
    d = gcd(*out.values())
    assert d
    return {w: k // d for w, k in out.items() if k}


def op(R, i, j):
    z = Counter()
    for w, c in R.items():
        for k, (t, n) in enumerate(w):
            a = parts(n)[i]
            if a:
                z[tuple(sorted(w[:k] + ((t, n - 16**i + 16**j),) + w[k + 1 :]))] += (
                    c * a
                )
    return {w: c for w, c in z.items() if c}


def lap(V):
    return combine(
        [op(op(V, j, i), i, j) for i, j in combinations(range(5), 2)], [1] * 10
    )


def deletion(V):
    v = diff(V, "del")
    counts = [len(v)]
    # A polynomial in the positive raising-operator Laplacian with nonzero constant.
    for k in (4, 2, 10):
        v = combine([lap(v), v], [1, -k])
        counts.append(len(v))
    print("deletion", *counts)
    return v


def inputs():
    p = json.loads(Path(__file__).with_name("polarizations.json").read_text())
    z = [mono(f, t) for a, b, f, t in p]
    for i in range(2):
        v = reduce(combine(z, [k[i] for k in p]))
        for w in v:
            assert sum(t == "B" for t, n in w) == 1 and sum(t == "A" for t, n in w) == 5
            assert all(deg(x) % 2 == int(t == "B") for t, x in w)
            assert tuple(map(sum, zip(*(parts(x) for t, x in w)))) == (5, 4, 2, 2, 2)
        assert all(not diff(v, "raise" + str(j)) for j in range(4))
        assert not diff(diff(v, "delta"), "u")
        if i == 0:
            assert not deletion(v)
        yield v


def strs(R):
    for w, c in R.items():
        yield (
            tuple(
                t + "".join(str(i + 1) * j for i, j in enumerate(parts(x)))
                for t, x in w
            ),
            c,
        )


def H(v, op):
    a = Counter()
    for w, c in v.items():
        a0 = sum(t == "L" for t, k in w)
        den = 2 * ((len(w) - a0) if op == "u" else a0 + sum(t == "B" for t, k in w))
        for i, (t, k) in enumerate(w):
            if t != "B":
                continue
            h = "A" if op == "u" else "L"
            e = 1 if op == "u" else 2 * deg(k)
            z = tuple(sorted(w[:i] + ((h, k),) + w[i + 1 :]))
            a[z] += F(c, den // 2 * e) if op != "u" else F(c, den)
            c = -c
    return {w: c for w, c in a.items() if c}


def combine0(a, b, f=1):
    return combine([a, b], [1, f])


def solve_delta(v):
    if not v:
        return {}
    p = {}
    for _ in range(10):
        q = H(v, "d")
        p = combine0(p, q)
        v = combine0(v, diff(q, "delta"), -1)
        if not v:
            break
    else:
        raise ValueError()
    return p


def ud(v):
    # dU X = v. Solve dY=v. UY=dU Z, U(Y+dZ)=0, Y+dZ=UX.
    if not v:
        return {}
    y = solve_delta(v)
    z = ud(diff(y, "u"))
    a = combine0(y, diff(z, "delta"))
    x = H(a, "u")
    assert diff(x, "u") == a
    return x


def solve(v):
    assert all(all(deg(n) % 2 == 0 for t, n in w) for w in v)
    x = ud(diff(v, "u"))
    z = combine0(v, diff(x, "delta"))
    assert not diff(z, "u")
    print("Udelta", len(v), len(x), len(z), flush=True)
    return x
