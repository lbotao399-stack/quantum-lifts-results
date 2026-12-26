"""Select the two copies of slot five on the highest section and transfer Q1."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product, permutations
from math import factorial, comb, lcm
from fractions import Fraction as F
from section import (
    B,
    clean,
    perms,
    sign,
    shuf,
    exp,
    code,
    add,
    canon,
    dx,
    cartesian,
    evaluate,
)
from endpoints import contract
from contraction import quickj, quick, applyJ
from overlap import specialize
from words import rec

xcode = code("EDBBB")


def allpairs(X, xcode=xcode):
    a = Counter()

    def plain(V):
        for w, c in V.items():
            ix = [i for i, f in enumerate(w) if 4 in f[2]]
            if len(ix) == 2:
                i, j = ix
                a[w[i], w[j], w[:i] + w[i + 1 : j] + w[j + 1 :]] += c
            elif len(ix) == 1 and w[ix[0]][2].count(4) == 2:
                (i,) = ix
                a[w[i], None, w[:i] + w[i + 1 :]] += c
                for j, r in enumerate(w):
                    if i != j:
                        a[
                            w[i],
                            r,
                            tuple(t for k, t in enumerate(w) if k not in (i, j)),
                        ] += c

    plain(X)
    for i in range(5):
        for step in range(3):
            v = dx(X, xcode, i, step)
            y = "A", step, (i,)
            for w, c in v.items():
                for k, f in enumerate(w):
                    if f[2].count(4) + (i == 4) == 2:
                        r = w[:k] + w[k + 1 :]
                        if i == 4:
                            a[y, f, r] += c
                        else:
                            a[f, y, r] += c
            if i == 4:
                for h in range(step, 3):
                    z = dx(v, xcode, i, h)
                    for w, c in z.items():
                        a[y, ("A", h, (i,)), w] += F(c, 1 + (h == step))
    return clean(a)


def param(f):
    a, i, t = f
    return a, i, len(t), t.count(4)


def map0(f, g):
    a, b = param(f), param(g) if g else None
    v = tuple(i for r in ([f, g] if g else [f]) for i in r[2] if i != 4)
    return (a, b), v


def tensor(f, g):
    V = {(): 1}
    k = 0
    for h, i, n, s in (f, g) if g else (f,):
        w = tuple(chr(100 + j) for j in range(k, k + n - s)) + ("x",) * s
        k += n - s
        p = perms(w)
        V = {
            r + (rec(a, u, b),): c * d / len(p)
            for r, c in V.items()
            for a, b, d in ([(-1, -1, F(1))] if h == "L" else exp(h, i))
            for u in p
        }
    return B.reduce(V)


def sel(f, g):
    t = tensor(f, g)
    q = B.dual(t, "x", "x")
    K = contract(t)
    if g and f[3] == 2:
        X = tensor(f, None)
        Y = tensor(g, None)
        new = specialize(
            B, Y, {chr(100 + i): chr(100 + i + f[2] - 2) for i in range(g[2])}
        )
        for V, a in [(q, B.dual(X, "x", "x")), (K, contract(X))]:
            z = Counter()
            for w, c in a.items():
                for r, d in new.items():
                    add(z, w + r, c * d)
            for w, c in z.items():
                V[w] = V.get(w, 0) - c
    return clean(q), clean(K)


def allshape(X):
    J = set()
    for w in X:
        a = tuple(sorted((k, len(t)) for k, i, t in w))
        missing = 11 - sum(k != "L" for k, _ in a)
        J.add(tuple(sorted(a + (("A", 1),) * missing)))
    return J


def raw(X):
    s = allshape(X)
    S = set()
    for v in s:
        for i, (h, n) in enumerate(v):
            if n > 1:
                S.add(((h, n, 2), None))
            for j, (step, m) in enumerate(v):
                if i == j:
                    continue
                if j > i:
                    S.add(((h, n, 1), (step, m, 1)))
                if n > 1:
                    S.add(((h, n, 2), (step, m, 0)))

    # linear path endpoints can be arbitrary, except singleton trace zero. Test all Cartesian components.
    def ext(k):
        if not k:
            return [None]
        h, n, s = k
        return [
            (h, a, n, s) for a in range(-1, 3) if h == "B" or (a >= 0) == bool(n % 2)
        ]

    return [(a, b) for f, g in S for a in ext(f) for b in ext(g)]


@cache
def iw(m, step):
    # Integrate t^2 (1-t)^step (1+t)^(m-step), including the factors of two.
    return sum(
        F(sign(j) * comb(step, j) * comb(m - step, i), 3 + i + j)
        for j in range(step + 1)
        for i in range(m - step + 1)
    ) / 2 ** (m + 1)


@cache
def jw(L, R):
    # weights of a split of a double between groups of symmetric singles
    z = Counter()
    for u in perms(tuple((x,) for x in L)):
        for v in perms(tuple((x,) for x in R)):
            for (a, b), c in quickj(u + ((-2, -1),) + v).items():
                if (-2,) not in a:
                    continue
                assert (-1,) in b
                z[
                    tuple(x for (x,) in a if x != -2), tuple(x for (x,) in b if x != -1)
                ] += c
    return {k: c / (factorial(len(L)) * factorial(len(R))) for k, c in z.items() if c}


def partitions(w):
    for sel in product([0, 1], repeat=len(w)):
        yield (
            tuple(x for x, i in zip(w, sel) if not i),
            tuple(x for x, i in zip(w, sel) if i),
        )


@cache
def coeffs0(n, step):
    # The first cut separates the extracted singleton and the remaining double.
    z = Counter()
    for A, R in partitions(range(n)):
        a = len(A)
        r = len(R)
        q = sum(x >= step for x in A) + sum(x < step for x in R)
        base = iw(n, q) / factorial(step) / factorial(n - step)
        for left, mid in partitions(A):
            G = base * factorial(a + 1) * factorial(r) / comb(a + 1, len(left) + 1)
            for (y, z0), c in jw(mid, R).items():
                z[left, y, z0] += G * c
        for right, mid in partitions(R):
            G = base * factorial(r + 1) * factorial(a) / comb(r + 1, len(right) + 1)
            for (x, y), c in jw(A, mid).items():
                z[x, y, right] += G * c
    return clean(z)


@cache
def kernel(a, k, b):
    # One determinant entry on each of the three output intervals.
    z = Counter()
    g = ("a", "b", "c")
    u = tuple(t for t in k if t != g)
    assert len(u) <= 5 and len(k) == len(u) + 1
    for sel, d in coeffs0(len(u), k.index(g)).items():
        s = tuple(tuple(u[i] for i in f) for f in sel)
        for p in permutations(g):
            step, r, h = [tuple(sorted(x + ((y,),))) for x, y in zip(s, p)]
            for i, j in product(range(4), repeat=2):
                add(
                    z,
                    ((a, step, i), (3 - i, r, j), (3 - j, h, b)),
                    d * shuf(p) * sign(i + j),
                )
    return clean(z)


def local(a):
    Q, K = sel(*a)
    assert all(i >= 0 for w in Q for i, v, j in w)
    assert all(len(w) == 1 and w[0][0] >= 0 for w in K)
    R = Counter(applyJ(Q))
    for ((i, v, j),), d in K.items():
        for w, c in kernel(i, v, j).items():
            R[w] += d * c
    return cartesian(
        {
            tuple((i, tuple((ord(x) - 97,) for (x,) in v), j) for i, v, j in w): c
            for w, c in R.items()
            if c
        }
    )


def first(X):
    # Exclude closed components on every type before evaluating the section.
    profiles = raw(X)
    for a in profiles:
        Q, K = sel(*a)
        assert all(i >= 0 for w in Q for i, v, j in w)
        assert all(len(w) == 1 and w[0][0] >= 0 for w in K)
    P = allpairs(X)
    U = defaultdict(list)
    for (f, g, t), c in P.items():
        U[map0(f, g)].append((t, c))
    types = sorted({z for z, h in U}, key=str)
    print("path tests", len(profiles), "selections", len(P), "types", len(types))
    Z = Counter()
    for j, a in enumerate(types):
        v = local(a)
        d = lcm(*(c.denominator for c in v.values()))
        tmp = Counter()
        Y = {w: int(c * d) for w, c in v.items()}
        for (b, h), L in U.items():
            if b != a:
                continue
            for w, g in evaluate(Y, (0, 1, 2) + h).items():
                for t, c in L:
                    z, s = canon(w + t)
                    if s:
                        tmp[z] += s * g * c
        for w, c in tmp.items():
            if c:
                Z[w] += F(c, d)
        if j % 5 == 0:
            B.canonical.cache_clear()
            B.factor.cache_clear()
            quick.cache_clear()
    return clean(Z)
