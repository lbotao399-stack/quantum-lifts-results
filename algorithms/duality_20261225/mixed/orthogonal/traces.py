"""Mark the stable polynomial, then eliminate the one-hook component."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product, permutations
from math import factorial, lcm
from fractions import Fraction as F
from section import (
    B,
    combine,
    sign,
    canon,
    add,
    shuf,
    clean,
    excess,
    cartesian,
    evaluate,
)
from contraction import applyJ
from symbols import unpack, pairs, bits, power
from overlap import only_join


@cache
def parts(n, k):
    if not k:
        return ((),) if not n else ()
    return tuple((i,) + v for i in range(1, n - k + 2) for v in parts(n - i, k - 1))


def series(n, q, h0=False):
    # labelled singles before labelled doubles
    b = n - q
    y = tuple((i,) for i in range(b)) + tuple(
        (b + 2 * i, b + 2 * i + 1) for i in range(q)
    )
    # expand first double before marking. Active factor and position specify the shuffle insertion.
    A = [Counter() for i in range(n + 1)]
    for k in range(1, n + 1):
        Z = A[k]
        for d in parts(n, k):
            for p in permutations(y):
                s = shuf([u for u in p if len(u) > 1])
                j = 0
                U = []
                f = None
                for r, i in enumerate(d):
                    v = p[j : j + i]
                    j += i
                    if h0 and y[b] in v:
                        f = r
                    U.append(v)
                for z in product(range(2), repeat=k):
                    w = tuple((1 - z[i - 1], v, z[i]) for i, v in enumerate(U))
                    c = F(n * s * sign(sum(z)), k * factorial(n))
                    if not h0:
                        add(Z, w, c)
                        continue
                    a, v, e = w[f]
                    t = v.index(y[b])
                    u = v[:t] + v[t + 1 :]
                    # choose left index t and second index j. The selected double is first in the odd order before permutations.
                    for j in range(t + 1, len(v) + 1):
                        for x, d0 in [(b, b + 1), (b + 1, b)]:
                            m = u[:t] + ((x,),) + u[t : j - 1] + ((d0,),) + u[j - 1 :]
                            add(
                                Z,
                                w[:f] + ((a, m, e),) + w[f + 1 :],
                                c * sign(x - b) * s / 2,
                            )
    return [clean(a) for a in A]


def odd(i):
    return int(i >= 2)


def delta(A, op="d"):
    z = Counter()
    for w, c in A.items():
        for i, (a, v, b) in enumerate(w):
            assert a >= 0
            if op == "d":
                g = c * sign(odd(a))
                for j in range(1, len(v)):
                    g *= sign(len(v[j - 1]) - 1)
                    for k in range(4):
                        add(
                            z,
                            w[:i] + ((a, v[:j], k), (3 - k, v[j:], b)) + w[i + 1 :],
                            g * sign(k),
                        )
            else:
                if a < 2:
                    add(z, w[:i] + ((a + 2, v, b),) + w[i + 1 :], c)
                if b < 2:
                    add(
                        z,
                        w[:i] + ((a, v, b + 2),) + w[i + 1 :],
                        c * sign(odd(a) + excess(v)),
                    )
            c *= sign(B.parity(w[i]))
    return clean(z)


def dseries(S):
    return [
        combine([delta(a), delta(b, "u")], [1, -1]) for a, b in zip(S, S[1:] + [{}])
    ]


@cache
def first(n, q):
    assert n in (2, 4) and 0 <= q <= 2
    R = series(n, q)
    if not q:
        return R
    H = series(n, q, True)
    for k, (a, b) in enumerate(zip(R, H)):
        t = only_join(B, b, set(range(6)))
        assert a == t
    M = dseries(H)
    assert not any(only_join(B, v, set(range(6))) for v in M[1:])
    return M


def pure(n, q):
    S = first(n, q)
    if q == 2:
        S = [{}] + [applyJ(v) for v in S[1:]]
    out = [{}]
    for a in S[1:]:
        z = Counter()
        for w, c in a.items():
            y = tuple((i, tuple(sorted(u)), j) for i, u, j in w)
            assert not any(excess(u) for _, u, _ in y)
            add(z, y, sign(q) * c)
        out.append(clean(z))
    return out


@cache
def template(n, q):
    out = [cartesian(v) for v in pure(n, q)]
    if q == 2:
        # Split either odd packet with its exterior sign.
        b = n - 2
        for j, Q in enumerate(out):
            R = Counter()
            for w, c in Q.items():
                v = tuple(
                    (
                        h,
                        i,
                        tuple(
                            sorted(
                                step if step < b else b + ((step - b) ^ 2) for step in t
                            )
                        ),
                    )
                    for h, i, t in w
                )
                k, m = canon(v)
                if m:
                    R[k] += c * m
            out[j] = combine([Q, R], [F(1, 2), F(-1, 2)])
    return out


def make(x):
    a, b = unpack(x)
    q = len(b)
    n = len(a) + q
    u = a + tuple(j for w in b for j in w)
    raw = [{(("L", -1, a),): 1} if not q else {(("T", x, ()),): 1}]
    return raw + [evaluate(v, u) for v in template(n, q)[1:]]


def expand(P):
    A = {x: make(x) for x in sorted({x for w in P for x in w})}
    d = lcm(*(c.denominator for X in A.values() for v in X for c in v.values()))
    b = {x: [[(w, int(c * d)) for w, c in z.items()] for z in V] for x, V in A.items()}
    return b, d


def merge(a, b):
    T = [x for x in a + b if x[0] == "B" or x[0] == "T" and len(unpack(x[1])[1]) == 1]
    return tuple(sorted(a + b)), 0 if len(set(T)) < len(T) else shuf(T)


def run(P, A, upper=10):
    @cache
    def ones(s):
        if not s:
            return {0: [((), 1)]}
        x = s[-1]
        z = defaultdict(Counter)
        for k, V in ones(s[:-1]).items():
            for m, r in enumerate(A[x]):
                for a, c in V:
                    for b, d in r:
                        w, f = merge(a, b)
                        if f:
                            z[k + m][w] += f * c * d
        return {k: list(clean(a).items()) for k, a in z.items() if a}

    Z = Counter()
    for j, (w, c) in enumerate(P.items()):
        r = tuple(x for x in w if x < 4096)
        p = tuple(x for x in w if x >= 4096)
        t = ones(r)
        if not t:
            continue
        if len(p) == 1:
            for k, V in enumerate(A[p[0]]):
                if not V or not (U := t.get(upper - k)):
                    continue
                for a, h in U:
                    g = c * h
                    for b, d in V:
                        Z[tuple(sorted(a + b))] += d * g
        else:
            x, y = p
            for k, T in t.items():
                for i, V in enumerate(A[x]):
                    step = upper - k - i
                    if not V or step < 0 or step >= len(A[y]) or not A[y][step]:
                        continue
                    for v, d in V:
                        for u, e in A[y][step]:
                            m, s = merge(v, u)
                            if s:
                                g = c * s * d * e
                                for a, h in T:
                                    Z[tuple(sorted(a + m))] += g * h

    return clean(Z)


def project(v):
    z = Counter()
    for w, c in v.items():
        if not w or w[-1][0] != "T":
            z[w] += c
            continue
        a, ((i, j),) = unpack(w[-1][1])
        z[w[:-1] + (("T", j, tuple(sorted(a + (i,)))),)] += c
        z[w[:-1] + (("T", i, tuple(sorted(a + (j,)))),)] -= c
    return clean(z)


def splitT(z):
    return {w: c for w, c in z.items() if w[-1][0] != "T"}, {
        w: c for w, c in z.items() if w[-1][0] == "T"
    }


def ret(w):
    if w[-1][0] != "T":
        return w
    _, i, a = w[-1]
    return w[:-1] + (("R", -1, (i,)), ("T", -1, a))


def hw(v):
    return {ret(w): c for w, c in v.items()}


def proj(z):
    a = Counter()
    for w, c in z.items():
        assert w[-1][0] == "T" and w[-2][0] == "R"
        a[w[:-2] + (("T", -1, tuple(sorted(w[-1][2] + w[-2][2]))),)] += c
    return clean(a)


@cache
def utemp(n):
    r = first(n, 1)[1]
    u = delta(r, "u")
    assert u
    z = Counter()
    for w, c in u.items():
        add(z, tuple((i, tuple(sorted(v)), j) for i, v, j in w), -c)
    return clean(z)


@cache
def hook(a, x, y):
    # transpose of one exterior substitution
    u = a + (x, y)
    r = utemp(len(a) + 1)
    out = Counter()
    for w, c in r.items():
        k = tuple((i, tuple((u[step],) for (step,) in v), j) for i, v, j in w)
        for h, d in evaluate(cartesian({k: 1}), (0, 1, 2, 3)).items():
            out[h] += d * c
    return clean(out)


@cache
def onhook(a, b):
    z = Counter()
    for i, x in enumerate(a):
        if x == b:
            continue
        for y, d in hook(a[:i] + a[i + 1 :], x, b).items():
            z[y] += d
    return {k: c / F(len(a) + 1) for k, c in z.items() if c}


def trans(v):
    z = Counter()
    for w, c in v.items():
        assert w[-2][0] == "R"
        for m, d in onhook(w[-1][2], w[-2][2][0]).items():
            y, g = canon(w[:-2] + m)
            if g:
                z[y] += c * d * g
    return clean(z)


def unproject(T):
    z = Counter()
    for w, c in T.items():
        _, s, a = w[-1]
        for j, h in enumerate(a):
            if h == s:
                continue
            p = sum(bits[x] for x in a[:j] + a[j + 1 :]) + power(
                pairs.index(tuple(sorted((h, s))))
            )
            z[w[:-1] + (("T", p, ()),)] += c * sign(h > s) / F(len(a) + 1)
    return clean(z)


def stable(P):
    assert all(len(w) == 5 for w in P)
    A, d = expand(P)
    Y = run(P, A)
    assert all(sum(len(unpack(x)[1]) for h, x, w in v if h == "T") <= 1 for v in Y)
    # A fixed common rescaling of the two coefficients in the trace calculation.
    R = {w: F(9 * c, 16 * d**5) for w, c in Y.items()}
    assert all(x.denominator == 1 for x in R.values())
    R = {w: int(c) for w, c in R.items()}
    Z, T = splitT(project(R))
    assert unproject(T) == splitT(R)[1]
    return Z, hw(T)
