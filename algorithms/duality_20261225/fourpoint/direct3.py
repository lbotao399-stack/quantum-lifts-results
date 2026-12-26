"""Independent enumeration of every basic cone for three variables."""

from fractions import Fraction as Q
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import prod, factorial
from random import Random

from flint import fmpq as R, fmpq_series as S, ctx
from arrangement import RAD, sign, dot, forms, show, data
from signed import root_sums, simple_values


def det(r):
    if len(r) == 1:
        return r[0][0]
    return sum(
        v * (-1) ** i * det([x[:i] + x[i + 1 :] for x in r[1:]])
        for i, v in enumerate(r[0])
        if v
    )


def tests(k, xi=None):
    if xi is None:
        xi = [3**i for i in reversed(range(k))]
    F = list(forms(k))
    for act in combinations(range(len(F)), k):
        M = [F[i] for i in act]
        d = det(M)
        if not d:
            continue
        T = []
        for i in range(k):
            c = [
                (-1) ** (i + j) * det([x[:j] + x[j + 1 :] for x in M[:i] + M[i + 1 :]])
                for j in range(k)
            ]
            h = dot(c, xi)
            assert h
            T.append([a * sign(h) for a in c])
        yield act, abs(d), list(zip(*T))


def vertices(g, r, k=3, odd=False, seed=1, xi=None):
    """Use cofactors for the cone test and random displacements of the poles.
    Every extra denominator cancels against a zero, or the contribution vanishes.
    """
    A, D = data(g, r, odd)
    roots = [A] * k + [D] * (k * (k - 1))

    def both(a):
        return Counter([s * x for x in a for s in [1, -1]])

    vals = [(both(p), both(n)) for p, n in roots]
    F = list(forms(k))
    R = Random(seed)
    zeta = [{b: R.randint(1, 10**7) for b in p} for p, n in roots]
    sums = Counter()
    for act, d, T in tests(k, xi):
        for v in product(*[roots[i][0] for i in act]):
            x = [dot(w, v) // d for w in T]
            P = []
            N = []
            for j, m0 in enumerate(F):
                y = dot(m0, x)
                if vals[j][0][y] and j not in act:
                    P.append((j, y))
                if vals[j][1][y]:
                    N.extend([j] * vals[j][1][y])
            if len(N) > len(P):
                continue
            assert len(N) == len(P)
            key = tuple(sorted(map(abs, x)))
            w = Q(1, d)
            if P:
                shift = [zeta[i][v1] for i, v1 in zip(act, v)]
                u = [dot(w0, shift) for w0 in T]
                for j in N:
                    w *= dot(F[j], u)
                for j, y in P:
                    p0 = roots[j][0]
                    b = zeta[j][y] if y in p0 else -zeta[j][-y]
                    w /= dot(F[j], u) - d * b
            # The next stage evaluates the even factors at the absolute label.
            # Convert omitted linear factors to that convention.
            for y in v:
                w *= sign(y)
            for j, y in P:
                w *= sign(y)
            for j in N:
                w *= sign(dot(F[j], x)) or 1
            sums[key] += w
    return {k: v for k, v in sums.items() if v}


def rat(z):
    return R(z.numerator, z.denominator)


def polar(g, U, A, slope=7, k=3, odd=False):
    r = len(U)
    (F, N), (V, D) = data(g, r, odd)
    U = list(map(rat, U))

    @lru_cache(None)
    def lift(u):
        w = show(u) + (0,) * (3 + r)
        return (w[0] + sum(x * y for x, y in zip(w[3:], U))) / R(4), R(
            w[1] + w[2] * slope, 4
        )

    @lru_cache(None)
    def lin(u):
        x, y = lift(u)
        if x:
            return 0, S([x, y])
        assert y, (g, u, show(u), slope)
        return 1, S([y])

    @lru_cache(None)
    def val(i, h):
        A, B = (F, N) if h else (V, D)
        c = Counter()
        for b in B:
            for u in [i + b, i - b]:
                if u:
                    c[u] += 1
        for b in A:
            for u in [i + b, i - b]:
                if u:
                    c[u] -= 1
        v = 0
        p = S([1])
        q = S([1])
        for z, j in c.items():
            if not j:
                continue
            d, x = lin(z)
            v += d * j
            if j > 0:
                p *= x**j
            else:
                q *= x ** (-j)
        return v, p / q

    def P(x):
        return prod(x * x - a * a for a in U)

    t = S([0, 1])
    pref = S(
        [
            R(
                2 * (-1) ** (k + int(odd)) * (1 - slope * slope) ** (k + int(odd) - 1),
                factorial(k) * 2 ** int(odd),
            )
        ]
    )
    pref /= (1 - t * t) ** (k + int(odd)) * (1 - slope * slope * t * t) ** k
    if odd:
        pref *= P(slope * t) / P(S([1]))
    res = defaultdict(Counter)
    qs = Counter()
    for v, b in A.items():
        n = 2 * (k + int(odd) - 1)
        z = S([rat(b)])
        for i, row in enumerate(forms(k)):
            d, f = val(abs(dot(row, v)), i < k)
            n += d
            z *= f
        if n > 0:
            continue
        kind = tuple(sorted(set(abs(y) // 4 for x in v for y in show(x)[3:] if y)))
        key = (sum(abs(y) >= RAD**3 for y in v), len(kind))
        qs[key, n] += 1
        z *= pref
        assert z.prec > -n
        for j in range(n, 1):
            res[key][j] += z[j - n]
    return {
        key: {k: Q(int(z.p), int(z.q)) for k, z in v.items() if z}
        for key, v in res.items()
    }, qs


def run():
    if not __debug__:
        raise RuntimeError("enable assertions")
    ctx.cap = 12
    for g, r, o, c in [
        ("B", 3, False, Q(1)),
        ("C", 3, False, Q(-1)),
        ("D", 4, False, Q(-1, 3)),
        ("C", 3, True, Q(-8, 7)),
    ]:
        A = vertices(g, r, odd=o)
        B = vertices(g, r, odd=o, seed=37, xi=(7, -10, 12))
        # The individual cone weights change across a wall.
        assert A != B
        assert A == vertices(g, r, odd=o, seed=59, xi=(1, 4, -19))
        h = 3 if g != "C" else 6 + int(o)
        constant = c if o else c - Q(8 * r, 3)
        for j in (1, 2):
            u = [Q(i**j + 11, 401) for i in range(1, r + 1)]
            sol = root_sums(g, simple_values(g, u), h)[h]
            for slope in (7, -11, 17):
                x, counts = polar(g, u, A, slope, 3, o)
                assert x == polar(g, u, B, slope, 3, o)[0]
                assert all(not (v.keys() - {0}) for v in x.values())
                assert all(
                    not v
                    for key, v in x.items()
                    if key not in [(0, 0), (3, 1)] or (o and key != (0, 0))
                )
                val = sum(v.get(0, 0) for v in x.values())
                assert val == sol + constant
                print(
                    g,
                    r,
                    h,
                    j,
                    slope,
                    "orbits",
                    len(A),
                    len(B),
                    "terms",
                    sum(counts.values()),
                    "difference",
                    val - sol,
                    flush=True,
                )


if __name__ == "__main__":
    run()
