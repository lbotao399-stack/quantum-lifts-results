"""Weighted residues on the three-colour scalar base, in the t=1 chart."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import cache
from math import comb
from flint import fmpq, fmpq_mat as Mat


# t=1, a^2=s, second exponent for 9-s. Jet families p, q, R, Z.
# m=0,1,2,3 for empty/second/third/pair. variable code family *4+m.
def odd(i):
    return ((i % 4).bit_count() + int(i >= 8)) % 2


@cache
def norm(w):
    v = [i for i in w if odd(i)]
    if len(set(v)) < len(v):
        return None, 0
    return tuple(sorted(w)), (-1) ** sum(
        i > j for k, i in enumerate(v) for j in v[k + 1 :]
    )


def var(i):
    return {(0, 0, (i,)): 1}


def sc(c=1, d=0, b=0):
    return {(d, b, ()): c}


def add(*A):
    r = Counter()
    for X in A:
        r.update(X)
    return {k: v for k, v in r.items() if v}


def times(x, c):
    return {k: v * c for k, v in x.items() if v * c}


def mul(A, B):
    if not B or not A:
        return {}
    r = Counter()
    for (j, b, x), i in A.items():
        for (k, c, y), h in B.items():
            w, s = norm(x + y)
            if s:
                r[j + k, c + b, w] += s * i * h
    return {k: v for k, v in r.items() if v}


def m(*A):
    r = sc()
    for x in A:
        r = mul(r, x)
    return r


def jet(t, u, deg=0):
    r = []
    for left in range(4):
        a = []
        for i in range(4):
            if i & ~left:
                continue
            j = left - i
            s = (-1) ** ((i.bit_count() + deg) * j.bit_count() + int(i == 2 and j == 1))
            a.append(times(mul(t[i], u[j]), s))
        r.append(add(*a))
    return r


def jadd(*v):
    return [add(*xs) for xs in zip(*v)]


def jtimes(t, c):
    return [times(a, c) for a in t]


def subst():
    p = [add(sc(3), sc(1, 2))] + list(map(var, (1, 2, 3)))
    q = [add(sc(-2), sc(2, 2))] + list(map(var, (5, 6, 7)))
    t = [sc(), {}, {}, {}]
    for i in (1, 2, 3):
        rhs = jadd(jtimes(jet(t, p), 2), jtimes(jet(jet(t, t), t), -8), jtimes(q, -1))
        t[i] = mul(sc(F(1, 2), 0, -1), rhs[i])
    s = jadd(p, jtimes(jet(t, t), -3))
    A = [sc(1, 1), {}, {}, {}]
    for i in (1, 2, 3):
        A[i] = mul(sc(F(1, 2), -1), add(s[i], times(jet(A, A)[i], -1)))
    R = list(map(var, (8, 9, 10, 11)))
    Z = list(map(var, (12, 13, 14, 15)))
    g = jadd(R, jtimes(jet(Z, t, 1), 2))
    yc = jadd(jet(R, t, 1), jet(Z, jadd(jtimes(s, F(1, 3)), jtimes(jet(t, t), -1)), 1))
    ys = jet(g, A, 1)
    return t, s, A, g, yc, ys


t, s, A, g, yc, ys = subst()


def letter(i):
    x = i // 8
    i %= 8
    if i & 1:
        return (A if x else t)[i // 2]
    return (ys if x else yc)[i // 2]


D = (2, 3, -1, -2)


def degree(w):
    return sum(D[i // 4] for i in w)


@cache
def res(a, b):
    if a % 2:
        raise ValueError("odd")
    k = -1 - a // 2
    if k < 0:
        return F(0)
    n = b + 1
    return (
        (-1) ** k
        * F(9) ** (n - k)
        * (comb(n, k) if n >= 0 else (-1) ** k * comb(-n + k - 1, k))
    )


def evalres(f, d):
    r = Counter()
    for (a, b, w), v in f.items():
        e = d - degree(w)
        if e > -5 or e == -6:
            continue
        assert e in (-5, -7), (e, w)
        r[w] += v * (res(a, b) if e == -5 else 3 * res(a, b) + res(a + 2, b))
    return {k: v for k, v in r.items() if v}


def words(B, shift=0):
    for a in product(range(3), range(3), range(3), range(3), range(3), range(B + 1)):
        u, v, x, y, w, f = a
        if u + v + w != 2 or x + u + w + f != B or y + v + w + f != B:
            continue
        n = 3 * B - 4 + shift - sum(a)
        if n < 0:
            continue
        cnt = [n, u, x, v, y, w, f]
        for split in product(*(range(k + 1) for k in cnt)):
            if sum(split) % 2 or any(
                max(split[i], cnt[i] - split[i]) >= 2 for i in (2, 4, 5)
            ):
                continue
            yield tuple(
                (8 * b + i)
                for b in (0, 1)
                for i in range(1, 8)
                for j in range(split[i - 1] if b else cnt[i - 1] - split[i - 1])
            )


def rows(B, shift=0):
    for w in words(B, shift):
        f = m(*(letter(i) for i in w))
        yield evalres(f, 3 * B - 6 + shift)


def V(k):
    return m(sc(1, -2 - 2 * k), s[1], s[2], *([s[3]] * (2 + 2 * k)), g[0], g[3])


weights = {
    (1, 2, 5, 6, 7, 7, 8, 12): 1,
    (1, 2, 5, 6, 7, 8, 11): -1,
    (1, 2, 5, 7, 7, 8, 10): 1,
    (1, 2, 6, 7, 7, 8, 9): -1,
    (1, 5, 6, 7, 7, 8, 14): 1,
    (1, 6, 7, 7, 7, 8, 12): 2,
    (2, 5, 6, 7, 7, 8, 13): -1,
    (2, 5, 7, 7, 7, 8, 12): -2,
}


def value(f, B):
    z = evalres(f, 3 * B - 6)
    return F(81, 8) * sum(
        z.get(tuple(sorted(w + (7,) * (B - 4))), 0) * c for w, c in weights.items()
    )


def projgen(n, extra):
    a = m(s[1], s[2], g[0], g[3], *([s[3]] * n))
    if extra:
        a = m(a, var(1), var(2))
    o = Counter()
    for wgt, t0 in weights.items():
        u = tuple(sorted(wgt + (7,) * (n - 2 + extra)))
        for (p, k, z), q in a.items():
            if z != u:
                continue
            assert not p
            v = q * t0 / F(3) ** n
            if 6 - degree(wgt) == -7:
                o[k + n] += 12 * v
                o[k + n + 1] -= v
            else:
                o[k + n] += v
    return {k: v for k, v in o.items() if v}


def form(n, b):
    z = comb(b + n - 1, n) + (3 * comb(b + n - 2, n - 1) if n else 0)
    return F(b * z, 4 * (n + 1) * 3 ** (b + 2 * n - 4))


def ranks(B):
    Z = list(rows(B))
    v = evalres(m(V(0), *([var(7)] * (B - 4))), 3 * B - 6)
    basis = sorted(set().union(v, *Z))
    assert len(Z) == {4: 306, 8: 2574}[B] and len(basis) == 15

    def matrix(vectors):
        return Mat([[str(f.get(w, 0)) for w in basis] for f in vectors])

    M = matrix(Z)
    wgt = {tuple(sorted(w + (7,) * (B - 4))): c for w, c in weights.items()}
    assert set(wgt) <= set(basis)
    col = Mat([[wgt.get(w, 0)] for w in basis])
    assert M.rank() == 14 and matrix(Z + [v]).rank() == 15
    assert M * col == Mat(len(Z), 1)
    assert (matrix([v]) * col)[0, 0] == fmpq(8, 81)
    print(
        "B, reflected words, coordinates, rank, rank with threshold",
        B,
        len(Z),
        len(basis),
        M.rank(),
        matrix(Z + [v]).rank(),
    )


def later():
    for shift, count, rank in ((1, 399, 4), (2, 488, 1)):
        Z = list(rows(4, shift))
        basis = sorted(set().union(*Z))
        M = Mat([[str(f.get(w, 0)) for w in basis] for f in Z])
        assert len(Z) == count and len(basis) == M.rank() == rank
        print("Old degree, reflected words, rank", 6 + shift, count, rank)


def verify():
    ranks(4)
    later()
    # Each dependence on n is affine after removing the common power.
    for n in (2, 3, 4, 6):
        assert projgen(n, 0) == {-3: 72 * (n + 2), -2: -6 * (n + 2)}
        assert projgen(n, 1) == {-3: -108}
        print(
            "Graded power, even projection, odd projection",
            n,
            projgen(n, 0),
            projgen(n, 1),
        )
    for excitation, gravitons in (
        (0, 0),
        (0, 1),
        (1, 0),
        (0, 4),
        (1, 2),
        (2, 2),
        (3, 2),
    ):
        B = 4 + 2 * excitation + gravitons
        h = m(V(excitation), *([s[3]] * gravitons))
        x = F(value(h, B), excitation + 1)
        assert x == form(excitation, B)
        print("Excitation, gravitons, threshold coefficient", excitation, gravitons, -x)
    # Independent compatibility with the integral 90-column calculation.
    first = value(m(V(0), *([s[3]] * 4)), 8)
    second = value(m(t[3], V(0), *([s[3]] * 3)), 8)
    assert (first, second) == (F(2, 81), -F(11, 1944))
    assert 189 * first + 648 * second == 1
    print(
        "Two complementary values, transported value",
        first,
        second,
        189 * first + 648 * second,
    )


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise SystemExit("Assertions required")
    verify()
    if sys.argv[1:] == ["--all"]:
        ranks(8)
