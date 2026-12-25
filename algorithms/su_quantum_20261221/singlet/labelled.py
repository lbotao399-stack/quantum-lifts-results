"""Check the polarized one-loop rule by direct coefficient extraction."""

import sys
from pathlib import Path
from itertools import product, combinations
from collections import Counter
from math import comb, factorial
from fractions import Fraction as Q
from functools import cache

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "g2_d2_20261219/checks"))
from components import (
    sign,
    inversions,
    component,
    mixed,
    norm,
    omega,
    theta_terms,
    physical,
)


@cache
def integ(p, q, r, s):
    return sum(
        Q(sign(i + j) * 2 * comb(p, i) * comb(q, j), (i + r + 1) * (i + j + r + s + 2))
        for i in range(p + 1)
        for j in range(q + 1)
    )


def ops(i, j):
    for c in range(max(0, 3 - j), min(i, 3) + 1):
        d = 3 - c
        n = i - c
        m = j - d
        for r, s in product(range(n + 1), range(m + 1)):
            l = r + s
            t = n + m - l
            b = sign(i + j + (i + 1) * j + d + (l + 1) * (t + 1) + c * m + (n - r) * s)
            b *= comb(i, c) * comb(j, d) * comb(n, r) * comb(m, s)
            b *= integ(r, n - r, s, m - s)
            idx = list(range(i + j))
            order = (
                idx[:r]
                + idx[i : i + s]
                + idx[r:n]
                + idx[i + s : i + m]
                + idx[n:i]
                + idx[i + m :]
            )
            yield (l, t), b, order, c, r, s


@cache
def cosets(i, c, r):
    for_remove = range(i)
    values = []
    for rem in combinations(for_remove, c):
        h = [j for j in for_remove if j not in rem]
        for keep in combinations(h, r):
            q = keep + tuple(j for j in h if j not in keep) + rem
            values.append((q, sign(inversions(q))))
    return values


def checkpair(x, y):
    i, j = len(x), len(y)
    raw = [x, y]
    bs = tuple(
        tuple((k, u * 10 + o) for o, k in enumerate(t)) for u, t in enumerate(raw)
    )
    source, _ = component(bs)
    source *= sign(sum(k >= 3 for b in raw for k in b))
    ans = Counter()
    for (l, t), b, order, c, r, s in ops(i, j):
        U = cosets(i, c, r)
        V = cosets(j, 3 - c, s)
        b /= len(U) * len(V)
        for (p, h), (q, v) in product(U, V):
            w = tuple(bs[0][a] for a in p) + tuple(bs[1][a] for a in q)
            tr = tuple(w[u][0] for u in order[-3:])
            if set(tr) != {0, 1, 2}:
                continue
            e = source * b * h * v * sign(inversions(tr))
            for d, plus, minus in omega(1):
                a = ((plus[0], 100),) + tuple(w[u] for u in order[:l])
                g = ((minus[0], 101),) + tuple(w[u] for u in order[l : l + t])
                if any(
                    len(set(k for k, _ in q if k < 3)) != sum(k < 3 for k, _ in q)
                    for q in (a, g)
                ):
                    continue
                k, (u, z) = component([a, g])
                ans[(0, 1), u, z] += e * k * d * norm(u) * norm(z)
    return {k: v for k, v in ans.items() if v}


@cache
def simplex(p, q, r, s):
    # The three nonnegative intervals have lengths u, v-u and 1-v.
    # The first gradient receives from input one or two with weights
    # 1-u,u. For the second gradient these are 1-v,v.
    return sum(
        Q(
            2
            * comb(p, i)
            * comb(s, j)
            * factorial(r + j)
            * factorial(i + s - j)
            * factorial(p - i + q),
            factorial(p + q + r + s + 2),
        )
        for i in range(p + 1)
        for j in range(s + 1)
    )


def direct(x, y):
    tx, dx = mixed(x)
    ty, dy = mixed(y)
    out = Counter()
    for a, X, Y in theta_terms((tx, ty)):
        for sel in product(range(2), repeat=len(dx) + len(dy)):
            left = tuple(x for x, j in zip(dx + dy, sel) if not j)
            right = tuple(x for x, j in zip(dx + dy, sel) if j)
            p, q = sel[: len(dx)].count(0), sel[: len(dx)].count(1)
            r, s = sel[len(dx) :].count(0), sel[len(dx) :].count(1)
            b = simplex(p, q, r, s)
            assert b == integ(p, q, r, s)
            for h, g, k in omega(1):
                v, w = physical(X, left + g), physical(Y, right + k)
                out[(0, 1), v, w] += a * b * h * norm(v) * norm(w)
    return {k: v for k, v in out.items() if v}


def alphabet(i):
    for q in range(min(3, i) + 1):
        for t in combinations(range(3), q):
            for u in range(i - q + 1):
                yield t + (3,) * u + (4,) * (i - q - u)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    tested = active = entries = 0
    for i in range(1, 5):
        for j in range(i, min(6, 8 - i) + 1):
            for x, y in product(alphabet(i), alphabet(j)):
                z = direct(x, y)
                tested += 1
                if not {0, 1, 2} <= set(x + y):
                    assert not z
                    continue
                u = checkpair(x, y)
                if z != u:
                    print("FAIL", x, y, z, u)
                    sys.exit(1)
                active += bool(z)
                entries += len(z)
            print(i, j, tested, active, entries, flush=True)
    assert (tested, active, entries) == (4869, 1148, 20500)
