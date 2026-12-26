"""Highest projection after deleting one quadratic scalar trace in the FCCB route."""

from fractions import Fraction as F
from functools import cache
from collections import Counter, defaultdict
from itertools import product, combinations
from section import combine, clean, code, gen, coeffs, eq
from symbols import act, bits


def delete(V):
    # delete scalar length 2
    D = defaultdict(Counter)
    for w, c in V.items():
        for j, (h, i, r) in enumerate(w):
            if h == "L" and len(r) == 2 and r[0] > 0:
                D[r][w[:j] + w[j + 1 :]] += c
    return dict(D)


def cs(r):
    return sum(k * (k - 1 - 2 * i) // 2 for i, k in enumerate(r))


def transfer(t, V):
    n = len(t)
    G = delete(V)

    def cbase(v, i, j):
        z = Counter()
        for (f, g), q in v.items():
            for k, c in move(f, g, i, j).items():
                z[k] += q * c
        return clean(z)

    @cache
    def move(f, g, i, j):
        if i > j:
            return {(((i, j),) + f, g): 1}
        if i == j:
            return {
                (f, g): t[i]
                - g.count(i)
                + sum(int(k == i) - int(step == i) for k, step in f)
            }
        if not f:
            if i not in g:
                return {}
            u = list(g)
            u.remove(i)
            u.append(j)
            return {((), tuple(sorted(u))): -(g.count(j) + 1)}
        (a, b), r = f[0], f[1:]
        V0 = {(((a, b),) + v, w): c for (v, w), c in move(r, g, i, j).items()}
        if j == a:
            V0 = combine([V0, move(r, g, i, b)], [1, 1])
        if b == i:
            V0 = combine([V0, move(r, g, a, j)], [1, -1])
        return V0

    @cache
    def dis(f, g):
        if not f:
            return G.get(g, {})
        (j, i), e = f[0], f[1:]
        v = dis(e, g)
        if j >= 3:
            return gen(v, ((i, j, False, 1),))
        assert (i, j) == (1, 2)
        z = move(e, g, i, j)
        h = combine([dis(*key) for key in z], z.values())
        return combine([gen(v, coeffs(i)), h], [1, 1])

    def lap(h):
        z = Counter()
        for i, j in combinations(range(1, n), 2):
            z.update(cbase(cbase(h, i, j), j, i))
        return clean(z)

    def removals(p):
        return (
            u
            for u in product(*(range(a - b + 1) for a, b in zip(p, p[1:] + (0,))))
            if sum(u) == 2
        )

    u = {((), (1, 1)): 1}
    goal = cs(code("FCCB"))
    for k in sorted(set(cs([i - j for i, j in zip(t, v)]) - goal for v in removals(t))):
        if k > 0:
            u = combine([u, lap(u)], [1, -F(1, k)])
    for i in range(3):
        a = cbase(u, i, i + 1)
        assert not combine([dis(*g) for g in a], a.values()), i
    y = combine([dis(*g) for g in u], u.values())
    assert not any(eq(y, code("FCCB"), i) for i in range(3))
    return y


def deleted(v):
    s = Counter()
    for w, c in v.items():
        if 2 * bits[1] in w:
            a = list(w)
            a.remove(2 * bits[1])
            s[tuple(a)] += c * w.count(2 * bits[1])
    return {w: c for w, c in s.items() if c}


def lop(v):
    z = Counter()
    for i in range(4):
        for j in range(i + 1, 4):
            f = act({(w, 0): c for w, c in v.items()}, j, i)
            g = act(f, i, j)
            for (w, _), c in g.items():
                z[w] += c
    return {w: c for w, c in z.items() if c}


def split(w, t):
    if not t:
        yield ()
        return
    for i in range(min(w, t[0]) + 1):
        for r in split(w - i, t[1:]):
            if sum(r) + i == w:
                yield (i,) + r


def project(v):
    p = (6, 5, 3, 2)
    for rem in split(2, tuple(q - r for q, r in zip(p, p[1:] + (0,)))):
        t = [a - b for a, b in zip(p, rem)]
        k = cs(t) - cs([6, 3, 3, 2])
        if k <= 0:
            continue
        h = Counter(lop(v))
        for w, c in v.items():
            h[w] -= k * c
        v = {w: c for w, c in h.items() if c}
        print("trace projection", k, len(v))
    return v


def trace(v):
    a = deleted(v)
    print("trace deletion", len(a))
    assert not project(a)
