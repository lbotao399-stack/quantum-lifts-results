"""Generate the signed poles as labelled graphs, modulo signs and permutations."""

from collections import Counter
from functools import lru_cache
from itertools import product, combinations

# Balanced radix encoding of 4 times each coefficient in
# 1, e, mu, u_1, ..., u_r. A tree step has size at most one.
RAD = 256
a, e, m = 4, 4 * RAD, 4 * RAD**2
ep = (a + e, a - e, -a + m, -a - m)


def forms(k):
    for i in range(k):
        yield tuple(int(i == j) for j in range(k))
    for i, j in combinations(range(k), 2):
        for s in (1, -1):
            yield tuple(int(h == i) + s * int(h == j) for h in range(k))


def dot(row, x):
    return sum(a * b for a, b in zip(row, x))


def sign(x):
    return (x > 0) - (x < 0)


def data(g, r, odd=False):
    """Each pair lists the selected denominator labels and numerator labels."""
    u = [4 * RAD ** (3 + j) for j in range(r)]
    H = [b // 2 for b in (ep[:2] if g == "C" else ep[2:])]
    A = [*H, *[a + s * b for b in u for s in [1, -1]]]
    B = [0, m if g == "B" else a]
    if g == "C":
        B = [(e + m) // 2, (e - m) // 2]
    N = B + [x + b for b in u for x in (m, -m)]
    D = [0, 2 * a, e + m, e - m]
    if odd:
        A.extend(ep)
        N.extend(D)
    return (tuple(A), tuple(N)), (ep, tuple(D))


def show(n):
    x = []
    while n:
        y = (n + RAD // 2) % RAD - RAD // 2
        n = (n - y) // RAD
        x.append(y)
    return tuple(x)


@lru_cache(None)
def cycles(t):
    v = set()
    for p in product((*ep, *[-i for i in ep]), repeat=t):
        x = sum(p) // 2
        y = [abs(x)]
        for h in p[:-1]:
            x -= h
            y.append(abs(x))
        v.add(tuple(sorted(y)))
    return v


@lru_cache(None)
def graphs(g, moving, o, k):
    """One set of fixed variables or one moving colour. No colour specializations."""
    assert 0 <= k <= 6 and 4 * (2 * k + 2) < RAD // 2
    if k == 0:
        return {()}
    pol = data(g, int(moving), o)[0][0]
    # The first two single poles are the fixed anchors.
    if moving:
        assert not o
        pol = pol[2:]
    ans = set()
    for v in graphs(g, moving, o, k - 1):
        for p in pol:
            ans.add(tuple(sorted((*v, abs(p)))))
        for x in set(v):
            for p in ep:
                for h in (x + p, x - p):
                    ans.add(tuple(sorted((*v, abs(h)))))
    if not moving:
        for j in range(2, k + 1):
            for v in graphs(g, False, o, k - j):
                for h in cycles(j):
                    ans.add(tuple(sorted((*v, *h))))
    return ans


@lru_cache(None)
def pointed(m):
    """Can a single vector pair positively with every active covector?"""
    # difference constraints A*s>0 on signed directed graph
    k = len(m[0])
    z = [0] * (2 * k + 1)
    edges = []
    for row in m:
        v = [(j + 1) * x for j, x in enumerate(row) if x]
        if len(v) == 1:
            v.append(0)
        a, b = v
        edges.extend([(-a, b), (-b, a)])
    for _ in z:
        change = False
        for i, j in edges:
            if z[i] >= z[j]:
                z[j] = z[i] + 1
                change = True
        if not change:
            return True
    return False


@lru_cache(None)
def roots(g, o, move):
    def count(x):
        p, n = x
        return {i: s for t in p for s, i in [(1, t), (-1, -t)]}, Counter(
            s * t for t in n for s in (1, -1)
        )

    return list(map(count, data(g, move, o)))


@lru_cache(None)
def orbits(k):
    return list(forms(k))


def station(g, o, move, x):
    P = []
    N = []
    A = roots(g, o, move)
    for j, u in enumerate(orbits(len(x))):
        p, n = A[j >= len(x)]
        z = dot(u, x)
        if z in p:
            P.append(tuple(p[z] * v for v in u))
        if z in n:
            N.extend([u] * n[z])
    return tuple(P), tuple(N)


@lru_cache(None)
def num(x):
    return (show(x) + (0, 0, 0, 0))[0]


def cost(g, o, move, x):
    """Order before dividing by the sphere mass squared."""
    v = list(map(num, x))
    k = len(x)
    E = 3 * k + 2 * o
    w = {0: 6, 4: -4, 8: 1}
    for i, t in enumerate(v):
        if move:
            E += {0: 2, 4: -1}.get(abs(t), 0)
        else:
            E += ({0: 2, 4: 1, 2: -2} if g == "D" else {0: 4, 2: -2}).get(abs(t), 0)
            if o:
                E += w.get(abs(t), 0)
        for s in v[:i]:
            E += w.get(abs(s - t), 0)
            if not move:
                E += w.get(abs(s + t), 0)
    return E
