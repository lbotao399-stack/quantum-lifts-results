"""Highest generator polynomials modulo all three flavour translations."""

from itertools import product, combinations
from collections import Counter
from functools import cache
import gzip
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SU = ROOT.parent / "su_windows_20261220"


def configure(n, prime, alternate):
    global G, ids, ks, P, N, T, K, other
    P = prime
    N = n
    K = 3
    T = (2 * n - 2, 4, 4)
    other = alternate
    G = generators(N)
    ids = {g: i for i, g in enumerate(G)}
    ks = [len(g[1]) for g in G]
    for f in (reduce, act, basis):
        f.cache_clear()


def sg(i):
    return 1 - 2 * (i % 2)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def sub(u, v):
    return tuple(x - y for x, y in zip(u, v))


def unit(i):
    return tuple(int(i == j) for j in range(3))


def alpha(w, t):
    return tuple(y - (j in t) for j, y in enumerate(w))


def generators(n):
    a = []
    for w in product(range(n + 1), repeat=3):
        J = [i for i in range(3) if w[i]]
        for k in range(len(J)):
            if not 2 <= sum(w) - k <= n:
                continue
            for t in combinations((J[:-1] if other else J[1:]), k):
                a.append((w, t))
    return sorted(
        a, key=lambda g: (len(g[1]), tuple(-i if other else i for i in g[0]), g[1])
    )


@cache
def reduce(w, t):
    if min(w) < 0 or len(set(t)) < len(t):
        return ()
    if not t:
        return ((ids[w, ()], 1),)
    s = sg(sum(x > y for i, x in enumerate(t) for y in t[i + 1 :]))
    t = tuple(sorted(t))
    pivot = (max if other else min)(i for i, b in enumerate(w) if b)
    if pivot not in t:
        return ((ids[w, t], s),)
    out = []
    for i, v in enumerate(w):
        if i == pivot or i in t or not v:
            continue
        tt = tuple((i if j == pivot else j) for j in t)
        z = sg(sum(x > y for j, x in enumerate(tt) for y in tt[j + 1 :]))
        c = -s * z * v * pow(w[pivot], -1, P) % P
        out.append((ids[w, tuple(sorted(tt))], c))
    return tuple(out)


@cache
def act(i, a, b=-1):
    w, t = G[i]
    if b == -1:
        return reduce(add(w, unit(a)), (a,) + t)
    h = sub(add(w, unit(a)), unit(b))
    z = Counter()
    if w[b] - (b in t) > 0:
        for j, c in reduce(h, t):
            z[j] += c * (w[b] - (b in t))
    if b in t:
        u = tuple(a if j == b else j for j in t)
        for j, c in reduce(h, u):
            z[j] += c
    return tuple((j, c % P) for j, c in z.items() if c % P)


@cache
def basis(w, k):
    if not sum(w) and not k:
        return [()]
    if sum(w) - k < 2 or k < 0 or min(w) < 0:
        return []
    z = []
    for i, (v, t) in enumerate(G):
        if len(t) > k:
            break
        a = sub(w, v)
        if min(a) < 0:
            continue
        for u in basis(a, k - len(t)):
            if not u or (u[0] > i or u[0] == i and not len(t) % 2):
                z.append((i,) + u)
    return z


def times(g, u):
    if ks[g] % 2 and g in u:
        return None, 0
    return tuple(sorted((g,) + u)), sg(ks[g] * sum(ks[i] for i in u if i < g))


def action(u, a, b=-1):
    z = Counter()
    for j, i in enumerate(u):
        q = u[:j] + u[j + 1 :]
        # move original i to first position before applying the operator
        x = sg(ks[i] * sum(ks[g] for g in u[:j]))
        for t, c in act(i, a, b):
            v, s = times(t, q)
            if s:
                z[v] += s * c * x
    return {x: c % P for x, c in z.items() if c % P}


def dims(n):
    z = {}
    with gzip.open(SU / ("data/su%d.csv.gz" % n), "rt") as f:
        for r in csv.DictReader(f):
            if (
                r["n_plus"] == "0"
                and r["n_minus"] == "0"
                and int(r["C"]) == sg(int(r["Y"]))
            ):
                w = tuple(int(r["theta_" + str(i)]) for i in range(1, 4))
                z[w, sum(w) - int(r["Y"])] = int(r["stable_image"])
    return z


class Rows:
    def __init__(self):
        self.rows = {}

    def add(self, z):
        r = self.rows
        z = dict(z)
        while z:
            t = (max if other else min)(z)
            a = z[t]
            if t not in r:
                b = pow(a, -1, P)
                r[t] = {y: c * b % P for y, c in z.items()}
                return True
            for y, c in r[t].items():
                k = (z.get(y, 0) - a * c) % P
                if k:
                    z[y] = k
                else:
                    z.pop(y, None)
        return False


def high(T, K):
    # Compute the quotient by the two lowering images.
    B = basis(T, K)
    pos = {v: i for i, v in enumerate(B)}
    r = Rows()
    for i in (1, 0) if other else (0, 1):
        for u in basis(sub(add(T, unit(i)), unit(i + 1)), K):
            z = action(u, i + 1, i)
            if z:
                r.add({pos[t]: c for t, c in z.items()})
    print("highest", T, K, len(B), len(B) - len(r.rows), flush=True)
    pr = {}
    m = 0
    for i in range(len(B)) if other else reversed(range(len(B))):
        if i not in r.rows:
            pr[B[i]] = {m: 1}
            m += 1
        else:
            q = Counter()
            for j, c in r.rows[i].items():
                if j != i:
                    for x, d in pr[B[j]].items():
                        q[x] -= d * c
            pr[B[i]] = {x: c % P for x, c in q.items() if c % P}
    return pr, m


def shift(u, a, L):
    z = Counter()
    for v, c in action(u, a).items():
        for i, b in L[v].items():
            z[i] += b * c
    return {i: b % P for i, b in z.items() if b % P}


def compress(rows, m):
    r = Rows()
    for h in rows:
        r.add(h)
    h = {}
    b = 0
    for i in range(m) if other else reversed(range(m)):
        if i not in r.rows:
            h[i] = {b: 1}
            b += 1
        else:
            q = Counter()
            for j, c in r.rows[i].items():
                if j != i:
                    for a, d in h[j].items():
                        q[a] -= d * c
            h[i] = {x: c % P for x, c in q.items() if c % P}
    return h, b


def product_map(T, K):
    p, m = high(T, K)
    d = []
    for i in range(3):
        for u in basis(sub(T, unit(i)), K - 1):
            d.append(shift(u, i, p))
    b, n = compress(d, m)
    print("primitive", n, flush=True)
    assert (m, n) == {3: (9, 3), 4: (139, 31)}[N]
    res = {}
    for x, y in p.items():
        c = Counter()
        for i, z in y.items():
            for j, a in b[i].items():
                c[j] += z * a
        res[x] = {i: z % P for i, z in c.items() if z % P}
    return res, n
