"""The universal columns as commuting trace symbols with two exterior pairs."""

from pathlib import Path
from itertools import combinations
from collections import Counter
from functools import cache, lru_cache
from math import prod, factorial, gcd, lcm
from flint import fmpq_mat as Mat, fmpq as Q
import numpy as np
import sys
from words import shuf, sign

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "line"))
import chart  # noqa: E402
from frame import FRAME  # noqa: E402
from basis import take, load  # noqa: E402

base = Path(".")


def code(t):
    return tuple(ord(i) - 64 for i in t)


@cache
def labels(q):
    return tuple(
        tuple(sorted(left + (() if k == 1 else (k,))))
        for u, j, k in menu(q)
        for left in [labels(u)[j] if u else ()]
    )


@cache
def rawmenu(q):
    t, y = q
    all = []
    for r in (base / "source" / (t + "-" + str(y))).read_text().splitlines():
        u, z, k = r.split()
        k = int(k)
        if k == 3 or k < 0:
            break
        v = (u, int(z))
        all.extend((v, j, k) for j in range(len(picks(v))))
    if len(t) == 1 and y == code(t)[0]:
        all.append((None, 0, y))
    return all


@cache
def picks(q):
    return list(
        map(int, (base / "pick" / (q[0] + "-" + str(q[1]))).read_text().split())
    )


@cache
def menu(q):
    return [rawmenu(q)[j] for j in picks(q)]


bits = [1, 8, 64, 512]


def power(i):
    return 1 << (i + 12)


pairs = list(combinations(range(4), 2))


@cache
def unpack(x):
    return tuple(i for i, z in enumerate(bits) for _ in range(x // z % 8)), tuple(
        y for i, y in enumerate(pairs) if x & power(i)
    )


@cache
def isodd(x):
    return (x >> 12).bit_count() % 2


@cache
def dos(x, i, j, m):
    if x == 0:
        return ()
    ans = Counter()
    e = x // bits[i] % 8
    if not m and e:
        ans[x - bits[i] + bits[j]] += e
    if m and i != j and e:
        p = power(pairs.index(tuple(sorted((i, j)))))
        if not x & p:
            ans[x - bits[i] + p] += e * sign(
                int(i > j) + (x & (p - 1) & ~4095).bit_count()
            )
    if not m:
        for step, v in enumerate(pairs):
            if x & power(step) and i in v and j not in v:
                r = tuple(j if a == i else a for a in v)
                a, b = power(step), power(pairs.index(tuple(sorted(r))))
                if not x & b:
                    ans[x - a + b] += shuf(r) * sign(
                        (x & (a - 1) & ~4095).bit_count()
                        + ((x - a) & (b - 1) & ~4095).bit_count()
                    )
    return tuple(ans.items())


def insertrow(w, a):
    if not a:
        return w, 1
    if not isodd(a):
        return tuple(sorted(w + (a,))), 1
    if a in w:
        return None, 0
    return tuple(sorted(w + (a,))), sign(sum(isodd(b) for b in w if b < a))


def act(v, i, j, m=False):
    z = Counter()
    for (w, b), n in v.items():
        if b and not m:
            for a, d in dos(b, i, j, False):
                z[w, a] += n * d
        c = n
        for k, x in enumerate(w):
            for a, d in dos(x, i, j, m):
                t = w[:k] + w[k + 1 :]
                u, s = insertrow(t, a)
                if s:
                    z[u, b] += s * c * d
            # moving selected input to front
            if isodd(x):
                c = -c
    return {u: v for u, v in z.items() if v}


def box(v, t, i):
    g = [(t[j] - t[i] + i - j - 1) for j in range(i)]
    assert min(g + [1]) > 0
    ans = [None] * i + [v]
    # store output over common denominator by recursion
    for j in reversed(range(i)):
        z = Counter()
        for k in range(j + 1, i + 1):
            a = act(ans[k], j, k)
            fac = prod(g[j + 1 : k])
            for u, c in a.items():
                z[u] -= c * fac
        ans[j] = {u: c for u, c in z.items() if c}
    r = {}
    for j, a in enumerate(ans):
        h = prod(g[:j])
        for (w, b), c in a.items():
            r[w, b + bits[j]] = r.get((w, b + bits[j]), 0) + h * c
    return {u: c for u, c in r.items() if c}


def append(v, s, t, k):
    a = {(w, 0): c for w, c in v.items()}
    d = list(s) + (len(t) - len(s)) * [0]
    for i in range(len(t)):
        while d[i] < t[i]:
            a = box(a, d, i)
            d[i] += 1
    if k == 1:
        z = Counter()
        for j in range(4):
            b = {(w, 0): c for (w, r), c in a.items() if r == bits[j]}
            for i in range(4):
                if i == j:
                    continue
                for (w, r), c in act(b, i, j, True).items():
                    z[w] += c
    else:
        z = Counter()
        for (w, x), c in a.items():
            z[tuple(sorted(w + (x,)))] += c
    return {w: c for w, c in z.items() if c}


@lru_cache(maxsize=100)
def rep(q, j):
    t, y = q
    v, h, k = menu(q)[j]
    if v is None:
        return {(y,): 1}
    return append(rep(v, h), code(v[0]), code(t), k)


def highest(v):
    for j in range(1, 4):
        z = act({(w, 0): c for w, c in v.items()}, j, j - 1)
        if z:
            print("fail raising", j, len(z), next(iter(z.items())))
            return False
    return True


target = "FECB", 14
toks = (2, 2, 2, 4, 4)


def multi(t):
    return prod(factorial(n) for n in Counter(t).values())


@cache
def fs(x):
    return multi(unpack(x)[0])


def coordinates():
    U = (
        FRAME.inv()
        * load(HERE.parent / "line" / "projection.txt")
        * chart.rows()
        * load("r7/FECB.all")
    )
    v = take(U, picks(target))
    assert v * load(HERE.parent / "line" / "basis.txt") == Mat([[1, 0], [0, 1]])
    return Mat([[609, 940]]) * U


def pairing(r, v):
    return sum(
        c * r[w] * multi(w) * prod(fs(q) for q in w) for w, c in v.items() if w in r
    )


def get():
    u = coordinates()
    rows = [i for i, a in enumerate(labels(target)) if a == toks]
    assert len(rows) == 139
    vi = []
    d = []
    a = {}
    for i in rows:
        v = rep(target, i)
        assert highest(v)
        e = gcd(*v.values())
        d.append(e)
        vi.append({a.setdefault(w, len(a)): c // e for w, c in v.items()})
    wts = [multi(w) * prod(fs(q) for q in w) for w in a]
    print("monomials", len(a), "weight", max(wts))
    B = np.zeros((len(rows), len(a)), dtype=np.int64)
    for i, v in enumerate(vi):
        for j, c in v.items():
            B[i, j] = c

    assert int(abs(B).max()) ** 2 * max(wts) * len(a) < 2**63
    G = (B * np.array(wts, dtype=np.int64)) @ B.T
    assert (G == G.T).all()
    g = Mat(G.tolist())
    y = take(u, [picks(target)[i] for i in rows]).transpose()
    for i, e in enumerate(d):
        y[i, 0] /= e
    c = g.solve(y, algorithm="dixon")
    assert g * c == y
    print("Gram rank", g.nrows())
    den = lcm(*(int(x.q) for x in c.entries()))
    vals = [0] * len(a)
    for row, x in zip(vi, c.entries(), strict=True):
        h = int(x * den)
        for j, v in row.items():
            vals[j] += h * v
    h = gcd(*vals)
    r = {w: c // h for w, c in zip(a, vals, strict=True) if c}
    assert highest(r)
    scale = Q(den, h)
    print("stable dual", len(r), "scale", scale, flush=True)
    # Also test all alternate append paths in the relevant profile.
    n = 0
    for j, (q, i, k) in enumerate(rawmenu(target)):
        s = labels(q)[i]
        if k != 1:
            s = tuple(sorted(s + (k,)))
        if s == toks:
            v = append(rep(q, i), code(q[0]), code(target[0]), k)
            assert pairing(r, v) == scale * u[0, j]
            n += 1
        else:
            assert not u[0, j]
    assert n == 518
    print("all pivot recipes", len(picks(target)), "profile comparisons", n)
    rep.cache_clear()
    return r
