"""Pass to symmetric open paths, keeping the cut correction on the full words."""

from fractions import Fraction as F
from math import gcd, lcm, prod
from functools import cache
from collections import Counter, defaultdict
from itertools import permutations, product
from flint import fmpq_mat
from words import Edge, lift, sign, shuf, rec
from cycles import combine, primitive as ints, diff

A = Edge()


def primitive(v):
    v = {w: c for w, c in v.items() if c}
    step = lcm(*(c.denominator for c in v.values()))
    a = {w: int(step * c) for w, c in v.items()}
    d = gcd(*a.values()) or 1
    return {w: c // d for w, c in a.items()}, F(d, step)


@cache
def perm(a):
    tags = {"A": (0, 0), "L": (-1, -1), "B": (0, 1), "C": (1, 1)}
    i, j = tags[a[0]]
    return tuple(sorted({rec(i, w, j) for w in permutations(a[1:])}))


def expand(r):
    w = [perm(t) for t in r]
    return A.reduce({p: 1 for p in product(*w)}), prod(map(len, w))


@cache
def local_lift(a, b):
    r, k = expand([a, b])
    H = lift(A, r, "5", "5")
    z = Counter()
    for w, c in H.items():
        assert len(w) == 1 and w[0][0] == 0 == w[0][2]
        v = tuple(7 if len(h) == 3 else 1 << (int(h[0]) - 1) for h in w[0][1])
        z[v] += c
    return z, k


@cache
def check_internal(b):
    return lift(A, expand([b])[0], "5", "5")


def apply_lift(X):
    z = Counter()
    for v, c in X:
        b = next(t for t in v if t[0] == "B")
        # A contraction wholly on B cancels between the two endpoint rules.
        if b.count("5") == 2:
            assert not check_internal(b)
        a = list(v)
        a.remove(b)
        for i, t in enumerate(a):
            if t[0] != "A" or t.count("5") + b.count("5") != 2:
                continue
            s = tuple(a[:i] + a[i + 1 :])
            h, g = local_lift(t, b)
            for w, d in h.items():
                z[s, w] += F(c * d, g)
    return primitive(z)


@cache
def parity(k):
    return (k.bit_count() - 1) % 2


@cache
def ext(a, b):
    if a & b:
        return 0
    return sign(sum((b & ((1 << i) - 1)).bit_count() for i in range(4) if a >> i & 1))


@cache
def joined(v):
    p = 0
    ans = Counter()
    for i, (u, w) in enumerate(zip(v, v[1:])):
        p += parity(u)
        f = ext(u, w)
        if f:
            ans[v[:i] + (u + w,) + v[i + 2 :]] += sign(p) * f
    return tuple((i, j) for i, j in ans.items() if j)


def d(z):
    a = Counter()
    for v, c in z.items():
        for w, h in joined(v):
            a[w] += c * h
    return {w: c for w, c in a.items() if c}


@cache
def rev(w):
    n = sum(parity(t) for t in w)
    return sign(len(w) + n * (n - 1) // 2)


def remove_reversal(g):
    z = Counter()
    for v, c in g.items():
        z[v] += c
        z[v[::-1]] += c * rev(v)
    return {w: c for w, c in z.items() if c}


@cache
def raise_word(w):
    for i, a in enumerate(w):
        if parity(a) or a.bit_count() > 1:
            b = a & -a
            return w[:i] + (b, a - b) + w[i + 1 :]
        if i + 1 < len(w) and a < w[i + 1] & -w[i + 1]:
            break


def fill(z):
    z = Counter(z)
    acc = Counter()
    loops = 0
    while z:
        loops += 1
        assert loops < 1000
        h = Counter()
        for w, c in z.items():
            v = raise_word(w)
            if v:
                h[v] += c
        assert h
        for v, c in h.items():
            acc[v] += c
            for w, step in joined(v):
                z[w] -= step * c
                if not z[w]:
                    del z[w]
    return {w: c for w, c in acc.items() if c}


def first(X):
    y, g = apply_lift(X)
    print("triple at zero odd ends", len(y))
    b = defaultdict(dict)
    for (s, w), c in y.items():
        b[s][w] = c
    z = Counter()
    for s, m in b.items():
        a = remove_reversal(m)
        assert not d(a), (s, len(a), len(d(a)))
        h = fill(a)
        assert d(h) == a
        for w, c in h.items():
            z[s, w] += c * g / 2
    print("triple primitive", len(z))
    return z


@cache
def code(w):
    a, r, b = w
    assert a in (-1, 0) and b in (-1, 0, 1)
    return (
        ("L" if a < 0 else "B" if b else "A"),
        tuple(
            sum({"a": 1, "b": 2, "c": 4}.get(i, 0) or (1 << (int(i) - 1)) for i in s)
            for s in r
        ),
    )


@cache
def dual_selection(a, b):
    def run(t):
        z = A.dual(t, "5", "5")
        G = Counter()
        for w, c in z.items():
            G[tuple(code(s) for s in w)] += c
        return G

    v = (a, b) if b else (a,)
    r, d = expand(v)
    z = run(r)
    if a.count("5") == 2 and b:
        g = A.reduce(
            {
                v0 + (p,): h
                for v0, h in A.dual(expand((a,))[0], "5", "5").items()
                for p in perm(b)
            }
        )
        for v0, c in g.items():
            w = tuple(code(s) for s in v0)
            z[w] = z.get(w, 0) - c
    return {w: c for w, c in z.items() if c}, d


def duties(v):
    ids = [i for i, t in enumerate(v) if "5" in t]
    if len(ids) == 2:
        yield v[ids[0]], v[ids[1]], tuple(s for i, s in enumerate(v) if i not in ids)
    else:
        i = ids[0]
        yield v[i], "", v[:i] + v[i + 1 :]
        for j, t in enumerate(v):
            if j == i:
                continue
            yield v[i], t, tuple(u for h, u in enumerate(v) if h not in (i, j))


def groups(X):
    z = Counter()
    for v, c in X:
        for a, b, t in duties(v):
            z[a, b, t] += c
    return z


@cache
def pol(w):
    # all orderings of a fixed multiset
    if not w:
        return ((),)
    return tuple(
        (x,) + v
        for x in sorted(set(w))
        for v in pol(w[: w.index(x)] + w[w.index(x) + 1 :])
    )


@cache
def lists(v):
    return tuple(j for k in v for j in [1, 2, 4, 8] if k & j)


@cache
def orb(v):
    return pol(tuple(sorted(lists(v))))


@cache
def tree(w):
    # all gradients on a path to the descending representative
    v = list(w)
    z = []
    while True:
        i = next((i for i in range(len(v) - 1) if v[i] < v[i + 1]), None)
        if i is None:
            break
        z.append(tuple(v[:i] + [v[i] + v[i + 1]] + v[i + 2 :]))
        v[i], v[i + 1] = v[i + 1], v[i]
    return z


@cache
def invtable(chars):
    d = defaultdict(list)
    for w in pol(chars):
        for t in tree(w):
            d[t].append(w)
    return d


@cache
def h(v):
    o = orb(v)
    v0 = tuple(sorted(o[0]))
    r = invtable(v0)
    # average with reverse direction (odd end sign cancels with H)
    a = r.get(v, [])
    b = r.get(v[::-1], [])
    ans = Counter(a)
    for w in b:
        ans[w[::-1]] -= 1
    return ans, len(a) - len(b), 2 * len(o)


@cache
def bitcode(w):
    return sum(1 << (4 * int(x) - 4) for x in w)


@cache
def symcode(w):
    return sum(1 << ((x.bit_length() - 1) * 4) for x in w)


@cache
def togen(k, w):
    n = len(w)
    if k in ("A", "L") and n % 2 or k == "C" and n % 2 == 0:
        return None
    return (k, symcode(w))


@cache
def marked_cut(k, w):
    z = Counter()
    m = len(w)
    if k == "L":
        assert not m % 2
        z[("B", symcode(w)),] += 2 * m
    else:
        end = int(k == "B")
        for i in range(1, m):
            for x in (0, 1):
                # W=x beta + beta x. Starting endpoint even.
                if x:
                    a = togen("B", w[:i])
                    b = togen("A" if not end else "B", w[i:])
                    s = 1
                else:
                    a = togen("A", w[:i])
                    b = togen("B" if not end else "C", w[i:])
                    s = sign(m - i) if not end else 1
                if not a or not b:
                    continue
                if a[0] == b[0] == "B":
                    if a == b:
                        continue
                    s *= 1 if a < b else -1
                z[tuple(sorted((a, b)))] += s
    return {a: c for a, c in z.items() if c}


@cache
def one(k, v):
    # f(v) = sym(delta h(v)); zero on completely symmetric input to h
    assert k in ("A", "B")
    z = Counter()
    g, t, step = h(v)
    o = orb(v)
    for w in o:
        c = g.get(w, 0) * len(o) - t
        if not c:
            continue
        for e, d in marked_cut(k, w).items():
            z[e] += c * d
    return {w: F(c, step) for w, c in z.items() if c}


def add(z, c, a, others):
    for w, b in a.items():
        seq = w + others
        odds = [s for k, s in seq if k == "B"]
        if len(set(odds)) != len(odds):
            continue
        z[tuple(sorted(seq))] += c * b * shuf(odds)


@cache
def uncode(s):
    return (s[0], bitcode(s[1:]))


def state(z, m, c, v):
    # project spectator singles. Move the active factor to the front.
    (i,) = [j for j, (_, u) in enumerate(v) if any(parity(b) for b in u)]
    k, u = v[i]
    other = tuple(togen(a, b) for j, (a, b) in enumerate(v) if i != j)
    if None in other:
        return
    if k == "L":
        assert not other
        m[u] += c
    else:
        # moving whole active to front. Its parity is odd for A and even for B.
        add(
            z,
            c * sign(sum(a == "B" for a, _ in v[:i]) * int(k != "B")),
            one(k, u),
            other,
        )


@cache
def subZ(a, b):
    z = Counter()
    m = Counter()
    r, d = dual_selection(a, b)
    for v, c in r.items():
        state(z, m, F(c, d), v)
    return z, m


def operator(X):
    z = Counter()
    circles = Counter()
    for (a, b, S), n in groups(X).items():
        Local, m = subZ(a, b)
        others = tuple(map(uncode, S))
        add(z, n, Local, others)
        for w, c in m.items():
            circles[S, w] += n * c
    print("first action", len(z), "circles", len(circles), flush=True)
    return z, circles


@cache
def cut1(v):
    # odd-degree single A word, contains a double
    z = Counter()
    p = 0
    for i in range(1, len(v)):
        p += parity(v[i - 1])
        for j in (0, 1):
            a, b = v[:i], v[i:]
            if j:
                k, step = "B", "A"
                a0 = a
                b0 = b
                s = 1
            else:
                k, step = "A", "B"
                a0 = a
                b0 = b[::-1]
                s = sign(len(b) + 1 - p)
            assert p == 0 or p == 1
            if p:
                t = togen(step, b0)
                if t:
                    add(z, s * sign(p), one(k, a0), (t,))
            else:
                t = togen(k, a0)
                if t:
                    add(z, s * sign(k == "B"), one(step, b0), (t,))
    return {w: c for w, c in z.items() if c}


def coupled(y):
    z = Counter()
    for (s, w), v in y.items():
        others = tuple(map(uncode, s))
        # delta on active term + on all remaining symmetric ones with minus for preceding double
        add(z, v, cut1(w), others)
        for u, d in diff({others: 1}, "delta").items():
            add(z, -v * d, one("A", w), u)
    print("cut correction", len(z), flush=True)
    return z


def canon(v):
    w = min(v[i:] + v[:i] for i in range(len(v)))
    r = min(w[::-1][i:] + w[::-1][:i] for i in range(len(w)))
    if w < r:
        return w, 1
    if w > r:
        return r, rev(w)
    return w, int(rev(w) == 1)


def cjoin(v):
    a = Counter()
    for i in range(len(v)):
        w = v[i:] + v[:i]
        k, s = canon((w[0] | w[1],) + w[2:])
        a[k] += s * ext(w[0], w[1])
    return {w: f for w, f in a.items() if f}


@cache
def cmat(s):
    b = sorted(set(canon(w)[0] for w in pol(s) if canon(w)[1]))
    m = [cjoin(w) for w in b]
    idx = sorted({k for r in m for k in r})
    M = fmpq_mat([[v.get(k, 0) for v in m] for k in idx])
    p, r = M.rref()
    i = [next(j for j in range(len(b)) if p[a, j]) for a in range(r)]
    q, h = M.transpose().rref()
    j = [next(k for k in range(len(idx)) if q[a, k]) for a in range(h)]
    if not r:
        return idx, M, [], [], None
    L = fmpq_mat([[M[k, step] for step in i] for k in j]).inv()
    return idx, M, [b[t] for t in i], j, L


def solve(A):
    s = tuple(sorted(lists(next(iter(A)))))
    idx, M, b, j, L = cmat(s)
    if set(A) - set(idx):
        return None
    p = ints([A.get(k, 0) for k in idx])
    if not p or not any(p):
        return {}
    q = next(A[w] / p[i] for i, w in enumerate(idx) if p[i])
    x = L * fmpq_mat([[p[i]] for i in j])
    g = {w: F(int(c.p), int(c.q)) * q for w, c in zip(b, x.entries()) if c}
    z = combine([cjoin(w) for w in g], g.values())
    return g if z == A else None


def check_circles(c):
    by = defaultdict(Counter)
    for (S, w), v in c.items():
        r, f = canon(w)
        by[S][r] += v * f
    total = 0
    for terms in by.values():
        u = {w: v for w, v in terms.items() if v}
        if u:
            primitive = solve(u)
            assert primitive is not None
            assert all(len(w) % 2 for w in primitive)
            total += 1
    print("circle primitives", total)
