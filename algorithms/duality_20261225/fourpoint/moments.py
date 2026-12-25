"""All degree-one and degree-two terms as rational functions of the slope."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import factorial, gcd
from flint import fmpq_poly as Poly, fmpq as R
from arrangement import RAD, data, dot, graphs, orbits, pointed, num, show, cost
from chambers import clear, oriented, orbit, jk, resolved
from principal import match


def recentered(x):
    if abs(x) >= RAD**3:
        return num(x) + 4 * RAD**3
    return num(x)


def canonical(x):
    return tuple(
        sorted(
            (v if recentered(v) >= 0 else -v for v in x),
            key=lambda x: (recentered(x), x),
        )
    )


def sparse_q(a):
    return tuple(sorted((v, c) for v, c in a.items() if c))


def term(P, v, count):
    if not v[1]:
        return P
    t = Counter(dict(P))
    t[v] += count
    return sparse_q(t)


def linear(v):
    a, b = v
    g = gcd(a, b)
    if b < 0 or (not b and a < 0):
        g = -g
    return (a // g, b // g), Q(g, 4)


def mono(x):
    a = show(x) + (0, 0, 0)
    return a[1], a[2]


def prepare(g, o, mv, x):
    A = data(g, mv, o)
    for j, u in enumerate(orbits(len(x))):
        a, b = A[j >= len(x)]
        h = dot(u, x)
        for p, ex in [(a, -1), (b, 1)]:
            for c in p:
                for q in (h - c, h + c):
                    if q and not recentered(q):
                        yield u, *linear(mono(q)), ex


def series(g, o, mv, x, X, E, d, p, n, f):
    """Polynomial numerators times products of linear factors with signed powers."""
    k = len(x)
    c = Q(orbit(X) * 2 * (-1) ** (k + o), factorial(k) * 2**o)
    D = Counter({(1, 1): k + o - 1, (-1, 1): k + o - 1})
    c *= (-1) ** (k + o - 1)
    L = []
    power = 2 * (k + o - 1) - d
    for u, t, b, ex in prepare(g, o, mv, x):
        if t[1]:
            D[t] += ex
        c *= b**ex
        power += ex
        if d:
            L.append((u, t, ex, b))
    assert power == E - 2
    H = sparse_q(D)
    w = Counter()
    m = defaultdict(Counter)
    if not d:
        if pointed(p):
            v = f * jk(p, n)
        else:
            v = resolved(g, o, mv, x)
            assert v == resolved(g, o, mv, x, 0)
        if v:
            w[H] += c * v
    else:
        assert d <= 2 and pointed(p)
        y = orbits(k)[:k]
        if d == 1:
            G = tuple(c * f * jk(p, n + (u,)) for u in y)
            for i, a in enumerate(G):
                if a:
                    m[i][H] += a
            for u, t, ex, b in L:
                a = dot(G, u)
                if a:
                    w[term(H, t, -1)] += a * ex / b
        else:
            # Degree two in the local variables. Only inverse factors
            # can use the same factor twice in their Taylor series.
            Z = tuple(tuple(c * f * jk(p, n + (u, v)) for u in y) for v in y)
            for j, (u, t, ex, b) in enumerate(L):
                r = tuple(dot(a, u) * ex / b for a in Z)
                J = term(H, t, -1)
                for i, a in enumerate(r):
                    if a:
                        m[i][J] += a
                if ex == -1:
                    w[term(J, t, -1)] += dot(r, u) * ex / b
                for v, s, ey, q in L[:j]:
                    a = dot(v, r)
                    if a:
                        w[term(J, s, -1)] += a * ey / q
    yield 0, w
    if E == 2:
        return
    for i, t in enumerate(x):
        if not mv and not num(t):
            continue
        if any(mono(t)):
            a, b = linear(mono(t))
            for h, q in w.items():
                if q:
                    m[i][term(h, a, 1)] += q * b
        yield i + 1, m[i]


def combine(C):
    """Clear an exact common denominator. The remainder must vanish identically."""
    A = [(dict(t), v) for t, v in C.items() if v]
    if not A:
        return Q(), 0, 0
    base = Counter()
    for t, v in A:
        for u, n in t.items():
            base[u] = min(base[u], n)
    den = Poly([1])
    for u, n in base.items():
        if n:
            den *= Poly(list(u)) ** (-n)
    acc = Poly()
    for t, v in A:
        w = Poly([R(v.numerator, v.denominator)])
        for u in t.keys() | base.keys():
            n = t.get(u, 0) - base[u]
            if n:
                w *= Poly(list(u)) ** n
        acc += w
    q, r = divmod(acc, den)
    assert not r and q.degree() <= 0, (r, den, q)
    return Q(int(q[0].p), int(q[0].q)), den.degree(), len(A)


def allterms(g, o, mv, k):
    table = defaultdict(lambda: defaultdict(Counter))
    count = Counter()
    test = Counter()
    for X in graphs(g, mv, o, k):
        E = cost(g, o, mv, X)
        assert E > 0
        if E > 2:
            continue
        x = canonical(X)
        p, n, f = oriented(g, o, mv, x)
        d = len(p) - len(n) - k
        if d < 0:
            continue
        assert E >= 1
        count[E, d, int(not pointed(p))] += 1
        tag = tuple(num(v) // 2 for v in x)
        for i, L in series(g, o, mv, x, X, E, d, p, n, f):
            if i:
                i = 1 + tag.index(tag[i - 1])
            table[tag][i].update(L)
        test[tag] = E
    ans = {}
    ma = 0
    terms = 0
    for t, h in sorted(table.items()):
        vals = []
        for i in range(len(t) + 1 if test[t] == 1 else 1):
            try:
                w, c, n = combine(h[i])
            except AssertionError:
                print("failed", t, i, flush=True)
                raise
            ma = max(ma, c)
            terms += n
            vals.append(w)
        if test[t] == 1:
            assert not vals[0]
        if any(vals):
            ans[t] = tuple(vals)
    print(
        k,
        g,
        o,
        mv,
        "vertices",
        len(graphs(g, mv, o, k)),
        "types",
        sorted(count.items()),
        "profiles",
        len(table),
        "terms",
        terms,
        "degree",
        ma,
        flush=True,
    )
    for t, x in ans.items():
        print(t, ",".join(map(str, x)), flush=True)
    graphs.cache_clear()
    clear()
    return ans


def run():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for k in range(1, 7):
        M = allterms("B", 0, 1, k)
        for g, o in [("B", 0), ("C", 0), ("D", 0), ("C", 1)]:
            F = allterms(g, o, 0, k)
            match(g, o, k, ({} if o else dict(M), F))


if __name__ == "__main__":
    run()
