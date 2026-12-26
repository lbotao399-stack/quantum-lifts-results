"""Exact truncated electric expansions on the two special mass loci."""

from collections import Counter
from functools import cache
from itertools import product
from flint import nmod
from circle import charged, multiply
from marginal import dot, system


def add(a, b, m=1):
    return tuple(x + m * y for x, y in zip(a, b, strict=True))


class Weyl:
    def __init__(self, g, r, cap):
        self.g, self.r, self.cap = g, r, cap
        self.zero = (0,) * r
        self.form, groups = system(g, r)
        self.N = max(groups) // 2
        self.roots = {a: 2 * self.N // ell for ell, seq in groups.items() for a in seq}
        self.rho2 = tuple(map(sum, zip(*self.roots, strict=True)))
        self.rays = {
            add(self.zero, a, m): (a, m)
            for a in self.roots
            for m in range(1, max(cap) + 1)
            if min(add(cap, a, -m)) >= 0
        }
        D = {self.zero: 1}
        for a in self.roots:
            if min(add(cap, a, -1)) >= 0:
                D = multiply(D, {self.zero: 1, a: -1}, cap)
                D = {v: s for v, s in D.items() if s}
        self.D = D
        assert set(D.values()) <= {-1, 1}
        for v in D:
            assert self.pair(v, add(v, self.rho2, -1)) == 0

    def pair(self, a, b):
        return dot(a, [dot(u, b) for u in self.form])

    def coroot(self, v, a):
        c, rem = divmod(self.pair(add(self.rho2, v, -2), a), self.pair(a, a))
        assert not rem and c
        return c

    def index(self, v, plus):
        return self.pair(v, v if plus else add(v, self.rho2, -1))

    def terms(self, plus):
        # Keys are the two signed rotation multipliers and the nome multiplier.
        # A zero in exactly one slot designates a logarithmic theta derivative.
        out = {v: Counter() for v in product(*(range(x + 1) for x in self.cap))}
        if plus:
            for v, (a, m) in self.rays.items():
                out[v][m, m, self.roots[a]] += 1
        else:
            for u, s in self.D.items():
                for v, (a, m) in self.rays.items():
                    w = add(u, v)
                    if w not in out:
                        continue
                    n = self.roots[a]
                    c = self.coroot(u, a)
                    if m == c:
                        assert self.D[w] == -s and self.coroot(w, a) == -m
                        out[w][m, 0, n] -= s
                        out[w][0, m, n] += s
                    else:
                        assert w not in self.D
                        out[w][m - c, m, n] += s
        for v, terms in out.items():
            for i, j, n in terms:
                assert self.index(v, plus) * n == 2 * self.N * i * j
            if not plus and v in self.D:
                assert sum(
                    self.D[v] * s * i * (self.N // n) for (i, j, n), s in terms.items()
                ) * 2 == self.pair(self.rho2, v)
        return {v: {z: s for z, s in terms.items() if s} for v, terms in out.items()}


def series(a, b, top):
    # Evaluate the Jacobi expressions by multiplying the defining theta series.
    def mul(f, g):
        return tuple(sum(f[i] * g[j - i] for i in range(j + 1)) for j in range(top + 1))

    def inv(f):
        g = [1 / f[0]]
        for j in range(1, top + 1):
            g.append(-sum(f[j - i] * g[i] for i in range(j)) / f[0])
        return tuple(g)

    @cache
    def theta(i, j, n):
        x = a**i * b**j
        assert x != 1 and x != -1
        f = [x - 1 / x] + [0] * top
        h = [(x + 1 / x) / 2] + [0] * top
        for m in range(n, top + 1, n):
            for k in range(top, m - 1, -1):
                h[k] -= (x**2 + x**-2) * h[k - m] + (x**2 - x**-2) * f[k - m]
                f[k] -= (x**2 + x**-2) * f[k - m]
                if k >= 2 * m:
                    h[k] += h[k - 2 * m]
                    f[k] += f[k - 2 * m]
            for _ in range(2):
                for k in range(m, top + 1):
                    h[k] += h[k - m]
                    f[k] += f[k - m]
        return tuple(f), tuple(h)

    @cache
    def jacobi(i, j, n):
        f, h = theta(i, j, n)
        if not i or not j:
            return mul(h, inv(f))
        return mul(f, inv(mul(theta(i, 0, n)[0], theta(0, j, n)[0])))

    return jacobi


def compare(g, r, cap, top, p, x, y):
    W = Weyl(g, r, cap)
    a, b = nmod(x, p), nmod(y, p)
    jacobi = series(a, b, top)
    for plus in (True, False):
        terms = W.terms(plus)
        support = sum(map(bool, terms.values()))
        print(
            g + str(r),
            cap,
            "field",
            p,
            "mass",
            "+" if plus else "-",
            "through",
            top,
            "support",
            support,
            "of",
            len(terms),
        )
        for k in range(0, top + 1):
            if k == 0:
                log = Counter()
                for v, (_, m) in W.rays.items():
                    log[v] = (
                        jacobi(0, m, 1)[0] + (1 if plus else -1) * jacobi(m, 0, 1)[0]
                    )
            elif plus:
                log = Counter()
                for v, (root, m) in W.rays.items():
                    n = W.roots[root]
                    for u in range(1, k // n + 1):
                        w, rem = divmod(k, n * u)
                        if not rem:
                            t = (a**u * b**w) ** (2 * m)
                            log[v] += 1 / t - t
            else:
                log = charged(g, r, cap, k, a, b)
            full = log if plus else multiply(W.D, log, cap)
            for v, z in terms.items():
                target = sum(s * jacobi(*ij)[k] for ij, s in z.items())
                assert full[v] == target, (g, r, k, plus, v, full[v], target)


def fold(g, r):
    if g == "B":
        h, s = "A", 2 * r - 1
        cells = [(i, s - 1 - i) for i in range(r - 1)] + [(r - 1,)]
    elif g == "C":
        h, s = "D", r + 1
        cells = [(i,) for i in range(r - 1)] + [(r - 1, r)]
    elif g == "F":
        h, s = "E", 6
        cells = [(0, 4), (1, 3), (2,), (5,)]
    else:
        assert g == "G"
        h, s = "D", 4
        cells = [(1,), (0, 2, 3)]
    W = Weyl(g, r, (0,) * r)
    U = Weyl(h, s, (0,) * s)
    idx = [next(i for i, c in enumerate(cells) if j in c) for j in range(s)]
    perm = [
        next(c[(c.index(j) + 1) % len(c)] for c in cells if j in c) for j in range(s)
    ]

    def embed(v):
        return tuple(v[i] for i in idx)

    assert embed(W.rho2) == U.rho2
    for a in W.roots:
        for b in W.roots:
            assert W.pair(a, b) == U.pair(embed(a), embed(b))
    todo = set(U.roots)
    seen = {}
    while todo:
        a = min(todo)
        z = tuple(a[i] for i in perm)
        orbit = [a]
        while z != a:
            assert z in todo and z not in orbit
            orbit.append(z)
            z = tuple(z[i] for i in perm)
        todo.difference_update(orbit)
        for u in orbit:
            for v in orbit:
                assert u == v or U.pair(u, v) == 0
        key = tuple(map(sum, zip(*orbit, strict=True)))
        assert key not in seen
        seen[key] = len(orbit)
    assert seen == {embed(a): W.N // n for a, n in W.roots.items()}
    print(
        h + str(s),
        "to",
        g + str(r),
        "positive",
        len(U.roots),
        "fixed",
        sum(v == 1 for v in seen.values()),
        "orbits",
        len(seen),
    )


def tables():
    for g, r, v in [
        ("G", 2, (0, 1)),
        ("G", 2, (1, 0)),
        ("G", 2, (1, 1)),
        ("B", 3, (1, 1, 1)),
        ("C", 3, (1, 1, 1)),
        ("F", 4, (1, 1, 1, 1)),
    ]:
        W = Weyl(g, r, v)
        left, right = (W.terms(b)[v] for b in (True, False))
        n = W.roots[v]
        assert left == {(1, 1, n): 1}
        if sum(v) == 1:
            assert right == {(1, 0, n): -1, (0, 1, n): 1}
        elif sum(v) == 2:
            assert right == {(-1, 1, 1): -1}
        else:
            assert not right
        print(g + str(r), v, "plus", left, "minus", right)


def squarefree(g, r):
    W = Weyl(g, r, (1,) * r)
    left, right = W.terms(True), W.terms(False)
    nonempty = 0
    totals = Counter()
    for v in left:
        nodes = {i for i, h in enumerate(v) if h}
        edges = [(i, j) for i in nodes for j in nodes if i < j and W.form[i][j]]
        k = len(nodes)
        if not k:
            continue
        sign = (-1) ** k
        if len(edges) == k - 1:
            n = max(2 * W.N // W.form[i][i] for i in nodes)
            assert left[v] == {(1, 1, n): 1}
            totals["tree"] += 1
        else:
            assert not left[v]
        if not edges:
            result = Counter()
            for i in nodes:
                n = 2 * W.N // W.form[i][i]
                result[(1, 0, n)] += sign
                result[(0, 1, n)] -= sign
            assert right[v] == result
            totals["isolated"] += 1
        elif len(edges) == 1:
            i, j = edges[0]
            n = min(2 * W.N // W.form[u][u] for u in (i, j))
            assert right[v] == {(-1, 1, n): -sign}, (g, r, v, right[v])
            totals["pair"] += 1
        else:
            assert not right[v], (g, r, v, right[v])
            totals["zero"] += 1
        nonempty += 1
    print(
        g + str(r),
        "subsets",
        nonempty,
        "connected",
        totals["tree"],
        "isolated",
        totals["isolated"],
        "one edge",
        totals["pair"],
        "vanish",
        totals["zero"],
    )


def check():
    tables()
    for g, r in [
        ("A", 6),
        ("B", 6),
        ("C", 6),
        ("D", 6),
        ("G", 2),
        ("F", 4),
        ("E", 6),
        ("E", 7),
        ("E", 8),
    ]:
        squarefree(g, r)
    for g, r in [("B", 3), ("B", 5), ("C", 3), ("C", 5), ("G", 2), ("F", 4)]:
        fold(g, r)
    for p, x, y in [(1000000007, 3, 7), (1000000009, 5, 11)]:
        for g, r, m, k in [
            ("A", 3, 3, 6),
            ("B", 3, 3, 6),
            ("C", 3, 3, 6),
            ("D", 4, 2, 4),
            ("G", 2, 6, 12),
            ("F", 4, 2, 6),
            ("E", 6, 1, 3),
            ("E", 7, 1, 2),
            ("E", 8, 1, 2),
        ]:
            compare(g, r, (m,) * r, k, p, x, y)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
