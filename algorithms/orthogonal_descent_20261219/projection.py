"""Exact angular evaluation. No large power of an auxiliary determinant is expanded."""

from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import factorial, prod
import sympy as sp


@cache
def weights(s):
    # A polynomial of degree 3s/2 in the eigenvalues. On each monomial
    # mean compute the left eigenfunctional with value one on det^(s/2).
    h = s // 2
    assert s == 2 * h
    n = 3 * h
    shapes = [
        (i, j, n - i - j)
        for i in range(n, -1, -1)
        for j in range(min(i, n - i), -1, -1)
        if j >= n - i - j >= 0
    ]
    lam = 3 * h * h
    values = {(h, h, h): F(1)}
    for t in reversed(shapes[:-1]):
        v = sum(t[i] * (t[i] + 1 - i) for i in range(3))
        w = F(0)
        for i in range(3):
            for j in range(i + 1, 3):
                k = t[i] - t[j]
                for a in range(1, k):
                    u = list(t)
                    u[i] -= a
                    u[j] += a
                    w += F(k, 2) * values[tuple(sorted(u, reverse=True))]
        values[t] = w / (lam - v)
    mat = []
    pts = []
    for pt in shapes:
        row = [
            sp.Rational(
                sum(prod(x**k for x, k in zip(p, t)) for p in permutations(pt)), 6
            )
            for t in shapes
        ]
        mat.append(row)
        pts.append(pt)
    return list(
        zip(
            pts, map(F, sp.Matrix(mat).T.inv() * sp.Matrix([values[t] for t in shapes]))
        )
    )


def double_factorial(n):
    return prod(range(n, 0, -2))


@cache
def gram(b, d):
    ans = []
    for k in range(d + 1):
        q = 0
        partial = [0, 0, 0]
        for i in range(k + 1):
            for j in range(k - i + 1):
                t = (i, j, k - i - j)
                c = F(factorial(k), prod(factorial(m) for m in t))
                x = c * prod(double_factorial(2 * m - 1) * v**m for m, v in zip(t, b))
                q += x
                if k:
                    for u in range(3):
                        partial[u] += F(x * t[u], k)
        ans.append((q, tuple(partial)))
    return ans


class Series:
    """Small exact power series at scalar-pair degree d."""

    def __init__(self, d):
        self.d = d

    def make(self, x):
        if type(x) in (tuple, list):
            return list(x)
        return [x] + [0] * self.d

    def mul(self, *terms):
        r = self.make(1)
        for t in terms:
            v = self.make(t)
            r = [sum(r[j] * v[i - j] for j in range(i + 1)) for i in range(self.d + 1)]
        return r

    def add(self, *terms):
        return list(map(sum, zip(*(self.make(t) for t in terms))))

    def exp(self, a):
        r = [1]
        for i in range(1, self.d + 1):
            r.append(F(sum(j * a[j] * r[i - j] for j in range(1, i + 1)), i))
        return r

    def inv(self, a):
        assert a[0] == 1
        r = [1]
        for i in range(1, self.d + 1):
            r.append(-sum(a[j] * r[i - j] for j in range(1, i + 1)))
        return r


def symbols(s, pt, scalar, mixed):
    d = 3 * s // 2
    R = Series(d)
    g = R.make(1)
    A = R.make(0)
    J = [R.make(0) for _ in pt]
    C = [R.make(1) for _ in pt]
    G = [R.make(0) for _ in pt]
    Y = [R.make(0) for _ in pt]
    for k, (v, t) in enumerate(gram(pt, d)):
        if k == 0:
            continue
        u = scalar[k - 1]
        y = mixed[k - 1]
        g[k] = v * y
        A[k] = F(-v * u, 2 * k)
        for i in range(3):
            J[i][k] = -t[i] * y
            C[i][k] = (v + 2 * k * t[i]) * y
            if k == 1:
                G[i][1] = pt[i] * u
                Y[i][1] = pt[i] * y
    return R, g, A, J, C, G, Y


def nine(s, pt, scalar, mixed):
    R, g, A, J, C, G, Y = symbols(s, pt, scalar, mixed)
    mul, add = R.mul, R.add
    t = mul(F(-1, 3), add(*J))
    V = [add(j, t) for j in J]
    U = [R.inv(x) for x in C]
    B = [add(x, mul(-2, u)) for x, u in zip(G, U)]
    W = mul(R.exp(A), *C)
    return [
        mul(W, *([g] * (7 - s - b)), value)[-1]
        for b, value in [
            (0, 1),
            (1, 1),
            (2, 1),
            (2, add(*(mul(x, x) for x in V))),
            (0, add(*B)),
            (1, add(*Y)),
            (1, add(*B)),
            (1, add(*U)),
            (1, add(*(mul(x, y) for x, y in zip(V, B)))),
        ]
    ]


def projection(s, values, scalar, mixed):
    parts = [[w * v for v in values(s, pt, scalar, mixed)] for pt, w in weights(s)]
    return list(map(sum, zip(*parts)))
