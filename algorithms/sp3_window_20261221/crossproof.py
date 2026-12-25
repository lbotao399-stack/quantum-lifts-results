"""Check the connecting morphism on every endpoint representation up to 26 indices."""

from itertools import product, permutations
from functools import cache
from math import comb
from collections import Counter
import random
from flint import nmod_mat


@cache
def parts(n, b=60):
    if not n:
        return ((),)
    return tuple((a,) + q for a in range(1, min(n, b) + 1) for q in parts(n - a, a))


@cache
def mult(t, a, p):
    if a > t[0] or p >= len(t):
        return 0
    # h_a e_p minus the adjacent hook
    z = 0
    for xx in product([0, 1] if p else [0], repeat=len(t)):
        if sum(xx) != p:
            continue
        v = tuple(i - j for i, j in zip(t, xx)) + (0,)
        if any(x < y for x, y in zip(v, v[1:])):
            continue
        for u in product(
            *(range(x // 2, (y + 1) // 2 - 1, -1) for x, y in zip(v, v[1:]))
        ):
            if 2 * sum(u) == sum(t) - p - a:
                z += 1
    return z - (mult(t, a + 1, p - 1) if p else 0)


def targets(n, z):
    for i in range(z - 2 * n):
        for b in range(i // 2 + 1):
            for a in range(i - 2 * b + 1):
                for t in parts(i - 2 * b - a):
                    yield (2 * n + 1 + 2 * (a + b), 2 * n + 1 + 2 * b) + tuple(
                        2 * j for j in t
                    )


@cache
def build(u, x, v):
    if not u:
        return {()} if not x + v else set()
    if x > len(u):
        return set()
    a = u[0]
    out = set()
    # Each column is paired with at most one other column by symmetric entries.
    for b in {0, *u[1:]}:
        rem = list(u[1:])
        if b:
            rem.remove(b)
        for i, j, k, l in product(range(2), repeat=4):
            h = a - i - j
            if h < 0 or h != b - k - l or (not h and b) or i + k > x or j + l > v:
                continue
            left = (a, i, j)
            right = (b, k, l)
            if a == b and left < right:
                continue
            for q in build(tuple(rem), x - i - k, v - j - l):
                out.add(tuple(sorted(q + (left + right,))))
    return out


def columns(t, n):
    v = tuple(sum(x > i for x in t) for i in range(t[0]))
    return sorted(build(v, 2 * n + 1, 1))


def det(f, e, x, v, p):
    a, i, j, b, k, l = f
    left = [x] * i + [v] * j
    right = [x] * k + [v] * l
    z = [e[u][:b] + [r[u] for r in left] for u in range(a)]
    z += [r[:b] + [0] * len(left) for r in right]
    return int(nmod_mat(z, p).det())


def plus(x, y, s=1):
    return [a + b * s for a, b in zip(x, y)]


def change(e, x, u):
    return [
        [a + x[i] * u[j] + x[j] * u[i] for j, a in enumerate(v)]
        for i, v in enumerate(e)
    ]


def quad(e, x):
    return [[a + x[i] * x[j] for j, a in enumerate(v)] for i, v in enumerate(e)]


def test(t, n, rand, p):
    r = len(t)

    def vec():
        return [rand.randrange(p) for i in range(r)]

    B = [vec() for i in range(r)]
    E = [[B[i][j] + B[j][i] for j in range(r)] for i in range(r)]
    X = vec()
    V = [vec() for i in range(3)]
    # Mixed first derivative in the symmetric matrix and in x.  Each
    # determinant factor has separate degrees at most two along these lines.
    half = pow(2, -1, p)

    @cache
    def jet(f, i, j, k):
        def h(u, v):
            return det(
                f, change(E, X, [u * q for q in V[i]]), plus(X, V[j], v), V[k], p
            )

        return (
            h(0, 0),
            (h(1, 0) - h(-1, 0)) * half % p,
            (h(0, 1) - h(0, -1)) * half % p,
            (h(1, 1) + h(-1, -1) - h(1, -1) - h(-1, 1)) * half**2 % p,
        )

    def dual(v):
        value = 0
        for i, j, k in permutations(range(3)):
            a, b, c, d = 1, 0, 0, 0
            for f in v:
                g, h, l, m = jet(f, i, j, k)
                a, b, c, d = (
                    a * g % p,
                    (b * g + a * h) % p,
                    (c * g + a * l) % p,
                    (d * g + c * h + b * l + a * m) % p,
                )
            value += d * (1 if (j - i) % 3 == 1 else -1)
        return value % p

    # Evaluate x=X+sV[0], y=V[0]+tX.  Project to determinant weight.
    @cache
    def term(f):
        a, i, j, b, k, l = f
        h = i + k
        z = j + l
        v = Counter()

        def val(s, t, u):
            x = plus(X, V[0], s)
            y = plus(V[0], X, t)
            return det(f, quad(E, y) if u else E, x, y, p)

        # t appears once if the odd end is present. In this case
        # there can be no added yy on the same pair of columns.
        for u in range(2 - z):
            r = z + 2 * u
            for s in range(-1 if h == 2 else 0, h + 1 if h < 2 else 2):
                for t0 in range(-1 if r == 2 else 0, r + 1 if r < 2 else 2):
                    w = val(s, t0, u) - (val(s, t0, 0) if u else 0)

                    def weights(h, s):
                        if not h:
                            return [(0, 1)]
                        if h == 1:
                            return [(1, 1)] if s else [(0, 1), (1, -1)]
                        return [(1, half * s), (2, half)] if s else [(0, 1), (2, -1)]

                    for (ii, ww), (jj, qq) in product(weights(h, s), weights(r, t0)):
                        v[ii, jj, u] += ww * qq * w
        return {k: x % p for k, x in v.items() if x % p}

    def image(v):
        a = {(0, 0, 0): 1}
        for f in v:
            b = Counter()
            for (i, j, k), w in a.items():
                for (l, m, u), s in term(f).items():
                    if k + u <= n:
                        b[i + l, j + m, k + u] += w * s
            a = {k: w % p for k, w in b.items() if w % p}
        return (
            sum(
                w * (-1) ** i * pow(comb(2 * n + 1, i), -1, p)
                for (i, j, k), w in a.items()
                if i == j and k == n
            )
            % p
        )

    return dual, image


def verify(n, z, p):
    rand = random.Random(370 + p)
    ranks = Counter()
    for t in targets(n, z):
        w = columns(t, n)
        assert w, t
        need = mult(t, 2 * n + 2, 2)
        assert not mult(t, 2 * n + 3, 3)
        vals = []
        for k in range(need + 4):
            a, b = test(t, n, rand, p)
            if need:
                vals.append([a(q) for q in w])
            rk = int(nmod_mat(vals, p).rank()) if vals else 0
            assert rk <= need, (t, rk, need)
            if rk == need:
                if nmod_mat(vals + [[b(q) for q in w]], p).rank() == need + 1:
                    break
        else:
            raise ArithmeticError((t, len(w), rk, need))
        ranks[need] += 1
    print(
        "endpoint",
        p,
        n,
        z,
        "targets",
        sum(ranks.values()),
        "full minors by preceding rank",
        sorted(ranks.items()),
    )


if __name__ == "__main__":
    for p in (251, 239):
        verify(4, 13, p)
