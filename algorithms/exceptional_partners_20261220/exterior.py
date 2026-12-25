"""Independent mixed brackets from literal exterior tensors over Q."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, factorial, prod
import json
from flint import fmpq_mat


def plus(u, v, k=1):
    return tuple(x + k * y for x, y in zip(u, v))


def minus(u):
    return tuple(-x for x in u)


def axis(n, i):
    return tuple(int(k == i) for k in range(n))


def matrices(name):
    # Simple roots as rows of coroot evaluations. Use positive strings.
    A = {
        "G2": ((2, -1), (-3, 2)),
        "F4": ((2, -1, 0, 0), (-1, 2, -2, 0), (0, -1, 2, -1), (0, 0, -1, 2)),
    }[name]
    r = len(A)
    zero = (0,) * r
    coord = {b: axis(r, i) for i, b in enumerate(A)}
    stack = list(A)
    while stack:
        w = stack.pop()
        for i, b in enumerate(A):
            v = plus(w, b, -w[i])
            if v not in coord:
                coord[v] = plus(coord[w], axis(r, i), -w[i])
                stack.append(v)
    roots = sorted(coord, key=lambda w: (-sum(coord[w]), w))
    weights = roots + [zero] * r
    ids = {v: i for i, v in enumerate(roots)}
    n = len(weights)

    @cache
    def action(i, d):
        D = fmpq_mat(n, n)
        b = tuple(d * x for x in A[i])
        for j, w in enumerate(weights):
            if w == zero:
                D[ids[b], j] = abs(A[i][j - len(roots)])
            elif w == minus(b):
                D[len(roots) + i, j] = 1
            elif plus(w, b) in ids:
                k = 1
                while plus(w, b, -k) in ids:
                    k += 1
                D[ids[plus(w, b)], j] = k
        return D

    for i, b in enumerate(A):
        H = fmpq_mat(n, n)
        for j, w in enumerate(weights):
            H[j, j] = w[i]
        for j in range(r):
            e, f = action(i, 1), action(j, -1)
            assert e * f - f * e == int(i == j) * H
            for d in (-1, 1):
                x, y = action(i, d), action(j, d)
                assert H * y - y * H == d * A[j][i] * y
                if i != j:
                    for _ in range(1 - A[j][i]):
                        y = x * y - y * x
                    assert y == 0 * H
    return A, coord, weights, action


def columns(V):
    if not V.ncols():
        return []
    U, d = V.rref()
    return [next(j for j in range(U.ncols()) if U[i, j]) for i in range(d)]


def restrict(T, cols):
    return fmpq_mat(
        T.nrows(), len(cols), [T[i, j] for i in range(T.nrows()) for j in cols]
    )


def verify(name, p):
    A, coord, W, action = matrices(name)
    r = len(A)
    z = (0,) * r
    N = len(W)
    root = {w: i for i, w in enumerate(W) if w != z}
    positive = {x for x in root if min(coord[x]) >= 0}
    rho = (1,) * r
    G = fmpq_mat([list(w) for w in W])
    B = (G.transpose() * G).inv()

    def dot(w, v):
        return Fraction(
            str((fmpq_mat([list(w)]) * B * fmpq_mat([list(v)]).transpose())[0, 0])
        )

    def dimension(w):
        return prod(dot(plus(w, rho), u) / dot(rho, u) for u in positive)

    def weight(t):
        return tuple(map(sum, zip(*(W[k] for k in t))))

    # Character of each exterior power by adding the 52 (14) weights.
    dims = [Counter({z: 1})] + [Counter() for _ in range(p)]
    for w in W:
        for k in range(p, 0, -1):
            for v, m in dims[k - 1].items():
                dims[k][plus(w, v)] += m

    def maxima(k):
        assert sum(dims[k].values()) == comb(N, k)
        top = {w for w in dims[k] if min(w) >= 0 and dot(w, plus(w, rho, 2)) == k}
        assert all(dot(w, plus(w, rho, 2)) <= k for w in dims[k] if min(w) >= 0)
        candidates = [
            w for w in positive if sum(plus(w, v) in root for v in positive) < k
        ]
        result = {}
        for t in combinations(candidates, k):
            key = tuple(sorted(root[w] for w in t))
            h = weight(key)
            if h in top:
                assert dims[k][h] == 1 and h not in result
                assert not any(plus(h, v) in dims[k] for v in A)
                assert not any(plus(u, v) in root for u, v in combinations(t, 2))
                result[h] = key
        assert result.keys() == top
        return result

    [(parent, u)] = maxima(p - 1).items()
    highest = maxima(p)
    # Weyl-fold actual exterior monomials. Only root lines occur in
    # these initial tests, so all changes of scale and sign cancel.
    probes = {}
    for v, i in root.items():
        if i in u:
            continue
        seq = [W[j] for j in u + (i,)]
        w = weight(u + (i,))
        while min(w) < 0:
            j = w.index(min(w))
            seq = [plus(x, A[j], -x[j]) for x in seq]
            w = plus(w, A[j], -w[j])
        t = tuple(sorted(root[x] for x in seq))
        assert weight(t) == w
        probes[v] = (w, t)
    # Only weights above some probe are needed.
    need = {w for w, t in probes.values()}
    stack = list(need)
    while stack:
        w = stack.pop()
        for b in A:
            x = plus(w, b)
            if x in dims[p] and x not in need:
                need.add(x)
                stack.append(x)

    @cache
    def operators(i, dual):
        M = action(i, 1).transpose() if dual else action(i, -1)
        return [[(k, int(M[k, j])) for k in range(N) if M[k, j]] for j in range(N)]

    def lower(i, dual, keys):
        out = []
        for t in keys:
            terms = []
            for pos, j in enumerate(t):
                other = t[:pos] + t[pos + 1 :]
                for k, c in operators(i, dual)[j]:
                    if k in other:
                        continue
                    idx = sum(h < k for h in other)
                    key = other[:idx] + (k,) + other[idx:]
                    terms.append((key, c * (-1) ** (abs(idx - pos))))
            out.append(terms)
        return out

    def component(h, t):
        spaces = {h: ([t], fmpq_mat([[1]]), fmpq_mat([[1]]))}
        trace = [Fraction()] * r
        projections = {}
        for w in sorted(
            need, key=lambda x: -sum((fmpq_mat([list(x)]) * invA).entries())
        ):
            if w != h:
                blocks = []
                for i, b in enumerate(A):
                    up = plus(w, b)
                    if up not in spaces:
                        continue
                    ids, V, D = spaces[up]
                    blocks.append((lower(i, False, ids), lower(i, True, ids), V, D))
                if not blocks:
                    continue
                keys = sorted(
                    {
                        key
                        for block in blocks
                        for terms in block[:2]
                        for row in terms
                        for key, c in row
                    }
                )
                if not keys:
                    continue
                table = {k: l for l, k in enumerate(keys)}

                def reduced(dual):
                    m = len(keys)
                    n = sum(x[2].ncols() for x in blocks)
                    X = fmpq_mat(m, n)
                    col = 0
                    for block in blocks:
                        Y = block[2 + dual]
                        for j, terms in enumerate(block[dual]):
                            for key, c in terms:
                                k = table[key]
                                for q in range(Y.ncols()):
                                    if Y[j, q]:
                                        X[k, q + col] += c * Y[j, q]
                        col += Y.ncols()
                    return restrict(X, columns(X))

                V, D = reduced(0), reduced(1)
                assert V.ncols() == D.ncols() <= dims[p][w]
                if V.ncols():
                    spaces[w] = (keys, V, D)
        for v, (w, probe) in probes.items():
            if w not in spaces:
                continue
            ids, V, D = spaces[w]
            if probe not in ids:
                continue
            k = ids.index(probe)
            a = fmpq_mat([[V[k, j] for j in range(V.ncols())]])
            b = fmpq_mat([[D[k, j] for j in range(D.ncols())]])
            q = Fraction(str((a * (D.transpose() * V).solve(b.transpose()))[0, 0]))
            assert 0 <= q <= 1
            if q:
                projections[v] = q
            trace = [x + c * q / p for x, c in zip(trace, v)]
        return trace, len(spaces), len(projections)

    invA = fmpq_mat([list(x) for x in A]).inv()
    tests = [component(h, highest[h]) for h in sorted(highest)]
    a = [dimension(w) for w in sorted(highest)]
    if len(tests) == 1:
        assert not any(tests[0][0])
        vec = [Fraction(1)]
    else:
        x, y = (v for v, j, k in tests)
        i = next(j for j, c in enumerate(x) if c)
        vec = [-y[i], x[i]]
        assert all(u * vec[0] + v * vec[1] == 0 for u, v in zip(x, y))
    n = sum(t * c for t, c in zip(a, vec))
    d = sum(t * c * c for t, c in zip(a, vec))
    return dict(
        group=name,
        p=p,
        cross=[list(map(str, row)) for row in zip(*(t[0] for t in tests))],
        weights=len(need),
        wedge_dimensions=sum(dims[p][w] for w in need),
        spaces=[v[1:] for v in tests],
        coefficients=[str(x * n / d) for x in vec],
        harmonic=str(factorial(p) ** 2 * n * n / d),
    )


if __name__ == "__main__":
    for name, p in (("G2", 3), ("F4", 5)):
        print(json.dumps(verify(name, p)), flush=True)
