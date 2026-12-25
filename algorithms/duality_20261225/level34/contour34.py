"""Can the inserted horizontal three-strip be realized with flavours only?

Keep the dotted singlet as a horizontal pair on the transposed slot paths.
Return the exact trace of the two rank-one projections after interchange.
"""

from fractions import Fraction as F
from itertools import permutations
from math import prod
from data34 import diagram, name, horizontal, level


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def mul(A, B):
    return [[sum(x * y for x, y in zip(r, c)) for c in zip(*B)] for r in A]


def tr(A):
    return sum(r[i] for i, r in enumerate(A))


def prefix(s, w):
    return tuple(x for i in range(4) if (x := (s + (0,) * 4)[i] + w.count(i)))


def paths(s, t):
    def visit(q, w):
        if q == t:
            yield w
        else:
            for j, h in enumerate(t):
                if q[j] < h and (not j or q[j - 1] > q[j]):
                    yield from visit(q[:j] + (q[j] + 1,) + q[j + 1 :], w + (j,))

    return list(visit(s + (0,) * (4 - len(s)), ()))


def reflection(s, p, i):
    n = len(p)
    out = [[F(0)] * n for _ in p]
    for j, w in enumerate(p):
        x, y = w[i : i + 2]
        old = prefix(s, w[:i]) + (0,) * 4
        d = old[y] - y - old[x] + x + (x == y)
        out[j][j] = F(1, d)
        q = w[:i] + (y, x) + w[i + 2 :]
        if abs(d) > 1:
            out[p.index(q)][j] = 1 - F(1, d)
        else:
            assert x == y or q not in p
    return out


def permute(sw, w):
    a = list(range(5))
    V = identity(len(sw[0]))
    for i, v in enumerate(w):
        j = a.index(v)
        while j > i:
            a[j - 1], a[j] = a[j], a[j - 1]
            V = mul(sw[j - 1], V)
            j -= 1
    return V


def projected(s, p, sw, u, h):
    m = len(p)
    R = [[F(0)] * m for _ in p]
    assert horizontal(s, u)
    for a in permutations(range(h)):
        for b in permutations(range(h, 5)):
            M = permute(sw, a + b)
            for j, w in enumerate(p):
                if prefix(s, w[:h]) == u:
                    for i in range(m):
                        R[i][j] += M[i][j] / 12
    assert mul(R, R) == R and tr(R) == 1
    return R


def overlap(a, b, c):
    start, middle, t = map(diagram, (a, b, c))
    assert level(t) == 34 and sum(middle) == 13 and sum(start) == 11
    assert horizontal(middle, t) and horizontal(t[:3], t)
    p = paths(start, t)
    sw = [reflection(start, p, i) for i in range(4)]
    for i, x in enumerate(sw):
        assert mul(x, x) == identity(len(p))
        for j, y in enumerate(sw[:i]):
            assert (
                mul(x, y) == mul(y, x)
                if j + 1 < i
                else mul(mul(x, y), x) == mul(mul(y, x), y)
            )
    P = projected(start, p, sw, middle, 2)
    Q = projected(start, p, sw, t[:3], 3)
    M = permute(sw, (2, 3, 4, 0, 1))
    N = permute(sw, (3, 4, 0, 1, 2))
    assert mul(M, N) == identity(len(p))
    A = mul(P, mul(N, mul(Q, M)))
    z = tr(A)
    assert 0 < z <= 1
    print(
        "parent",
        name(middle),
        "flavours",
        name(start),
        "target",
        name(t),
        "paths",
        len(p),
        "overlap squared",
        z,
    )
    return z


if __name__ == "__main__":
    triples = [("GD", "GDB", "GDCB"), ("HC", "HCB", "HCCB"), ("FCB", "FCBB", "HCCB")]
    z = [overlap(*v) for v in triples]
    assert z == [1, 1, F(154, 243)]

    # In HCCB/FCB the pair and triple occupy disjoint rows and columns.
    # Compute crossed differences from the skew boxes, without the matrices.
    def contents(a, b):
        x = diagram(a) + (0,) * 4
        return [
            j - i
            for i, r in enumerate(diagram(b), 1)
            for j in range(x[i - 1] + 1, r + 1)
        ]

    d = [x - y for y in contents("HCC", "HCCB") for x in contents("FCB", "HCC")]
    assert d == [9, 10, 3, 8, 9, 2]
    assert prod(1 - F(1, k * k) for k in d) == z[-1]
    print("crossed differences", *d)
