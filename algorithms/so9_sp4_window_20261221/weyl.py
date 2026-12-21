"""The signed permutation representation on the four planes, over Q."""

from functools import cache
from itertools import product
from math import prod
from pathlib import Path
import sys
from flint import fmpq_mat, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su_windows_20261220"))
import characters as c  # noqa: E402

RANK = 4
SIZE = 384
SHAPES = [
    (a, b)
    for n in range(RANK + 1)
    for a in c.partitions(RANK - n)
    for b in c.partitions(n)
]
N = len(SHAPES)
assert SHAPES[0] == ((4,), ()) and N == 20


def tableaux(t):
    if not any(t):
        yield ()
    for side, rows in enumerate(t):
        for i, j in enumerate(rows):
            if i + 1 < len(rows) and rows[i + 1] == j:
                continue
            smaller = list(rows)
            smaller[i] -= 1
            if not smaller[-1]:
                smaller.pop()
            u = list(t)
            u[side] = tuple(smaller)
            for z in tableaux(tuple(u)):
                yield z + ((side, i, j - 1),)


T = [list(tableaux(t)) for t in SHAPES]
D = list(map(len, T))
assert sum(i * i for i in D) == SIZE


@cache
def generator(h, i):
    x = fmpq_mat(D[h], D[h])
    for k, w in enumerate(T[h]):
        if i < 0:
            x[k, k] = (-1) ** w[0][0]
            continue
        a, r, s = w[i]
        b, u, v = w[i + 1]
        d = v - u - s + r
        f = fmpq(1, d) if a == b else fmpq(0)
        x[k, k] = f
        if a != b or abs(d) > 1:
            idx = T[h].index(w[:i] + (w[i + 1], w[i]) + w[i + 2 :])
            x[idx, k] = 1 - f
    assert x * x == eye(h)
    return x


@cache
def eye(h):
    return fmpq_mat([[int(i == j) for j in range(D[h])] for i in range(D[h])])


@cache
def element(h, word):
    x = eye(h)
    for k in word:
        x = x * generator(h, k)
    return x


def transposition(i, j):
    if i == j:
        return ()
    return tuple(range(i, j)) + tuple(range(j - 2, i - 1, -1))


@cache
def inclusion(a, b):
    # Fix the last coordinate. The two tableaux have opposite last signs.
    m = fmpq_mat(D[a], D[b])
    for i, x in enumerate(T[a]):
        for j, y in enumerate(T[b]):
            if x[:-1] == y[:-1] and x[-1][0] != y[-1][0]:
                m[i, j] = 1
    if not m:
        return None
    z = []
    for i in range(RANK):
        w = transposition(i, RANK - 1)
        z.append(element(a, w) * m * element(b, w))
    for k in range(-1, RANK - 1):
        for i in range(RANK):
            j = i if k < 0 else i + int(i == k) - int(i == k + 1)
            assert (
                generator(a, k) * z[i] * generator(b, k)
                == (-1 if k == -1 and not i else 1) * z[j]
            )
    return z


@cache
def steps(i):
    return tuple(j for j in range(N) if inclusion(i, j) is not None)


def exchange(a, b, p):
    mids = [i for i in steps(a) if b in steps(i)]
    if not mids:
        return []
    u, v = [], []
    for i, j in product(range(RANK), repeat=2):
        x = [inclusion(a, h)[i] * inclusion(h, b)[j] for h in mids]
        y = [inclusion(a, h)[j] * inclusion(h, b)[i] for h in mids]
        for k in range(D[a]):
            for idx in range(D[b]):
                u.append([r[k, idx] for r in x])
                v.append([r[k, idx] for r in y])
    x, y = fmpq_mat(u), fmpq_mat(v)
    z = (x.transpose() * x).inv() * x.transpose() * y
    assert x * z == y
    return [
        [int(v.numerator) * pow(int(v.denominator), -1, p) % p for v in row]
        for row in z.tolist()
    ]


def classes():
    for a, b in SHAPES:
        cycles = a + tuple(-i for i in b)
        size = SIZE // (2 ** len(cycles) * c.cen(a) * c.cen(b))
        w = ()
        i = 0
        for s in cycles:
            if s < 0:
                e = transposition(0, i)
                w += e + (-1,) + e
            w += tuple(range(i, i + abs(s) - 1))
            i += abs(s)
        values = []
        for h in range(N):
            g = element(h, w)
            f = sum(g[j, j] for j in range(D[h]))
            assert f.denominator == 1
            values.append(int(f))
        yield size, cycles, values


G = list(classes())


@cache
def power(z, k):
    return sum(
        abs(i) * (-1 if i < 0 else 1) ** (k // abs(i)) for i in z if not k % abs(i)
    )


@cache
def colours(_, cycles):
    n = sum(s * prod(power(z, i) for i in cycles) for s, z, v in G)
    assert n % SIZE == 0
    return n // SIZE, 0


@cache
def complete(z):
    a = [1] + [0] * 32
    for i in z:
        for k in range(abs(i), len(a)):
            a[k] += (1 if i > 0 else -1) * a[k - abs(i)]
    return a + [0] * 32


def prefix(t):
    v = [0] * N
    for s, z, w in G:
        h = s * c.jacobi(t, complete(z))
        for i, x in enumerate(w):
            v[i] += h * x
    assert all(i >= 0 and not i % SIZE for i in v)
    return [i // SIZE for i in v]


def make(S, p):
    c.ad = colours
    assert sum(s for s, z, w in G) == SIZE
    for i, j in product(range(N), repeat=2):
        assert sum(s * w[i] * w[j] for s, z, w in G) == SIZE * int(i == j)
        assert sum(s * w[i] * w[j] * power(z, 1) for s, z, w in G) == SIZE * int(
            j in steps(i)
        )
    dist = {0: 0}
    for i in range(N):
        for j in list(dist):
            for k in steps(j):
                dist.setdefault(k, dist[j] + 1)
    assert len(dist) == N
    seq = sorted(S, key=lambda t: (sum(t), t))
    assert set(seq) == set().union(*(c.shapes(t) for t in seq))
    print(max(map(sum, seq)), p, 0, 4, N)
    for i in range(N):
        assert sum(D[j] for j in steps(i)) == D[i] * RANK
        print(i, dist[i], len(steps(i)))
        for j in steps(i):
            print(j, 0, 1, 1)
    for i, j in product(range(N), repeat=2):
        m = exchange(i, j, p)
        if m:
            assert j not in steps(i)
            print(i, j, len(m), 0)
            for row in m:
                print(*row)
    print(-1)
    print(len(seq))
    for t in seq:
        v = prefix(t)
        counts = c.cochains("B4", t)
        assert counts[-1][0] == v[0]
        print(len(t), *t, v[0], *v, *(k for row in counts for k in row))


if __name__ == "__main__":
    from compare import SP, diagram

    assert int(sys.argv[1]) in (251, 239)
    make(diagram(SP, "sp4"), int(sys.argv[1]))
