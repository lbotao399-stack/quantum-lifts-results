"""Plane signs, tableau exchanges and the same-plane cubic map."""

from collections import Counter
from functools import cache
from math import factorial, prod
from itertools import product
from pathlib import Path
from flint import nmod_mat
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "so9_sp4_window_20261221"))
from weyl import tableaux  # noqa: E402

sys.path.insert(0, str(ROOT / "so9_sp4_marked_20261221/ideal"))
from identities import rim, code  # noqa: E402
import characters as c  # noqa: E402


@cache
def chi(i, j, z):
    if not z:
        return int(not i and not j)
    k = abs(z[0])
    return sum(e * chi(b, j, z[1:]) for b, e in rim(i, k)) + (
        1 if z[0] > 0 else -1
    ) * sum(e * chi(i, b, z[1:]) for b, e in rim(j, k))


def order(v):
    return tuple(
        (j, i, k) for j, s in enumerate(v) for i, x in enumerate(s) for k in range(x)
    )


def step(u, v):
    x = set(order(u))
    y = set(order(v))
    return (
        len(x - y) == len(y - x) == 1 and next(iter(x - y))[0] != next(iter(y - x))[0]
    )


@cache
def steps(i):
    return tuple(j for j in range(N) if step(SHAPES[i], SHAPES[j]))


@cache
def trans(t):
    a, i, h = t[-2]
    b, k, end = t[-1]
    d = end - k - h + i
    f = pow(d, -1, P) if a == b else 0
    v = []
    if f:
        v.append((t, f))
    if a != b or abs(d) > 1:
        v.append((t[:-2] + (t[-1], t[-2]), (1 - f) % P))
    return v


@cache
def remap(t, j):
    s = set(order(SHAPES[j]))
    if t[-1] in s:
        return None
    return t[:-1] + (next(iter(s - set(t[:-1]))),)


@cache
def inclusion(t, j, sw):
    if sw == 0:
        b = remap(t, j)
        return [] if b is None else [(b, 1)]
    r = Counter()
    for u, d in trans(t):
        b = remap(u, j)
        if b is not None:
            for v, e in trans(b):
                r[v] += e * d
    return [(v, d % P) for v, d in r.items() if d % P]


def exchange(i, j, p):
    mids = [k for k in steps(i) if j in steps(k)]
    if not mids:
        return []
    M = {}
    samples = set()
    for t in T[i]:
        if t[-2:] in samples:
            continue
        samples.add(t[-2:])
        for x, y in [(0, 0), (0, 1), (1, 0)]:
            for k, h in enumerate(mids):
                for u, d in inclusion(t, h, x):
                    for v, e in inclusion(u, j, y):
                        z = M.setdefault((t, v, x, y), [0] * len(mids))
                        z[k] = (z[k] + e * d) % p
    zero = [0] * len(mids)
    a = nmod_mat([v + M.get((t, u, y, x), zero) for (t, u, x, y), v in M.items()], p)
    m = len(mids)
    b, r = a.rref()
    assert r == m
    v = b.tolist()[:m]
    assert [z[:m] for z in v] == [[int(a == b) for a in range(m)] for b in range(m)]
    return [list(map(int, row[m:])) for row in v]


def classes():
    for a, b in SHAPES:
        z = a + tuple(-x for x in b)
        n = SIZE // (2 ** len(z) * c.cen(a) * c.cen(b))
        yield n, z, [chi(i, j, z) for i, j in SHAPES]


RANK = int(sys.argv[1])
P = int(sys.argv[2])
assert RANK in (4, 7) and P in (239, 251)
SIZE = factorial(RANK) * 2**RANK
SHAPES = [
    (a, b)
    for n in range(RANK + 1)
    for a in c.partitions(RANK - n)
    for b in c.partitions(n)
]
N = len(SHAPES)
T = [list(tableaux(t)) for t in SHAPES]
D = list(map(len, T))
assert sum(i * i for i in D) == SIZE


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
    print(max(map(sum, seq)), p, 0, RANK, N)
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
        counts = c.cochains(RANK, t)
        assert counts[-1][0] == v[0]

        print(len(t), *t, v[0], *v, *(k for row in counts for k in row))


tags = ["EEEA", "FEE", "GFC", "DCCBB", "GECA", "FFCA", "HDAA"]
seq = {p for t in tags for p in c.shapes(code(t))}
for t in list(seq):
    for k in range(1, min(14, sum(t)) + 1):
        seq.add((k,))
seq.add((1,))
make(seq, P)


def prefixes(i):
    return Counter(t[:-1] for t in T[i])


A = [prefixes(i) for i in range(N)]
F = Path("pow" + str(RANK))
with F.open("w") as f:
    v = [i for i, m in enumerate(A) if T[0][0][:-1] in m]
    for i in v:
        print(i, D[i] * pow(RANK, -1, P) % P, file=f)
    print(-1, file=f)
    for i in range(N):
        for j in steps(i):
            if j != 0 and j not in steps(0) and j not in steps(steps(0)[0]):
                continue
            h = len(A[i].keys() & A[j].keys())
            assert h > 0
            for q in steps(i):
                for r in steps(q):
                    if j not in steps(r):
                        continue
                    if len(A[i].keys() & A[j].keys() & A[q].keys() & A[r].keys()) == h:
                        print(
                            i, j, q, r, D[q] * D[r] * pow(h * RANK, -2, P) % P, file=f
                        )
    print(-1, file=f)
