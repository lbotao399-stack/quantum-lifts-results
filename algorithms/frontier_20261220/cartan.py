"""Weyl-invariant Cartan-valued letters. All matrices are integral
or have denominator two, using the rotation eigenvectors of S3."""

from collections import Counter
from contextlib import redirect_stdout
from functools import cache
from itertools import product
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "su_windows_20261220"))
import characters as c  # noqa: E402

# Rotation weights +1 and -1 for the reflection representation, in this order.
# In the three representations below reflection acts by +1, exchange, -1.
D = (1, 2, 1)


def inclusion(a, b):
    if b == 1 and a in (0, 2):
        return {(0, 0, 0): 1, (0, 1, 1): 1 - a}
    if a == 1 and b == 1:
        return {(1, 1, 0): 1, (0, 0, 1): 1}
    if a == 1:
        return {(0, 1, 0): 1, (1, 0, 0): 1 - b}
    return {}


def steps(a):
    return [b for b in range(3) if inclusion(a, b)]


def exchange(a, b):
    # Compose two inclusions, express the transposition in this orthogonal frame.
    paths = []
    for e in steps(a):
        if b not in steps(e):
            continue
        u = inclusion(a, e)
        v = inclusion(e, b)
        x = Counter()
        for (i, j, h), w in u.items():
            for (g, k, ell), z in v.items():
                if h == g:
                    x[i, j, k, ell] += w * z
        paths.append(x)

    def pair(x, y):
        return sum(w * y[k] for k, w in x.items())

    rows = []
    for i, x in enumerate(paths):
        n = pair(x, x)
        assert n in (1, 2, 4) and all(
            i == j or not pair(x, y) for j, y in enumerate(paths)
        )
        s = pow(n, -1, 251)
        rows.append(
            [
                s * sum(w * y[u, v, j, k] for (u, j, v, k), w in x.items()) % 251
                for y in paths
            ]
        )
    for j, y in enumerate(paths):
        for h, k, ell, r in product(range(D[a]), range(2), range(2), range(D[b])):
            assert (
                not (
                    sum(row[j] * x[h, k, ell, r] for x, row in zip(paths, rows))
                    - y[h, ell, k, r]
                )
                % 251
            )
    return rows


@cache
def colours(_, cycles):
    v = sum(
        6 // c.cen(z) * prod(sum(m for m in z if k % m == 0) - 1 for k in cycles)
        for z in c.partitions(3)
    )
    assert not v % 6
    return v // 6, 0


def prefix(t):
    sums = [0, 0, 0]
    for z in c.partitions(3):
        v = 6 // c.cen(z) * c.jacobi(t, c.complete(z, True))
        for i, x in enumerate([1, z.count(1) - 1, (-1) ** (3 - len(z))]):
            sums[i] += v * x
    assert all(x >= 0 and x % 6 == 0 for x in sums)
    return [x // 6 for x in sums]


def make(shapes):
    c.ad = colours
    diagrams = sorted(
        set().union(*(c.shapes(t) for t in shapes)), key=lambda t: (sum(t), t)
    )
    print(max(map(sum, diagrams)), 251, 0, 3, 3)
    for a, d in enumerate((0, 1, 2)):
        print(a, d, len(steps(a)))
        for b in steps(a):
            print(b, 0, 1, 1)
    for a in range(3):
        for b in range(3):
            v = exchange(a, b)
            if v:
                w = int(b in steps(a))
                print(a, b, len(v), w)
                for x in v:
                    print(*(x + [0] * w))
    print(-1)
    print(len(diagrams))
    for t in diagrams:
        v = prefix(t)
        counts = c.cochains("S3", t)
        assert counts[-1][0] == v[0]
        print(len(t), *t, v[0], *v, *(k for z in counts for k in z))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with open(sys.argv[1], "w") as out, redirect_stdout(out):
        make([tuple(ord(x) - 64 for x in s) for s in sys.argv[2:]])
