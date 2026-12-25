"""Flavour multiplicities for simultaneous root types, using two characters."""

from functools import cache
from math import comb
from groups import GROUPS, eigen, tag, fixed_binary, rotation


@cache
def multiplicity(g, n):
    # Sym^n V has eigenvalue z^k exactly 1+floor((n-|k|)/2) times.
    # For the rotation triplet use symmetric traceless powers and traces.
    # For the doublet plus singlet branch by the degree in the doublet.
    if rotation(g):
        t = sum(fixed_binary(g, 2 * i) for i in range(n, -1, -2))
    else:
        t = sum(fixed_binary(g, i) for i in range(n + 1))
    assert t == sum((1 + (n - abs(k)) // 2) * eigen(g, k) for k in range(-n, n + 1))
    if n % 2 == 0:
        assert t >= 1
    return t


def partitions(n, degrees):
    assert all(d > 0 for d in degrees)
    v = [1] + [0] * n
    for d in degrees:
        for j in range(d, n + 1):
            v[j] += v[j - d]
    return v[n]


def test(r):
    b = 46 * (r * r - 1) + 4 * (r - 1)
    c = 46 * (r * r - 1) + 4 * (r * (r - 1) - 1)
    n = c + 2
    count = partitions((c - b) // 2, range(1, r)) + 1
    print(
        "rank",
        r,
        "shifts",
        b,
        c,
        "level",
        52 + 2 * c,
        "copies",
        count,
        "width",
        comb(n + 2, 2),
    )
    for g in GROUPS:
        m = multiplicity(g, n)
        if g[1] <= 2:
            print(tag(g), m, count * m)
    assert multiplicity(("C", 1), n) == comb(n + 2, 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    for r in (3, 4):
        test(r)
