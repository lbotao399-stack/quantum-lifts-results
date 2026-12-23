"""Prefix multiplicities by expanding the first Schur row, then removing the tail cycles."""

from pathlib import Path
import sys
from functools import cache
from math import factorial

base = Path(__file__).resolve().parents[1] / "so9_sp4_marked_20261221/ideal"
sys.path.insert(0, str(base))
import identities as ids  # noqa: E402
from identities import paths, partitions, cen, character, remove  # noqa: E402


@cache
def last(c, t):
    if not t:
        return int(
            all(i % 2 == 0 for i in c)
            if ids.sgn == 1
            else len(c) % 2 == 0 and c[::2] == c[1::2]
        )
    return sum(m * last(z, t[1:]) for z, m in remove(c, t[0]))


@cache
def pieces(z):
    forw = []
    for n in range(len(z) + 1):
        s = paths(z, (n,))
        d = sum(z) - n
        for k in partitions(d):
            a = sum(character(t, k) for t in s)
            if a:
                forw.append((k, (-1) ** n * a * (factorial(sum(z)) // cen(k))))
    return forw


@cache
def dim(t, c):
    if not t:
        return int(not c)
    g = sum(m * last(c, cycle) for cycle, m in pieces(t[1:]))
    d = factorial(sum(t[1:]))
    assert g % d == 0 and g >= 0, (t, c, g, d)
    return g // d


@cache
def ends(y):
    if ids.sgn == 1:
        return [
            tuple(b for x in t for b in (x, x))
            for t in partitions(y)
            if t[0] >= 2 * r + 2
        ]
    return [tuple(2 * b for b in t) for t in partitions(y) if r + 1 <= t[0] <= y // 2]


def setup(R, family):
    global r
    r = R
    ids.ends = ends
    ids.sgn = 1 if family == "B" else -1
    ids.dim = dim


def make(family, seq):
    levels = sorted(set(y for s, y in seq))
    for word, y in seq:
        t = ids.code(word)
        for z in ids.configs(t, y):
            assert sum(t) - y <= 4
            w = set(ends(y))
            for _ in z:
                w = {v for c in w for v in ids.parents(c)}
            for s in paths(t, z):
                for c in w:
                    if dim(s, c):
                        ids.see(s, c)
    print(family, len(levels))
    for y in levels:
        print(y, len(ends(y)), " ".join(map(ids.name, ends(y))))
    for h in sorted(ids.tables):
        for k, t, c in sorted(ids.tables[h]):
            print(t, c, k)


if __name__ == "__main__":
    v = sys.argv
    old = ids.dim
    setup(int(v[1]), v[2])
    cmd = v[3:]
    if cmd[0] == "test":
        for n in range(1, 9):
            for a in partitions(n):
                for b in partitions(2 * n):
                    assert old(a, b) == dim(a, b), (a, b)
        print("validated", dim.cache_info())
    else:
        make(
            v[2],
            [
                (t, y)
                for t in cmd
                for y in range(
                    max(
                        2 * r + 2,
                        sum(ids.code(t))
                        - (4 if (v[2] == "C" and r == 5 and t == "IEB") else 3),
                    ),
                    sum(ids.code(t)) + 1,
                )
            ],
        )
