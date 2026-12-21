"""Specht characters of polarized identities and all required branching spaces."""

from functools import cache
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from math import factorial
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "su_windows_20261220"))
from characters import character, partitions, paths, configs, cen  # noqa: E402


def code(s):
    return tuple(ord(x) - 64 for x in s)


def name(t):
    return "".join(chr(64 + x) for x in t)


@cache
def rim(t, k):
    w = [x - i for i, x in enumerate(t)]
    result = []
    for i, v in enumerate(w):
        j = v - k
        if j < 1 - len(w) or j in w:
            continue
        q = w[:i] + w[i + 1 :] + [j]
        q.sort(reverse=True)
        result.append(
            (tuple(x + a for a, x in enumerate(q) if x + a), (-1) ** (q.index(j) - i))
        )
    return tuple(result)


@cache
def remove(t, k):
    r = Counter()
    for u, a in rim(t, k):
        for v, b in rim(u, k):
            r[v] += a * b
    for v, b in rim(t, 2 * k):
        r[v] += sgn * b
    assert all(v % 2 == 0 for v in r.values())
    return [(t, v // 2) for t, v in r.items() if v]


@cache
def trace(t, cyc):
    if not cyc:
        return int(not t)
    return sum(a * trace(v, cyc[1:]) for v, a in remove(t, cyc[0]))


@cache
def dim(t, c):
    m = factorial(sum(t))
    v = sum(character(t, z) * trace(c, z) * (m // cen(z)) for z in partitions(sum(t)))
    assert v >= 0 and v % m == 0
    return v // m


@cache
def parents(c):
    out = []
    for i, j in (combinations_with_replacement if sgn == 1 else combinations)(
        range(len(c)), 2
    ):
        if sgn == 1 and i != j and c[i] == c[j]:
            continue
        a = list(c)
        a[i] -= 1
        a[j] -= 1
        if min(a, default=0) >= 0 and sorted(a, reverse=True) == a:
            out.append(tuple(x for x in a if x))
    return out


@cache
def slots(t):
    return list(paths(t, (1,)))


@cache
def ends(y):
    if sgn == 1:
        return [
            tuple(b for x in t for b in (x, x)) for t in partitions(y) if t[0] >= 10
        ]
    return [tuple(2 * b for b in t) for t in partitions(y) if 5 <= t[0] <= y // 2]


tables = defaultdict(list)


@cache
def see(t, c):
    m = dim(t, c)
    if m <= 0 or not t:
        return
    tables[sum(t)].append((m, name(t), name(c)))
    for v in parents(c):
        for s in slots(t):
            if dim(s, v):
                see(s, v)


def generate(family, seq):
    global sgn
    assert family in ("B", "C")
    sgn = 1 if family == "B" else -1
    levels = sorted(set(y for s, y in seq))
    for word, y in seq:
        t = code(word)
        for r in configs(t, y):
            assert sum(t) - y <= 2
            w = set(ends(y))
            for _ in r:
                w = {v for c in w for v in parents(c)}
            for s in paths(t, r):
                for c in w:
                    if dim(s, c):
                        see(s, c)
    print(family, len(levels))
    for y in levels:
        print(y, len(ends(y)), " ".join(map(name, ends(y))))
    for h in sorted(tables):
        for k, t, c in sorted(tables[h]):
            print(t, c, k)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    generate(
        sys.argv[1], [(a.split(":")[0], int(a.split(":")[1])) for a in sys.argv[2:]]
    )
