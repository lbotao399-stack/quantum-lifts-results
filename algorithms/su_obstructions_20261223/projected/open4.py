"""Four-colour and Taylor dimensions for the signed equal-letter frames."""

import itertools
import os
import sys
from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path

base = Path(__file__).resolve().parents[2]
os.environ["WINDOW_COLOURS"] = "4"
sys.path[:0] = [str(base / "frontier_20261220"), str(base / "su_windows_20261220")]
import characters as c  # noqa: E402
import colour as b  # noqa: E402


@cache
def twisted(c):
    if not c:
        return {(0, 0): 1}
    k = c[-1]
    v = Counter()
    # Use the two outer pair differences in the four defining weights.
    for (x, y), n in twisted(c[:-1]).items():
        v[x, y] += n * (1 if k % 2 else 3)
        for sign in (-k, k):
            v[x + 2 * sign, y] += n
            v[x, y + 2 * sign] += n
            if not k % 2:
                v[x + sign, y + sign] += 2 * n
                v[x + sign, y - sign] += 2 * n
    return v


nodes = []


def create(cap):
    nodes.clear()
    dist = {b.I: 0}
    for k in range(cap // 2):
        for x in list(dist):
            if dist[x] == k:
                for y, h in b.moves(x, 1):
                    dist.setdefault(y, k + 1)
    for x in sorted(dist, key=lambda x: (dist[x], x)):
        if x == x[::-1]:
            for sign in (1, -1):
                nodes.append(((x,), sign))
        elif x > x[::-1]:
            nodes.append(((x, x[::-1]), 1))


@cache
def coltrace(a, u, p):
    if not p:
        return int(a == u)
    return sum(m * coltrace(x, u, p[1:]) for x, m in b.moves(a, p[0]))


@cache
def trace(i, j, p):
    old, e = nodes[i]
    new, f = nodes[j]
    v = sum(coltrace(a, new[0], p) for a in old)
    if len(new) > 1:
        return v
    if len(old) > 1:
        assert not v % 2
        return v // 2
    x, y, _ = old[0]
    u, z, _ = new[0]
    T = twisted(p)
    a, h = 2 * x + y + 3, y + 1
    c, d = 2 * u + z + 3, z + 1
    w = sum(
        sign * i * j * T.get((c - i * left, d - j * right), 0)
        for sign, left, right in [(1, a, h), (-1, h, a)]
        for i in (-1, 1)
        for j in (-1, 1)
    )
    assert not (v + e * f * w) % 2
    return (v + e * f * w) // 2


@cache
def slot(t, s, h, p):
    if not p:
        return int(t == s)
    # act on Weyl numerator from the end
    if len(s) > len(t) or any(i > j for i, j in zip(s, t)):
        return 0
    orig = [v - i for i, v in enumerate(t)]
    v = 0
    for loc in itertools.combinations(range(len(t)), h):
        w = orig.copy()
        for i in loc:
            w[i] -= p[0]
        order = sorted(w, reverse=True)
        if order[-1] < 1 - len(t) or len(set(order)) != len(t):
            continue
        e = (-1) ** sum(x < y for i, x in enumerate(w) for y in w[i + 1 :])
        q = tuple(x + i for i, x in enumerate(order) if x + i)
        v += e * slot(q, s, h, p[1:])
    return v


@cache
def degree(t, j, s, i, h, m):
    assert sum(t) - sum(s) == h * m
    den = factorial(m)
    k = sum(
        (-1) ** ((h - 1) * (m - len(p)))
        * slot(t, s, h, p)
        * trace(i, j, p)
        * (den // c.cen(p))
        for p in c.partitions(m)
    )
    assert k >= 0 and not k % den, (t, j, s, i, h, m, k, den)
    return k // den


def inv(s):
    return tuple(ord(letter) - 64 for letter in s)


def code(t):
    return "".join(chr(number + 64) for number in t)


@cache
def load(file):
    A = {}
    Y = {}
    text = Path(file).read_text()
    d, P, fold, N, n = map(int, text.splitlines()[0].split())
    create(max(18, d))
    assert N == 4 and fold == 1 and n <= len(nodes)
    for line in text.split("\n-1\n")[-1].splitlines()[1:]:
        v = list(map(int, line.split()))
        t = tuple(v[1 : 1 + v[0]])
        h = v[2 + len(t) :]
        A[t] = h[:n]
        Y[t] = h[n:]
        assert len(Y[t]) == 2 * (sum(t) + 1)
    return A, Y


@cache
def back(b):
    return tuple((a, u) for a in range(len(nodes)) if (u := trace(a, b, (1,))))


@cache
def reach(b, m):
    if m == 0:
        return {b}
    return {a for j in reach(b, m - 1) for a, _ in back(j)}


@cache
def spectators(t, b, w):
    if not w:
        return {(t, b): 1}
    h = w[0]
    m = w.count(h)
    v = Counter()
    for (u, j), n in spectators(t, b, w[m:]).items():
        for s in c.paths(u, (h,) * m):
            for i in reach(j, m):
                k = degree(u, j, s, i, h, m)
                if k:
                    v[s, i] += k * n
    return dict(v)


@cache
def rows(t, j, s, i, h, m):
    return sum(
        degree(t, j, u, b, h, m - 1) * n
        for u in c.paths(t, (h,) * (m - 1))
        if s in c.paths(u, (h,))
        for b, n in back(i)
        if b in reach(j, m - 1)
    )


def scan(file, tag, sign, start, end, out):
    A, Y = load(file)
    t = inv(tag)
    known = {}
    for y in range(end, start - 1, -1):
        total = 0
        blocks = []
        for w in c.configs(t, y):
            k = w.count(2)
            rem = w[k:]
            stems = spectators(t, sign, rem)
            for (u, j), n in stems.items():
                size = 0
                for s in c.paths(u, (2,) * k):
                    for i in reach(j, k):
                        if i >= len(A[s]) or not A[s][i]:
                            continue
                        v = degree(u, j, s, i, 2, k)
                        size += v * A[s][i]
                        if k > 1:
                            r = rows(u, j, s, i, 2, k)
                            if r >= 128:
                                name = f"{code(u)}-{j}-{code(s)}-{i}-{'B' * k}-{r}"
                                known[name] = v
                total += size * n
                if k and size:
                    blocks.append((size, n, code(u), j, code(w)))
        assert total == Y[t][2 * y + sign], (y, total, Y[t][2 * y + sign])
        print("layout", y, total, *sorted(blocks, reverse=True)[:4])
        for size, n, name, j, w in sorted(blocks, reverse=True):
            print("block", y, w, name, j, size, n)
    with open(out, "w") as f:
        for name, v in sorted(known.items()):
            print(name, v, file=f)
    print(
        "keys",
        len(known),
        sum(int(s.split("-")[-1]) * v * 2 for s, v in known.items()) >> 20,
    )


if __name__ == "__main__":
    scan(sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6]), sys.argv[6])
