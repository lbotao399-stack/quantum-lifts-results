"""Four-colour parents for the last-operation relation test."""

from pathlib import Path
from functools import cache
import sys

if not __debug__:
    raise RuntimeError("enable assertions")


def code(t):
    return "".join(chr(x + 64) for x in t)


def shape(s):
    return tuple(ord(x) - 64 for x in s)


def degree(s):
    return sum(shape(s))


def inside(s, t):
    return len(s) <= len(t) and all(i <= j for i, j in zip(s, t))


def horizontal(s, t):
    return (
        inside(s, t) and len(s) >= len(t) - 1 and all(i >= j for i, j in zip(s, t[1:]))
    )


def vertical(s, t):
    return inside(s, t) and all(i - j <= 1 for i, j in zip(t, s + (0,) * len(t)))


def level(t):
    return 2 * sum(t) + sum(t[3:])


cartan = {}
names = set()
for line in Path("cartan.txt").read_text().splitlines():
    a, y, h, m = line.split()
    names.add(a)
    cartan[a, int(y)] = int(m)
rows = {
    a: dict(stable=[cartan.get((a, i), 0) for i in range(degree(a) + 1)])
    for a in sorted(names)
}
for a, i, k in (("FDD", 11, 30), ("DDDB", 11, 17), ("GDD", 11, 75), ("GDD", 12, 52)):
    assert cartan[a, i] == k - 1
    rows[a]["stable"][i] = k


def candidates():
    return {("FDD", 11), ("DDDB", 11), ("GDD", 11), ("GDD", 12), ("EBBBB", 10)}


@cache
def parents(t, y):
    a = []
    for s, w in sorted(rows.items()):
        k = degree(t) - degree(s)
        if k not in (1, 2, 3, 4) or not horizontal(s, t):
            continue
        i = y - (k if k > 1 else 0)
        if 2 <= i <= degree(s) and w["stable"][i]:
            a.append((s, i, w["stable"][i]))
    return a


def scope():
    nodes = set()

    def walk(t, y):
        if (t, y) in nodes:
            return
        nodes.add((t, y))
        for s, i, _ in parents(t, y):
            walk(s, i)

    for s, y in candidates():
        walk(s, y)

    return nodes


if __name__ == "__main__":
    for a, i in sorted(scope()):
        print(a, i, cartan.get((a, i), 0))
