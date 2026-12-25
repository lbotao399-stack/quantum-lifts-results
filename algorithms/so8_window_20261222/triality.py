"""Order-three twining on D4 invariant tensors, folded G2 denominator."""

import sys
from pathlib import Path
from collections import Counter
from functools import cache

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "su_windows_20261220"))
import characters as c

# Moved outer simple roots contract to a long root, the fixed central root is short.
A = ((2, -1), (-3, 2))


def orbit(w):
    r = {w}
    todo = [w]
    for x in todo:
        for i, a in enumerate(A):
            b = tuple(v - x[i] * z for v, z in zip(x, a))
            if b not in r:
                r.add(b)
                todo.append(b)
    return sorted(r)


short = orbit(A[0])
long = orbit(A[1])
assert len(short) == len(long) == 6


@cache
def move(k, w):
    v = Counter({w: 4 if not k % 3 else 1})
    for r in short if k % 3 else short + long * 3:
        a = k if r in short else k // 3
        x = tuple(i + a * j for i, j in zip(w, r))
        sg = 1
        while min(x) < 0:
            i = x.index(min(x))
            x = tuple(m - (x[i] + 1) * n for m, n in zip(x, A[i]))
            sg = -sg
            if -1 in x:
                break
        if min(x) >= 0:
            v[x] += sg
    return tuple((r, n) for r, n in v.items() if n)


@cache
def trace(t, w):
    if not t:
        return int(w == (0, 0))
    return sum(m * trace(t[1:], u) for u, m in move(t[0], w))


def ad(n, k):
    return trace(k, (0, 0)), 0


def run():
    c.ad = ad
    # cochains() expects positive counts. Here the twined traces may be negative.
    from math import factorial

    def test(t):
        v = []
        for y in range(sum(t) + 1):
            a = sum(w * c.trace(t, r) for (i, r), w in c.cycle_weights(0, y).items())
            assert not a % factorial(y)
            v.append(a // factorial(y))
        total = sum((-1) ** i * u for i, u in enumerate(v))
        print(t, v, "Euler", total)
        if t == (3, 3, 3):
            assert v == [0, 0, 0, 0, 2, 9, 13, 3, 3, 5] and total == 1
        return total

    for t in ((2,), (4,), (6,), (3, 3), (3, 3, 3), (3, 3, 3, 2)):
        test(t)


if __name__ == "__main__":
    run()
