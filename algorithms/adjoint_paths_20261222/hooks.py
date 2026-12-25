from fractions import Fraction
from collections import Counter
from itertools import zip_longest
from pathlib import Path
from functools import cache
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "su_windows_20261220"))
import characters as c


def code(t):
    return "".join(chr(i + 64) for i in t)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def vert(t, u):
    return all(i - j in (0, 1) for j, i in zip_longest(t, u, fillvalue=0))


@cache
def stable(n, q, kind):
    assert kind in ("F4", "D4", "trace", "twist")
    if not n:
        return {(): Fraction(1)} if not q else {}
    if n % 2 or q < 0:
        return {}
    out = Counter()
    for index, k in enumerate(
        (2, 6, 8, 12)
        if kind == "F4"
        else (2, 4, 4, 6)
        if kind in ("D4", "twist")
        else (2, 4, 6, 8)
    ):
        if k > n:
            continue
        for e in range(q + 1):
            hook = (k,) + (1,) * e
            for r in range(1, n // k + 1):
                for a, f in stable(n - k * r, q - e * r, kind).items():
                    for z in c.partitions(k + e):
                        w = tuple(sorted(a + tuple(r * b for b in z), reverse=True))
                        out[w] += (
                            f
                            * k
                            * ((-1) ** r if kind == "twist" and index == 2 else 1)
                            * (-1) ** ((r - 1) * e)
                            * c.character(hook, z)
                            / (n * c.cen(z))
                        )
    return {u: v for u, v in out.items() if v}


def bound(t, y, kind):
    a = sum(v * c.character(t, z) for z, v in stable(y, sum(t) - y, kind).items())
    assert int(a) == a
    return int(a)
