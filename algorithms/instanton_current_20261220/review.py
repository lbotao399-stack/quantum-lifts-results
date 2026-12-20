"""Independent physical test from native columns, one-matrix covariants and scalar dressings."""

from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root))
from su3_primary_20261220 import review as native  # noqa: E402


def subindices(t):
    # Both surviving flavour entries are exterior Taylor indices in one jet.
    return product(
        *(range(1 + i) for i in t[:2]), *(range(1 + min(i, 1)) for i in t[2:])
    )


def transverse(t):
    # At regular X the residual gauge group on the ordered cover is the
    # diagonal torus. Exponents in the two simple roots, no Weyl division.
    a = {(0, 0, 0, 0, 0, 0): 1}
    for w in subindices(t):
        if not any(w):
            continue
        for i, j in [(0, 0)] * 2 + [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]:
            b = a.copy()
            for key, x in a.items():
                n = min((m - h) // d for m, h, d in zip(t, key, w) if d)
                for r in range(1, n + 1):
                    u = tuple(p + r * q for p, q in zip(key, (*w, i, j)))
                    b[u] = b.get(u, 0) + 2 * x
            a = b
    dimension = sum(x for k, x in a.items() if k[:4] == t)
    return a[t + (0, 0)], dimension


@lru_cache(None)
def count(t):
    # Euler derivative along a nonzero multi-index.
    if not any(t):
        return 1
    total = 0
    for w in product(*(range(i + 1) for i in t)):
        if not any(w) or max(w[2:]) > 1:
            continue
        n = min(m // d for m, d in zip(t, w) if d)
        for r in range(1, n + 1, 2):
            total += 16 * sum(w) * count(tuple(p - r * d for p, d in zip(t, w)))
    assert total % sum(t) == 0
    return total // sum(t)


@lru_cache(None)
def balance(t, i=0, j=0):
    # Trace-free diagonal plus six matrix entries. Use a log derivative
    # with ordered eigenvalue weights instead of multiplying root factors.
    if max(abs(i), abs(j), abs(i + j)) > sum(t):
        return 0
    if not any(t):
        return int(i == j == 0)
    wgt = (i, j, -i - j)
    result = 0
    for w in product(*(range(m + 1) for m in t)):
        if not any(w) or max(w[2:]) > 1:
            continue
        n = min(m // d for m, d in zip(t, w) if d)
        for r in range(1, n + 1, 2):
            u = tuple(m - r * d for m, d in zip(t, w))
            d = -balance(u, i, j)
            for row, col in product(range(3), repeat=2):
                v = list(wgt)
                v[row] -= r
                v[col] += r
                d += balance(u, *v[:2])
            result += 2 * sum(w) * d
    assert result % sum(t) == 0
    return result // sum(t)


def bands():
    values = []
    for s in range(5):
        t = (s, s, 4 - s, 4 - s)
        a, b = transverse(t)
        assert b == count(t) and a == balance(t) and 0 < a < b
        print("dot pairs", s, "torus-fixed", a, "all", b)
        values.append(a)
    return values


def ways(m):
    if m < 0:
        return 0
    return m // 6 + int(m % 6 != 1)


def full():
    native.check_compact()
    native.check_excess()
    for z in (4, 7):
        pairs = []
        for spin in range((2 if z == 4 else 4) + 2, (2 if z == 4 else 4) - 1, -1):
            total = Counter()
            for s in range(5):
                t = (s, s, z - s, 4 - s, 4 - s)
                y = z + 8 - s - spin
                h = native.compact(t, y)[3]
                a, b = native.prim(t, y) if s <= 2 else (0, 0)
                total.update(dict(h=h, a=a, b=b))
            pairs.append([total[k] for k in "hab"])
        print("highest", (z, 4, 4), pairs)
        assert (
            pairs
            == {
                4: [[20, 0, 0], [27, 2, 1], [2, 0, 0]],
                7: [[268, 1, 1], [560, 14, 13], [644, 8, 8]],
            }[z]
        )
    assert all(
        ways(m) == sum(2 * i + 3 * j == m for i in range(30) for j in range(20))
        for m in range(-24, 55)
    )
    assert (
        max(
            ways(m - i) - ways(m - j)
            for m in range(30)
            for i in range(25)
            for j in range(25)
        )
        == 5
    )
    assert all(ways(m + 6) == ways(m) + 1 for m in range(30))
    r = bands()
    rank_bound = 5 * sum(r)
    n = 6 * rank_bound
    assert ways(n) == rank_bound + 1
    for z in (4, 7):
        assert (
            sum(
                a
                * (
                    max(ways(n + z - s - i) for i in range(25))
                    - min(ways(n + z - s - i) for i in range(25))
                )
                for s, a in enumerate(r)
            )
            <= rank_bound
        )
    print(
        "ranks",
        r,
        "total",
        sum(r),
        "upper",
        rank_bound,
        "degree",
        n,
        "independent if visible",
        ways(n),
    )
    print("independent exclusion checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    full()
