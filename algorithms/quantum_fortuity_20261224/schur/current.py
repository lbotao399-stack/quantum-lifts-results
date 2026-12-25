"""Casimirs, defining tensor products, and direct matrices on exterior tops."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from so_hl import character, partitions  # noqa: E402


def casimir(t):
    m = len(t)
    return Q(sum(x * (x + 2 * (m - i)) for i, x in enumerate(t)), 2)


@cache
def dimension(t):
    return character(t, [2] * len(t))


def tensor(t):
    m = len(t)
    for i in range(m):
        if i == 0 or t[i - 1] > t[i]:
            yield t[:i] + (t[i] + 1,) + t[i + 1 :], t[i] - i
        if t[i] > (t[i + 1] if i < m - 1 else 0):
            yield t[:i] + (t[i] - 1,) + t[i + 1 :], -(t[i] + 2 * m - i)


def weights():
    for m in range(3, 10):
        n = m + 2
        k = -Q(n, 2)
        assert k * m * (2 * m + 1) / (k + m + 1) == -n * (2 * n - 3)
        assert k + m + 1 == casimir((1, 1) + (0,) * (m - 2)) / 4
        f = (1,) + (0,) * (m - 1)
        count = rect = 0
        for t in partitions(m, 14, 14):
            v = list(tensor(t))
            assert sum(dimension(u) for u, z in v) == 2 * m * dimension(t)
            assert all(casimir(u) - casimir(t) - casimir(f) == z for u, z in v)
            assert len({z for u, z in v}) == len(v)
            assert (len(v) <= 2) == (t[0] == t[-1])
            count += 1
            if len(v) <= 2:
                r = t[0]
                rect += 1
                assert casimir(t) / m == Q(r * (m + r + 1), 2)
                for u, z in v:
                    assert z * (z + m + 1) == r * (r + m + 1)
        print("Flavour rank, partitions, rectangles including unit", m, count, rect)


def flip(x, m):
    return (x + m) % (2 * m)


def sign(x, m):
    return 1 if x < m else -1


def replace(w, x, y):
    """Action of E_xy on an increasing exterior word."""
    if y not in w:
        return
    q = list(w)
    i = q.index(y)
    q.pop(i)
    if x in q:
        return
    j = sum(v < x for v in q)
    q.insert(j, x)
    yield tuple(q), (-1) ** (i + j)


def split(p, m):
    """Twice the split Casimir using the trace-dual Lie projection."""
    out = Counter()
    for (j, blocks), u in p.items():
        for i in range(2 * m):
            # The coefficient of E_ij on the defining factor.
            for x, y, v in [
                (j, i, 1),
                (flip(i, m), flip(j, m), -sign(i, m) * sign(j, m)),
            ]:
                for k, w in enumerate(blocks):
                    for a, c in replace(w, x, y):
                        out[i, blocks[:k] + (a,) + blocks[k + 1 :]] += v * c * u
    return Counter({k: v for k, v in out.items() if v})


def direct():
    # A tensor of highest exterior vectors generates the stated finite irrep.
    passed = excluded = 0
    for m in range(3, 9):
        for height in range(1, m + 1):
            for r in (1, 2, 3):
                blocks = (tuple(range(height)),) * r
                ok = True
                scalar = None
                for j in range(2 * m):
                    v = Counter({(j, blocks): 1})
                    z = split(v, m)
                    t = split(z, m)
                    t.update({k: (m + 1) * x for k, x in z.items()})
                    if scalar is None:
                        scalar = t[j, blocks]
                    t.subtract({k: scalar * x for k, x in v.items()})
                    ok &= not any(t.values())
                assert ok == (height == m)
                if ok:
                    assert scalar == r * (r + m + 1)
                    passed += 1
                else:
                    excluded += 1
    print(
        "Full rectangles passing, shorter rectangles failing the same test",
        passed,
        excluded,
    )


def check():
    weights()
    direct()


if __name__ == "__main__":
    check()
