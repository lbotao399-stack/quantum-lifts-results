"""Stable dimensions at fixed transverse degree seven from the logarithmic derivative."""

from blocks import weights, physical
from collections import Counter
from functools import cache
import itertools


def rows(maxrank):
    assert maxrank >= 3
    # Coefficients of the total-degree logarithmic derivative of the stable
    # character in the original divided letters, keeping all jet species.
    b = Counter()
    for y in range(2, 2 * maxrank + 7, 2):
        for e in range(4):
            for w, n in weights((y,) + (1,) * e).items():
                t = w[3:] + w[:3] + (e,)
                if sum(w[1:]) > 7 or max(w[1:]) > 4 or w[0] > 2 * maxrank + 2:
                    continue
                for i in range(1, (2 * maxrank + 6) // (y + e) + 1):
                    if sum(w[1:]) * i > 7 or i * e > 3:
                        break
                    b[tuple(i * index for index in t)] += (
                        (y + e) * n * (-1) ** ((i - 1) * sum(w[:3]))
                    )
    by = {}
    for w, n in b.items():
        by.setdefault(w[0:2] + w[3:], []).append((w[2], n))

    @cache
    def count(p, q, x, j, k, e):
        d = p + q + x + j + k
        if d == 0:
            return int(e == 0)
        if d - e < 2 or (d - e) % 2:
            return 0
        m = 0
        for p0, q0, j0, k0, h in itertools.product(
            *(range(i + 1) for i in [p, q, j, k, e])
        ):
            for t, n in by.get((p0, q0, j0, k0, h), ()):
                if t <= x:
                    m += n * count(p - p0, q - q0, x - t, j - j0, k - k0, e - h)
        assert m % d == 0
        return m // d

    for r in range(3, maxrank + 1):
        out = []
        for s, e in [(1, 3), (3, 3), (0, 2), (2, 2), (1, 1), (3, 1)]:
            w = physical(r, s)
            out.append(count(*(w[3:] + w[:3]), e))
        yield r, out
