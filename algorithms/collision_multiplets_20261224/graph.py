"""Check local division and the growth of the diagonal prescription spaces."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
import sys
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
from walls import label, pairs, words  # noqa: E402


@cache
def division(p, limits):
    # Check the entire local linear sequence by total degree.
    r = len(limits) - 1
    assert r > 0

    def rows(s, N):
        return [
            i
            for i in range(min(s, N) + 1)
            if N - i < limits[s - i] and (N - i + p + s - i) % 2 == 0
        ]

    tested = 0
    for N in range(r + max(limits) + 1):
        targets = rows(r, N)
        if not targets:
            continue
        sources = rows(r - 1, N - 1)
        assert all(
            j in sources
            for i in targets
            for j in (i - 1, i)
            if 0 <= j <= min(r - 1, N - 1)
        )
        matrix = fmpz_mat(
            [[int(i == j or i == j + 1) for j in sources] for i in targets]
        )
        graph = int(N < limits[r] and (N + p + r) % 2 == 0)
        assert len(targets) - matrix.rank() == graph
        if graph:
            assert 0 in targets
            assert all(
                sum((-1) ** i * int(i == j or i == j + 1) for i in targets) == 0
                for j in sources
            )
        tested += 1
    return tested


def local(extra):
    seen = set()
    total = 0
    sizes = Counter()
    for base in words(1, 3):
        slots = Counter(label(t) for t in base)
        r = slots.pop("123", 0)
        sizes[r] += 1
        assert r >= 1
        for flavor in (1, 2):
            assert sum(t[flavor] for t in base if label(t) != "123") <= 7
        assert 23 - len(base) >= len(base) - 2
        ranges = [
            (1,) if v == 2 and len(name.rstrip("+-")) % 2 == 0 else range(v + 1)
            for name, v in slots.items()
        ]
        for vec in product(*ranges):
            traceless = tuple(
                sorted(x for x, c in zip(slots, vec, strict=True) for _ in range(c))
            )
            seen.add((r, traceless))
            total += 1
    profiles = set()
    for r, x in seen:
        p = len(x)
        # Only a singleton x2 or x3 can pair with an ordinary field strength.
        cap = x.count("2") + x.count("3")
        val = [pairs(tuple(sorted(x + ("123",) * i)), extra) for i in range(cap + 2)]
        assert val[-2] == val[-1]
        assert all(a <= b <= a + 1 for a, b in zip(val, val[1:]))
        limits = tuple(max(0, p + i - 2 * val[min(cap, i)] - 1) for i in range(r + 5))
        assert all(b <= a + 1 for a, b in zip(limits, limits[1:]))
        for i in range(1, 5):
            profiles.add((p, limits[: r + i + 1]))
    assert sum(sizes.values()) == 726
    matrices = sum(division(*v) for v in profiles)
    print(
        "Extra pairs, lists, local assignments, profiles, local rank tests:",
        extra,
        sum(sizes.values()),
        total,
        len(profiles),
        matrices,
    )
    pairs.cache_clear()


def hermite(g):
    # Work in coroot coordinates. A common shear moves all walls into an affine line.
    a = {3: 1, 4: 2, 6: 3}[g]
    positive = [(1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (3, 2)][:g]
    forms = [(2 * i - a * j, 2 * j - i) for i, j in positive]
    b = next(v for v in range(g + 1) if all(v * p != q for p, q in forms))
    assert all(p * b != q for p, q in forms)
    # Affine parameter z with (x,y)=(b*z+1,-z).
    for order in (1, 2):
        n = g * order
        rows = []
        for p, q in forms:
            for t in range(order):
                rows.append(
                    [
                        comb(i, t) * (-p) ** (i - t) * (p * b - q) ** (n - 1 - i + t)
                        if i >= t
                        else 0
                        for i in range(n)
                    ]
                )
        assert fmpz_mat(rows).rank() == n
    for i in (0, 1):
        signs = 1
        dst = set()
        for x, y in positive:
            u, v = (-x + a * y, y) if i == 0 else (x, x - y)
            if min(u, v) < 0:
                signs *= -1
                u, v = -u, -v
            dst.add((u, v))
        assert dst == set(positive) and signs == -1
    print(
        "Coxeter number, distinct projective walls, Hermite ranks:",
        g,
        len(forms),
        g,
        2 * g,
    )


def run():
    for g in (3, 4, 6):
        hermite(g)
    local(False)
    local(True)


if __name__ == "__main__":
    run()
