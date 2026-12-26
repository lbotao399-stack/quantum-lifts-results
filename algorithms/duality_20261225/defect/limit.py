"""Check the minuscule cube coefficient by root orbits and the Weyl denominator."""

import sys
from fractions import Fraction as Q
from functools import cache
from math import factorial, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fourpoint"))
from marginal import system


def group(f, r):
    form, orbits = system(f, r)
    roots = tuple(sorted(a for o in orbits.values() for a in o))
    squared = max(orbits)

    @cache
    def ip(a, b):
        return sum(
            x * y * form[i][j]
            for i, x in enumerate(a)
            for j, y in enumerate(b)
            if x and y
        )

    def shift(a, b, n):
        return tuple(x + n * y for x, y in zip(a, b, strict=True))

    def reflect(a, b):
        return shift(a, b, -2 * ip(a, b) // ip(b, b))

    def orthogonal(subset, a):
        return tuple(b for b in subset if ip(b, a) == 0)

    @cache
    def size(subset):
        if not subset:
            return 1
        a = subset[0]
        orbit = {a}
        pending = [a]
        while pending:
            v = pending.pop()
            for b in subset:
                t = reflect(v, b)
                if t not in orbit:
                    orbit.add(t)
                    pending.append(t)
        return len(orbit) * size(orthogonal(subset, a))

    @cache
    def c(subset):
        if not subset:
            return Q(1)
        twice = tuple(map(sum, zip(*subset, strict=True)))
        return size(subset) * prod(Q(ip(a, twice), 4 * squared) for a in subset)

    for j in range(r):
        if max(a[j] for a in roots) != 1:
            continue
        k = j + 1
        zero = tuple(a for a in roots if a[j] == 0)
        active = [a for a in orbits[squared] if a[j]]
        ratios = set()
        counts = set()
        for a in active:
            assert a[j] == 1
            sub = orthogonal(zero, a)
            count = 0
            for b in zero:
                if ip(a, b):
                    t = reflect(b, a)
                    assert abs(t[j]) == 1
                    assert abs(ip(a, b)) * 2 == squared
                    count += 1
            assert count == len(zero) - len(sub)
            ratios.add(c(sub) / c(zero))
            counts.add(count)
        (ratio,) = ratios
        (d,) = counts
        value = ratio * len(active) * Q(5, 64) ** d
        if f == "A":
            expected = Q(5, 16) ** (r - 1) / factorial(k - 1) / factorial(r - k)
        elif f == "B":
            expected = 2 * Q(5, 16) ** (2 * r - 3) / factorial(2 * r - 3)
        elif f == "C":
            expected = Q(5, 8) ** (r - 1) / factorial(r - 1)
        elif f == "D" and j == 0:
            expected = 2 * Q(5, 16) ** (2 * r - 4) / factorial(2 * r - 4)
        elif f == "D":
            expected = Q(5, 16) ** (2 * r - 4) / factorial(r - 1) / factorial(r - 2)
        else:
            expected = value
        assert value == expected > 0
        yield k, len(active), d, value
    ip.cache_clear()
    c.cache_clear()
    size.cache_clear()


if __name__ == "__main__":
    print("magnetic rank node active-long reflected-pairs coefficient-in-table")
    total = 0
    for f, low, high in [
        ("A", 2, 8),
        ("B", 3, 8),
        ("C", 3, 8),
        ("D", 4, 8),
        ("E", 6, 7),
    ]:
        for r in range(low, high + 1):
            for row in group(f, r):
                total += 1
                if (f, r) in {("A", 2), ("B", 4), ("C", 4), ("D", 4)} or f == "E":
                    print(f, r, *row)
    print("minuscule orbits checked", total)
