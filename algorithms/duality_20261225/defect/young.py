"""Sphere screening. Direct ADHM tuples versus ordered elementary shifts."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod


@cache
def partitions(n, width, height):
    if n == 0:
        return ((),)
    if n < 0 or width * height < n or not height:
        return ()
    return tuple(
        (size,) + tail
        for size in range(1, min(n, width) + 1)
        for tail in partitions(n - size, size, height - 1)
    )


def k_weights(b, v):
    """Solve (5.6) by second differences, separately from (5.13)."""
    diff = Counter(b)
    diff.subtract(v)
    k = [0] * (b[0] + 2)
    for j in range(b[0] + 1):
        k[j + 1] = diff[j] + 2 * k[j] - k[j - 1]
    assert k[-1] == k[-2] == 0
    assert 2 * sum(k) == sum(i * i for i in b) - sum(i * i for i in v)
    return tuple(k) if min(k) >= 0 else None


@cache
def options(v, width):
    # Every cell has weight 1 through width-1. Use first row and first column.
    ans = []
    for size in range(v * (width - v) + 1):
        for shape in partitions(size, width - v, v):
            k = [0] * (width + 2)
            for r, row in enumerate(shape):
                for c in range(row):
                    k[v + c - r] += 1
            ans.append((shape, tuple(k)))
    return tuple(ans)


def tuples(v, width, k):
    if not v:
        if not any(k):
            yield ()
        return
    for shape, weights in options(v[0], width):
        rest = tuple(i - j for i, j in zip(k, weights, strict=True))
        if min(rest) >= 0:
            for tail in tuples(v[1:], width, rest):
                yield (shape,) + tail


def direct(b, v, pairs):
    """(5.13) and (5.21), evaluated on the diagrams without using the path."""
    k = k_weights(b, v)
    if k is None:
        return Counter(), 0
    profiles = Counter()
    factors = 0
    for diagrams in tuples(v, b[0], k):
        counts = Counter()
        for i, rows in enumerate(diagrams):
            for r, row in enumerate(rows, 1):
                for c in range(1, row + 1):
                    arm = row - c
                    for j, other in enumerate(diagrams):
                        leg = sum(t >= c for t in other) - r
                        if v[i] - v[j] + leg + arm + 1 != 0:
                            continue
                        assert i != j
                        assert (arm - leg + 1 - v[i] + v[j]) % 2 == 0
                        counts[tuple(sorted((i, j)))] += 1
                        factors += 1
        key = tuple(abs(v[i] - v[j]) + 2 * counts[i, j] for i, j in pairs)
        profiles[key] += 1
    return profiles, factors


def paths(b, pairs):
    n = len(b)
    sizes = [sum(i >= j for i in b) for j in range(1, b[0] + 1)]
    hist = Counter()
    for path in product(*(combinations(range(n), d) for d in sizes)):
        v = tuple(sum(i in step for step in path) for i in range(n))
        if any(i < j for i, j in zip(v, v[1:])):
            continue
        key = tuple(sum((i in step) != (j in step) for step in path) for i, j in pairs)
        hist[v, key] += 1
    return hist, prod(comb(n, d) for d in sizes)


def run(b):
    n = len(b)
    pairs = tuple(combinations(range(n), 2))
    expected, total = paths(b, pairs)
    actual = Counter()
    count = checked = factors = 0
    for parts in partitions(sum(b), b[0], n):
        v = parts + (0,) * (n - len(parts))
        spectrum, f = direct(b, v, pairs)
        for profile, mult in spectrum.items():
            actual[v, profile] += mult
        checked += 1
        factors += f
        orbit = factorial(n) // prod(factorial(m) for m in Counter(v).values())
        count += sum(spectrum.values()) * orbit
    assert actual == expected and count == total
    return 1, checked, len(actual), sum(actual.values()), factors, total


if __name__ == "__main__":
    print("N width highest residual-tests profiles fixed-points triples orbit-sum")
    for n, width in ((3, 7), (4, 5), (5, 4), (6, 3), (7, 2)):
        rows = [
            run(p + (0,) * (n - len(p)))
            for size in range(1, width * (n - 1) + 1)
            for p in partitions(size, width, n - 1)
        ]
        print(n, width, *map(sum, zip(*rows, strict=True)))
    for n, width in ((3, 10), (4, 8), (5, 6)):
        print(n, "one-row", width, *run((width,) + (0,) * (n - 1)))
