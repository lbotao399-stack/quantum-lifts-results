"""Integer enclosures on a common grid for short and long spectral statistics."""

from math import comb

N = 143
B = 10**16


def floor(a, b):
    return a * B // b


def ceiling(a, b):
    return -((-a * B) // b)


def statistics(lo, hi):
    assert len(lo) == len(hi) == N
    assert all(type(x) is int for x in [*lo, *hi])
    assert all(x <= y for x, y in zip(lo, hi))
    gaps = [(lo[i + 1] - hi[i], hi[i + 1] - lo[i]) for i in range(N - 1)]
    assert min(gaps)[0] > 0
    x = y = u = v = 0
    for (a, b), (c, d) in zip(gaps, gaps[1:]):
        x += floor(min(a, c), max(b, d))
        y += min(B, ceiling(min(b, d), max(a, c)))
    for i in range(N - 20):
        a = 2 * lo[i + 10] - hi[i] - hi[i + 20]
        b = 2 * hi[i + 10] - lo[i] - lo[i + 20]
        m = max(a, -b, 0)
        n = max(b, -a)
        u += floor(m * m, (hi[i + 20] - lo[i]) ** 2)
        v += min(B, ceiling(n * n, (lo[i + 20] - hi[i]) ** 2))
    x //= N - 2
    y = -(-y // (N - 2))
    u //= N - 20
    v = -(-v // (N - 20))
    assert 0 <= x <= y <= B and 0 <= u <= v <= B
    assert (y - x) * 1000000 < B
    return [[x, y], [u, v]]


def label(stats):
    lo, hi = stats[0]
    return (
        "random"
        if lo * 25 > 12 * B
        else ("structured" if hi * 25 < 12 * B else "unresolved")
    )


def accepts(k, den):
    return (
        40 * sum(comb(2048, i) * (den - 1) ** (2048 - i) for i in range(k + 1))
        <= den**2048
    )


def calibration(groups):
    for den, k in [(100, 11), (20, 83), (10, 178)]:
        assert accepts(k, den) and not accepts(k + 1, den)
    failures = {}
    for key, rows in groups.items():
        assert len(rows) == 2048
        failures[key] = [
            i for i, row in enumerate(rows) if label(row["statistics"]) != key
        ]
    a, b = map(lambda k: len(failures[k]), ("structured", "random"))
    return dict(
        failures=failures,
        false_positives=a,
        misses=b,
        passes=a <= 11 and b <= 178,
        joint=a <= 11 and b <= 83,
        scale=B,
    )


def rank_probability(x, rows):
    a, b = x
    assert len(rows) == 2048
    both = [
        [1 + sum(j <= a for i, j in rows), 1 + sum(i <= b for i, j in rows)],
        [1 + sum(i >= b for i, j in rows), 1 + sum(j >= a for i, j in rows)],
    ]
    lower, upper = [min(2049, 2 * min(r)) for r in zip(*both)]
    return dict(
        tails=both,
        two_sided=[lower, upper],
        denominator=2049,
        reject=160 * upper <= 2049,
        possible=160 * lower <= 2049,
    )
