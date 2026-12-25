"""An independent count at q^3 t^m in the doubled rectangle of orthogonal SQCD."""

from collections import Counter
from functools import cache


@cache
def partitions(d, cap):
    if d == 0:
        return ((),)
    return tuple(
        (i,) + p for i in range(min(d, cap), 0, -1) for p in partitions(d - i, i)
    )


def fits(mu, shape):
    return len(mu) <= len(shape) and all(i <= j for i, j in zip(mu, shape))


@cache
def lr(mu, content, shape):
    # The lattice word reads each row from the right, starting at the top.
    if not fits(mu, shape) or sum(mu) + sum(content) != sum(shape):
        return 0
    cells = [
        (i, j)
        for i, w in enumerate(shape)
        for j in range(w - 1, (mu[i] if i < len(mu) else 0) - 1, -1)
    ]
    used = [0] * len(content)
    v = {}

    def fill(pos):
        if pos == len(cells):
            return 1
        i, j = cells[pos]
        total = 0
        for t, k in enumerate(content):
            if k == used[t] or t > 0 and used[t - 1] <= used[t]:
                continue
            if v.get((i - 1, j), -1) >= t or v.get((i, j + 1), len(content)) < t:
                continue
            v[i, j] = t
            used[t] += 1
            total += fill(pos + 1)
            used[t] -= 1
            v.pop((i, j))
        return total

    return fill(0)


@cache
def even(mu, content, n):
    # O(n) singlets are the even-row shapes of length at most n.
    d = sum(mu) + sum(content)
    assert d % 2 == 0
    c = sum(
        lr(mu, content, tuple(2 * w for w in t))
        for t in partitions(d // 2, d // 2)
        if len(t) <= n
    )
    return c


def coefficient(m):
    # Factors from the differentiated quarks and the exterior vector.
    # Keys of D are skew complements in the two-column rectangle.
    v = (1,)
    a = (1, 1)
    ds = {
        (): [(0, (), 1)],
        (1,): [(d, v, 1) for d in (1, 2, 3)],
        (2,): [(2, (2,), 1), (3, (2,), 1), (3, a, 1)],
        (1, 1): [(2, a, 1), (3, (2,), 1), (3, a, 1)],
        (2, 1): [(3, (2, 1), 1)],
        (1, 1, 1): [(3, (1, 1, 1), 1)],
    }
    # Second entry counts vector letters, for the independent decomposition.
    vs = {
        0: [((), 0, 1)],
        1: [(a, 1, -1)],
        2: [(a, 1, -1), ((2, 1, 1), 2, 1)],
        3: [
            (a, 1, -1),
            ((2, 2), 2, 1),
            ((2, 1, 1), 2, 1),
            ((1, 1, 1, 1), 2, 1),
            ((3, 1, 1, 1), 3, -1),
            ((2, 2, 2), 3, -1),
        ],
    }
    results = []
    for shape, terms in ds.items():
        b = shape.count(1)
        c = shape.count(2)
        mu = (2,) * (m - b - c) + (1,) * b
        assert len(mu) == m - c
        total = Counter()
        for d, f, x in terms:
            for g, j, y in vs[3 - d]:
                size = sum(f) + sum(g)
                for t in partitions(size, size):
                    if z := lr(f, g, t):
                        total[j] += x * y * z * even(mu, t, m + 2)
        results.append(tuple(total[j] for j in range(4)))
    return tuple(results)


def check():
    base = coefficient(3)
    assert base == (
        (0, 0, 3, -3),
        (1, -4, 4, 0),
        (2, -1, 0, 0),
        (1, -2, 0, 0),
        (2, 0, 0, 0),
        (1, 0, 0, 0),
    )
    assert sum(map(sum, base)) == 4
    print("q^3 t^m signs by number of vector letters", base)
    print("sums", tuple(sum(t) for t in base), "total", sum(map(sum, base)))
    for m in range(4, 12):
        assert coefficient(m) == base
    return base


if __name__ == "__main__":
    check()
