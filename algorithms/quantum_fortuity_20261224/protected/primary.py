"""Independent character counts for the eight nontrivial level-twelve sectors."""

from collections import Counter
from fractions import Fraction
from functools import cache
from twined import partitions, colour, centralizer, polynomial


def index(n, sign, j, r):
    # r is twice right spin. The vacuum drops out at these strictly positive levels.
    v = Counter()
    for length in range(2, j // 2 + 1):
        for cycles in partitions(length):
            for trans in (0, 1):
                a = Fraction(
                    sign**trans * colour(cycles, n, trans), 2 * centralizer(cycles)
                )
                for (level, p, m, ph), x in polynomial(cycles, trans, False).items():
                    if j == level and p - m in (r, r + 2):
                        v[(ph[0] - ph[1]) % 3] += a * x * (1 if p - m == r else -1)
    assert v[1] == v[2] and all(x.denominator == 1 for x in v.values())
    return [int(v[i]) for i in range(3)]


def components(n):
    raw = []
    for j, r in ((12, 0), (9, 1), (6, 0)):
        a, b, c = index(n, -1, j, r)
        full = a + b + c
        trace = a - b
        # Each nonidentity rotation in the order-nine group has this trace.
        assert (full - trace) % 9 == 0 and (full + 8 * trace) % 9 == 0
        raw.append((full, trace, (full + 8 * trace) // 9, (full - trace) // 9))
    reduced = [u - v + w for u, v, w in zip(*raw, strict=True)]
    print(
        "Colour", n, "total, trace, trivial, each nontrivial", raw, "primary", reduced
    )
    return raw, reduced


@cache
def weights(cycles, trans):
    # Two integral torus charges, X=(1,0), Y=(0,1), Z=(-1,-1).
    if not cycles:
        return {(0, 0, 0, 0): 1}
    k = cycles[0]
    out = Counter()
    for (j, m, a, b), c in weights(cycles[1:], trans).items():
        for i, d in enumerate((2, 2, 2, 4, 4, 4, 6, 0)):
            x, y = ((1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1), (0, 0), (0, 0))[
                i
            ]
            sign = (1 if i in (0, 1, 2, 6) else -1) * (-1) ** (k * trans * (i >= 6))
            for t in range(int(i == 7), 5):
                level = j + k * (d + 3 * t)
                if level > 12:
                    break
                for u in range(-t, t + 1, 2):
                    out[level, m + k * u, a + k * x, b + k * y] += c * sign
    return {key: c for key, c in out.items() if c}


def neutral(n, raw):
    results = []
    for (j, r), (_, twist, _, _) in zip(((12, 0), (9, 1), (6, 0)), raw, strict=True):
        neutral = 0
        for length in range(2, j // 2 + 1):
            for cycles in partitions(length):
                for trans in (0, 1):
                    t = weights(cycles, trans)
                    neutral += Fraction(
                        (-1) ** trans * colour(cycles, n, trans),
                        2 * centralizer(cycles),
                    ) * (t.get((j, r, 0, 0), 0) - t.get((j, r + 2, 0, 0), 0))
        # P has no trace on nonzero weight orbits, all of size three.
        assert neutral.denominator == 1 and (neutral - twist) % 3 == 0
        results.append(int((neutral - twist) // 3))
    print("Colour", n, "torus neutral, per nontrivial cyclic phase", results)
    assert results == [-4, 0, 0]


def run():
    rows = {n: components(n) for n in (4, 5, 6, 9)}
    assert rows[5] == rows[6] == rows[9]
    for n, (raw, reduced) in rows.items():
        assert [v[-1] for v in raw] == ([-8, -2, 0] if n == 4 else [-7, -2, 0])
        assert reduced[-1] == (-6 if n == 4 else -5)
        neutral(n, raw)
        if n in (4, 5):
            lower = [
                index(n, s, j, r) for s, j, r in ((1, 4, 0), (-1, 5, 1), (-1, 8, 0))
            ]
            print("Lower D weights at 4,5,8 before translations", lower)
            assert lower[0] == [2, 2, 2] and lower[1] == [-1, -1, -1]
            assert [x - y for x, y in zip(lower[2], lower[1], strict=True)] == [
                -1,
                -1,
                -1,
            ]


if __name__ == "__main__":
    run()
