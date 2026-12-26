"""Endpoint characters, compact weights and all possible lower factors."""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
OLD = ALG / "so_sp_magnetic_20261223"
sys.path[:0] = [str(OLD), str(HERE.parent)]
import blocks  # noqa: E402
from blocks import code, previous, base, START, skew  # noqa: E402


@cache
def shifts(t):
    """Weyl numerator grouped by nonnegative sorted weights."""
    out = Counter()

    def choose(i, left, w, sign):
        if i < 0:
            out[tuple(sorted((u for u in w if u), reverse=True))] += sign
            return
        for j, k in enumerate(left):
            if k + t[i] < i:
                continue
            choose(
                i - 1,
                left[:j] + left[j + 1 :],
                w + (t[i] + k - i,),
                sign * (-1) ** (i - j),
            )

    choose(len(t) - 1, tuple(range(len(t))), (), 1)
    return [(q, k) for q, k in out.items() if k]


@cache
def contents(t, y, dots=False, highest=True):
    assert not dots and highest
    out = Counter()
    for w, z in shifts(t):
        # Each letter with transverse slots carries at most one first slot.
        extra = max(0, w[0] - max(1, sum(w[1:])))
        for h, n in skew.species((w[0] - extra,) + w[1:], y - extra, False).items():
            out[h] += n * z
    return {h: n for h, n in out.items() if n}


@cache
def trace(g, r, c, cyc):
    assert sum(cyc) <= 8
    v = sum(
        x * n * skew.skew(t, u, k)
        for k, x in skew.expand(g, cyc).items()
        for (t, u), n in skew.loss(g, r, c, sum(cyc)).items()
    )
    assert v % 2 ** len(cyc) == 0
    return v // 2 ** len(cyc)


@cache
def sizes(g, r, t):
    return tuple(
        sum(
            n * skew.multiplicity(g, r, c, h) for h, n in contents(t, 2 * r + c).items()
        )
        for c in range(2, sum(t) - 2 * r + 1)
    )


skew.trace = trace


def weight(r, s):
    return 2 * r - 1 - s, 4 - s, 4 - s, s, s


def all_types(r, s):
    d = 2 * r + 7 - s
    for i in range(9):
        for q in skew.parts(i):
            if q and q[0] > d - i or len(q) > 2 and q[2] > 2:
                continue
            yield (d - i,) + q


@cache
def main(r, s):
    return {
        t: n for t in all_types(r, s) if (n := blocks.multiplicity(t, weight(r, s)))
    }


def compact(t, r, s):
    a, b, c, p, q = weight(r, s)
    val = 0
    for perm in permutations(range(3)):
        u = tuple(x + perm[i] - i for i, x in enumerate((a, b, c)))
        sign = (-1) ** sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :])
        if min(u) >= 0:
            val += sign * (
                blocks.multiplicity(t, u + (p, q))
                - (blocks.multiplicity(t, u + (p + 1, q - 1)) if q else 0)
            )
    assert val >= 0
    return val


@cache
def lower(r, s):
    if s < 2:
        return set()
    return {t for t in all_types(r, s) if 2 * sum(t) + sum(t[3:]) <= 4 * r + 10}


@cache
def domain(r, s):
    return set(main(r, s)) | lower(r, s)


def earlier(r, s, t):
    return s > 0 and t in blocks.census(r, s - 1)


def change(g, r, s, t):
    return previous(t) not in domain(r - 1, s) or sizes(g, r, t) != sizes(
        g, r - 1, previous(t)
    )


@cache
def changes():
    x = defaultdict(list)
    for g, start in START.items():
        for r in range(start + 1, 10):
            for s in range(5):
                for t in sorted(domain(r, s), reverse=True):
                    if not earlier(r, s, t) and change(g, r, s, t):
                        x[g, r, s].append(t)
    return x


def stability():
    n = 0
    for g in "BC":
        for r in range(9, 43):
            for c, b in product(range(2, 8), range(9)):
                assert skew.loss(g, r, c, b) == skew.loss(g, r + 1, c, b)
                n += 1
    print(n, "skew comparisons through rank 43")
    for s in range(5):
        for r in range(8, 11):
            assert main(r - 1, s) == {previous(t): n for t, n in main(r, s).items()}
            assert lower(r - 1, s) == {previous(t) for t in lower(r, s)}
        for t in domain(10, s):
            for g in "BC":
                assert not change(g, 10, s, t)
    print("magnetic diagrams", *[len(main(6, s)) for s in range(5)])
    print("magnetic copies", *[sum(main(6, s).values()) for s in range(5)])
    print("proper-factor test", *[len(lower(7, s)) for s in range(2, 5)])
    for g, start in START.items():
        n = 0
        for s in range(5):
            for t in domain(start, s):
                assert sizes(g, start, t) == tuple(
                    base(g)[t]["relations"][2 * start + 2 :]
                )
                n += 1
        print(g, start, n, "base diagrams")
    print("additional changing diagrams", sum(map(len, changes().values())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    stability()
    for key, ts in sorted(changes().items()):
        print(*key, len(ts), *map(code, ts))
