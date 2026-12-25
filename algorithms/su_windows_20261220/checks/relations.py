"""Two character calculations for the length-nine stable kernel in four colours."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from itertools import permutations, product
import json
from math import comb, factorial, prod
from pathlib import Path
import sys

MAIN = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(MAIN))
from review import evaluate, decompositions

TARGET = (4, 2, 2, 2, 2)


@cache
def plethysm(y, excess):
    # Logarithmic length derivative in the permutation power sums.
    if not y:
        return {(): Fraction(1)} if not excess else {}
    z = Counter()
    for m in range(2, min(y, 4) + 1):
        for k in range(excess + 1):
            hook = (m,) + (1,) * k
            for r in range(1, y // m + 1):
                if r * k > excess:
                    break
                remainder = plethysm(y - m * r, excess - k * r)
                if not remainder:
                    continue
                for c in decompositions(m + k):
                    order = prod(i**h * factorial(h) for i, h in Counter(c).items())
                    a = Fraction(
                        m * (-1) ** (k * (r - 1)) * evaluate(hook, c), y * order
                    )
                    if a:
                        for q, v in remainder.items():
                            z[
                                tuple(sorted(q + tuple(i * r for i in c), reverse=True))
                            ] += v * a
    return {c: n for c, n in z.items() if n}


def first(t):
    x = sum(evaluate(t, c) * v for c, v in plethysm(9, sum(t) - 9).items())
    assert x >= 0 and x.denominator == 1
    return int(x)


@cache
def letters(n, limit):
    if len(limit) == 1:
        if 0 <= n <= limit[0]:
            return [(n,)]
        return []
    return [
        (i,) + w for i in range(min(n, limit[0]) + 1) for w in letters(n - i, limit[1:])
    ]


@cache
def multiplicity(y, weight):
    # Count ordinary and exterior monomials directly, adding whole hook types.
    if not y:
        return int(not any(weight))
    if y < 2 or y > sum(weight):
        return 0
    return fill(y, weight, 2, 0)


@cache
def fill(y, w, m, k):
    excess = sum(w) - y
    if not y:
        return int(not any(w))
    if y < 2 or m > min(4, y) or excess < 0:
        return 0
    if k > excess:
        return fill(y, w, m + 1, 0)
    n = 0
    choices = [(v, comb(sum(bool(x) for x in v) - 1, k)) for v in letters(m + k, w)]

    def choose(start, j, u, factor):
        nonlocal n
        n += factor * fill(y - j * m, tuple(sorted(u, reverse=True)), m, k + 1)
        if (j + 1) * m > y or (j + 1) * k > excess:
            return
        for i in range(start, len(choices)):
            v, a = choices[i]
            if not a:
                continue
            q = u
            for l in range(1, y // m - j + 1):
                q = tuple(x - b for x, b in zip(q, v))
                if min(q) < 0 or (j + l) * k > excess or (k % 2 and l > a):
                    break
                b = comb(a, l) if k % 2 else comb(a + l - 1, l)
                choose(i + 1, j + l, q, factor * b)

    choose(0, 0, w, 1)
    return n


def second(t):
    # Multiply by the ordinary five-variable alternant.
    val = 0
    for p in permutations(range(5)):
        w = tuple(x - i + j for i, (x, j) in enumerate(zip(t + (0,) * (5 - len(t)), p)))
        if min(w) < 0:
            continue
        sign = (-1) ** sum(i > j for r, i in enumerate(p) for j in p[r + 1 :])
        val += sign * multiplicity(9, tuple(sorted(w, reverse=True)))
    return val


def vertical(s, t):
    return len(s) <= len(t) and all(
        b - a in (0, 1) for a, b in zip(s + (0,) * len(t), t)
    )


def run(table):
    rows = {tuple(q["t"]): q for q in table}
    sub = sorted(
        {
            tuple(i for i in t if i)
            for t in product(*(range(i + 1) for i in TARGET))
            if sum(t) >= 9 and all(i >= j for i, j in zip(t, t[1:]))
        },
        key=lambda w: (sum(w), w),
    )
    primitives = {}
    for t in sub:
        d = first(t)
        assert second(t) == d
        f = rows[t]["H"][9]
        old = sum(x for s, x in primitives.items() if vertical(s, t))
        if t != TARGET:
            assert f == rows[t]["stable"][9]
            primitives[t] = d - f - old
            assert primitives[t] >= 0
            print(t, d, f, old, primitives[t])
        else:
            assert (d, f, old) == (11, 9, 3)
            assert (
                d - old
                == rows[t]["stable"][9]
                == rows[t].get("products", rows[t]["stable"])[9]
                == 8
            )
            print(
                "SU(4)",
                t,
                "free",
                d,
                "relations at least",
                old,
                "stable",
                d - old,
                "full",
                f,
                "excess",
                f - d + old,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alternate", action="store_true")
    opts = parser.parse_args()
    if opts.alternate:
        raw = (MAIN / "checks/su4-excess-239.json").read_bytes()
    else:
        raw = gzip.decompress((MAIN / "data/su4.json.gz").read_bytes())
    run(json.loads(raw))
