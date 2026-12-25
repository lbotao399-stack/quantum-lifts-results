"""Exact baryon current mode tests on neutral jets, including polynomial logarithms."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import factorial, prod


@cache
def partitions(k, bound):
    if k == 0:
        return ((),)
    return tuple(
        (j,) + tail
        for j in range(min(k, bound), 0, -1)
        for tail in partitions(k - j, j)
    )


def neutral(d, k):
    def padded(e):
        for u in partitions(e, e):
            if len(u) <= d:
                yield u + (0,) * (d - len(u))

    for i in range(k + 1):
        for left in padded(i):
            for right in padded(k - i):
                yield left, right


def image(word, r):
    """Unscaled by the common charge N. Jets are divided derivatives."""
    ans = Counter()
    for side in (0, 1):
        for i, x in enumerate(word[side]):
            if x < r:
                continue
            z = list(word[side])
            z[i] -= r
            z = tuple(sorted(z, reverse=True))
            key = (word[0], z) if side else (z, word[1])
            ans[key] += (-1) ** side
    return {w: c for w, c in ans.items() if c}


def kernel(d, k):
    from flint import fmpz_mat

    keys = list(neutral(d, k))
    rows = []
    for r in range(1, k + 1):
        cols = [image(w, r) for w in keys]
        rows.extend([y.get(x, 0) for y in cols] for x in neutral(d, k - r))
        if r == 1:
            first = len(keys) - fmpz_mat(rows).rank()
    dim = len(keys) - fmpz_mat(rows).rank()
    # At bidegree d,d the determinant jets are all degree-d monomials.
    assert dim == len(partitions(k, d))
    return first, dim


def difference(s):
    """Taylor logarithm with denominators cleared in every monomial."""
    zero = (0,) * s
    out = {}
    for part in partitions(s, s):
        m = len(part)
        c = Fraction(
            (-1) ** (m + 1) * factorial(m - 1),
            prod(factorial(v) for v in Counter(part).values()),
        )
        k = part + (0,) * (s - m)
        out[k, zero] = c
        out[zero, k] = -c
    return out


def log_test(s):
    f = difference(s)
    assert all(len(a) == len(b) == s and sum(a) + sum(b) == s for a, b in f)
    for r in range(s + 1):
        ans = Counter()
        for word, x in f.items():
            for key, c in image(word, r).items():
                ans[key] += c * x
        actual = {w: x for w, x in ans.items() if x}
        assert actual == ({((0,) * s, (0,) * s): 2} if s == r else {})
    return len(f)


def run():
    for d in range(1, 6):
        values = [kernel(d, k) for k in range(1, 9)]
        print("Powers", d, "kernel of one mode then of all modes", values)
    words = [log_test(s) for s in range(1, 19)]
    print("Only the specified current mode acts. Polynomial lengths", words)


if __name__ == "__main__":
    run()
