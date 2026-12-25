"""The three-dimensional flavour representation has eigenvalues z,1,z^-1.

Use paired magnetic weights on one side and binary invariants on the other.
"""

from fractions import Fraction as F
from functools import cache
from math import gcd

# Count nonidentity rotations by order. Fivefold rotations comprise two
# equally sized angle classes, included together.
ROTATIONS = {"T": {2: 3, 3: 8}, "O": {2: 9, 3: 8, 4: 6}, "I": {2: 15, 3: 20, 5: 24}}
KLEIN = {"T": (6, 8, 12), "O": (8, 12, 18), "I": (12, 20, 30)}
GROUPS = (
    [("C", m) for m in range(1, 19)]
    + [("D", m) for m in range(2, 19)]
    + [("2D", m) for m in range(2, 10)]
    + [(prefix + s, 0) for prefix in ("", "2") for s in ("T", "O", "I")]
)


def tag(g):
    s, n = g
    return f"{s}_{n}" if n else s


def rotation(g):
    return g[0] not in ("C", "2D", "2T", "2O", "2I")


@cache
def eigen(g, k):
    """Reynolds average on symmetric weight lists at magnetic exponent k."""
    s, n = g
    if s == "C":
        return F(int(k % n == 0))
    if s.startswith("2"):
        if k % 2:
            return F(0)
        s = s[1:]
        k //= 2
    if s == "D":
        return F(int(k % n == 0) + (-1) ** abs(k), 2)
    a = ROTATIONS[s]
    # Ramanujan sums divided by phi(order) on each rotation orbit.
    total = F(1)
    for order, count in a.items():
        d = order // gcd(order, k)
        total += count * {1: F(1), 2: F(-1), 3: F(-1, 2), 4: F(0), 5: F(-1, 4)}[d]
    return total / (1 + sum(a.values()))


@cache
def fixed_binary(g, k):
    """Coefficient at k of the two-variable invariant Hilbert series."""
    s, n = g
    if s == "C":
        a, b, h = 2, n, n
    elif n:
        a, b, h = 4, 2 * n, 2 * n + 2
    else:
        a, b, h = KLEIN[s[-1]]
    return sum(1 for r in (k, k - h) for i in range(0, r + 1, a) if (r - i) % b == 0)


@cache
def weights(g):
    # A spin-j multiplet of SO(3) pulls back to Sym^(2j) of the doublet.
    step = 1 if rotation(g) else 2
    numbers = []
    for j in range(18):
        r = 2 * j if step == 1 else j
        k = fixed_binary(g, r)
        v = sum(eigen(g, i) for i in range(-j, j + 1, step))
        assert v == k, (g, j, k, v)
        numbers.append(k)
    return tuple(numbers)


@cache
def principal(p, q):
    """Weyl formula at z,1,z^-1 for SU(3) highest labels p,q."""
    n = p + q
    w = [1] + [0] * (2 * n + 6)
    for d in (p + 1, q + 1, n + 2):
        for i in range(len(w) - 1, d - 1, -1):
            w[i] -= w[i - d]
    for d in (1, 1, 2):
        for i in range(d, len(w)):
            w[i] += w[i - d]
    assert not any(w[2 * n + 1 :])
    w = w[: 2 * n + 1]
    assert w == w[::-1] and 2 * sum(w) == (p + 1) * (q + 1) * (p + q + 2)
    return tuple(w[n:])


@cache
def fixed(g, p, q):
    w = principal(p, q)
    b = weights(g)
    step = 1 if rotation(g) else 2
    count = 0
    for j, k in enumerate(w):
        k -= w[j + step] if j + step < len(w) else 0
        assert k >= 0
        count += k * b[j]
    assert count >= 0
    return count


if __name__ == "__main__":
    for g in GROUPS:
        print(tag(g), *weights(g))
