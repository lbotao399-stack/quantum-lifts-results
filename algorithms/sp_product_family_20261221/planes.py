"""Dimensions of all plane identities before cyclic homology."""

from itertools import product
from collections import Counter
from functools import cache
import skew


@cache
def alphabet(w, e):
    a = []
    for t in product(
        *(range(min(x, 1) + 1) if i < 3 else range(x + 1) for i, x in enumerate(w))
    ):
        if 0 < sum(t) <= 1 + e:
            a.append(t)
    return sorted(a)


@cache
def monomial(w, k, e):
    basis = alphabet(w, e)
    a = Counter()

    def grow(t, n, depth, j):
        if not n:
            a[t] += 1
            return
        for i in range(j, len(basis)):
            u = basis[i]
            if sum(u) - 1 > depth:
                continue
            z = tuple(x + y for x, y in zip(t, u))
            if any(x > y for x, y in zip(z, w)):
                continue
            grow(z, n - 1, depth + 1 - sum(u), i + (1 - sum(u[:3]) % 2))

    grow((0,) * 5, k, e, 0)
    return a


@cache
def quad(w, n):
    if not n:
        return int(not any(w))
    e = sum(w) - 2 * n
    if e < 0 or min(w) < 0:
        return 0
    ans = 0
    for v, c in monomial(w, 2, e).items():
        for k in range(1, n + 1):
            z = tuple(i - k * j for i, j in zip(w, v))
            if min(z) < 0:
                break
            ans += (-1) ** ((k - 1) * sum(v[:3])) * c * quad(z, n - k)
    assert not ans % n
    return ans // n


def lost(w, r, c):
    e = sum(w) - 2 * r - c
    ans = quad(w, r + c // 2)
    if c == 4:
        ans += sum(
            n * quad(tuple(i - j for i, j in zip(w, t)), r)
            for t, n in monomial(w, 4, e).items()
        )
    return ans


def kernel(r, s):
    w = skew.compact_weights(r, s)
    a = Counter({w: 1})
    for i, j in [(0, 1), (0, 2), (1, 2), (3, 4)]:
        for z, n in list(a.items()):
            if z[j]:
                v = list(z)
                v[i] += 1
                v[j] -= 1
                a[tuple(v)] -= n
    return sum(n * lost(z, r, 4 if s < 2 else 2) for z, n in a.items() if n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for r in range(4, 8):
        dims = [kernel(r, s) for s in range(4)]
        print("rank", r, "more than r factors", dims)
        assert dims == ([50, 84, 105, 4] if r == 4 else [52, 88, 105, 4])
