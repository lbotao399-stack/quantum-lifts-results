"""Lost defining-index diagrams with one repeated scalar. Rational integer arithmetic."""

from collections import Counter
from itertools import product, permutations
from functools import cache
from math import factorial, prod


@cache
def parts(n, b=64):
    if not n:
        return ((),)
    return tuple((i,) + p for i in range(min(n, b), 0, -1) for p in parts(n - i, i))


def rows(n, l, paired, maxones):
    """Even rows or pairs of equal rows, size 2 n, height l."""
    if n < 0 or l < 0:
        return
    if not paired:
        for p in parts(n - l):
            if len(p) <= l:
                yield tuple(2 * i + 2 for i in p) + (2,) * (l - len(p))
        return
    if l % 2:
        return
    for ones in range(0, min(l, maxones) + 1, 2):
        for p in parts(n - l + ones // 2):
            if len(p) * 2 <= l - ones:
                yield (
                    tuple(2 + i for i in p for _ in range(2))
                    + (2,) * (l - ones - 2 * len(p))
                    + (1,) * ones
                )


def compact(t, u):
    # Removing empty skew rows leaves disconnected components independent.
    a = tuple((i, j) for i, j in zip(t, u + (0,) * (len(t) - len(u))) if i != j)
    return tuple(x for x, y in a), tuple(y for x, y in a if y)


@cache
def loss(g, r, c, b):
    # Shape t is lost in finite colour. u is the symmetric power of pure X.
    y = 2 * r + c
    m = Counter()
    for L in range(2 * r + 2, y + 1):
        for t in rows(y, L, g == "C", b):
            for j in range(max(0, L - (b if g == "C" else 2 * b)), L + 1):
                for u in rows(y - b, j, g == "B", 2 * b):
                    if all(i >= k for i, k in zip(t, u)):
                        m[compact(t, u)] += 1
    return m


@cache
def skew(t, u, v):
    # Murnaghan--Nakayama with the sign from moving the shortened row.
    if not v:
        return int(t == u)
    ans = 0
    for i in range(len(t)):
        a = list(t)
        a[i] -= v[0]
        j = i
        while j + 1 < len(a) and a[j] + 1 < a[j + 1]:
            a[j], a[j + 1] = a[j + 1] - 1, a[j] + 1
            j += 1
        if a[j] < 0 or (j + 1 < len(a) and a[j] < a[j + 1]):
            continue
        if any(k > h for k, h in zip(u, a)):
            continue
        while a and a[-1] == 0:
            a.pop()
        ans += (-1) ** (j - i) * skew(*compact(tuple(a), u), v[1:])
    return ans


@cache
def expand(g, c):
    # A letter cycle has two equal endpoint cycles or one twice as long.
    if not c:
        return {(): 1}
    ans = Counter()
    i = c[0]
    for t, v in expand(g, c[1:]).items():
        ans[tuple(sorted(t + (i, i), reverse=True))] += v
        ans[tuple(sorted(t + (2 * i,), reverse=True))] += v * (1 if g == "C" else -1)
    return ans


@cache
def trace(g, r, c, cyc):
    assert sum(cyc) <= 6
    a = loss(g, r, c, sum(cyc))
    v = sum(
        x * n * skew(t, u, k)
        for k, x in expand(g, cyc).items()
        for (t, u), n in a.items()
    )
    assert not v % 2 ** len(cyc)
    return v // 2 ** len(cyc)


@cache
def sympow(h):
    if not h:
        return {(): 1}
    z = Counter()
    a = abs(h[0])
    for k in parts(a):
        n = (
            (-1 if h[0] < 0 else 1) ** (a - len(k))
            * factorial(a)
            // prod(j**b * factorial(b) for j, b in Counter(k).items())
        )
        for v, x in sympow(h[1:]).items():
            z[tuple(sorted(k + v, reverse=True))] += n * x
    return z


@cache
def multiplicity(g, r, c, h):
    ans = sum(n * trace(g, r, c, k) for k, n in sympow(h).items())
    d = prod(factorial(abs(i)) for i in h)
    assert ans >= 0 and ans % d == 0
    return ans // d


@cache
def species(w, y, dots):
    """Divide the fixed slots among nonempty letters other than X."""
    if min(w) < 0 or y < 0 or y > sum(w) or sum(w[1:]) < sum(w) - y:
        return Counter()
    weights = tuple(
        range(min(v, 1) + 1) if i < 3 or not dots else range(v + 1)
        for i, v in enumerate(w)
    )
    letters = [t for t in product(*weights) if any(t[1:]) and sum(t) - 1 <= sum(w) - y]
    a = Counter()

    def rec(q, L, i, h):
        if not any(q[1:]):
            if q[0] == L:
                a[tuple(sorted(h))] += 1
            return
        for j in range(i, len(letters)):
            t = letters[j]
            d = q
            parity = (sum(t[:3]) if dots else sum(t)) % 2
            for count in range(1, L + 1):
                d = tuple(x - m for x, m in zip(d, t))
                if min(d) < 0 or sum(d) < L - count:
                    break
                rec(d, L - count, j + 1, h + (count if parity else -count,))

    rec(w, y, 0, ())
    return a


@cache
def contents(w, y, dots=True, highest=True):
    z = Counter()
    if not highest:
        return species(w, y, dots)
    groups = [range(3), range(3, 5)] if dots else [range(len(w))]
    for p in product(*(permutations(g) for g in groups)):
        f = sum(p, ())
        s = (-1) ** sum(x > y for i, x in enumerate(f) for y in f[i + 1 :])
        v = tuple(x + f[i] - i for i, x in enumerate(w))
        for h, n in species(v, y, dots).items():
            z[h] += n * s
    return z


def dimension(g, r, c, w, dots=True, highest=True):
    return sum(
        n * multiplicity(g, r, c, h)
        for h, n in contents(w, 2 * r + c, dots, highest).items()
        if n
    )


def compact_weights(r, s):
    return (2 * r - s, 3 - s, 3 - s, s, s)


EXPECTED = {
    "B": ((16, 130, 309, 246, 61), (168, 517, 583, 189), (100, 150, 61), (3, 1)),
    "C": ((16, 132, 315, 248, 61), (172, 529, 597, 193), (105, 156, 63), (4, 1)),
}


def table(g, r):
    return tuple(
        tuple(dimension(g, r, c, compact_weights(r, s)) for c in range(2, 7 - s))
        for s in range(4)
    )


def check():
    for g, expected in EXPECTED.items():
        for r in range(5, 34):
            assert table(g, r) == expected
        print(g, "5 through 33", expected)
        for b in range(7):
            for c in range(2, 7):
                assert loss(g, 32, c, b) == loss(g, 33, c, b)
        print(g, "terminal equality of all 35 skew inventories")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
