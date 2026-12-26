"""Polarized checks of the two local cancellations, before specializing the section."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial

from action import coeffs0
from contraction import quickj
from section import clean, sign, shuf


def expand(left, block, right):
    # x_L = x+y, x_R = x-y. Average the spectator singles separately
    # on the two sides of the exterior packet. Positions are distinct.
    n = len(left) + len(right)
    v = left + right
    k = len(block)
    for to in product((0, 1), repeat=n):
        a = tuple(x for j, x in zip(to, v) if not j)
        b = tuple(x for j, x in zip(to, v) if j)
        t = F()
        for y in product((0, 1), repeat=n):
            minus = sum(y[len(left) :]) + sum(i * j for i, j in zip(to, y))
            t += F(sign(minus), k + sum(y))
        t /= 2 ** (n + 1) * factorial(len(left)) * factorial(len(right))
        for j, e in enumerate(block):
            w = block[:j] + block[j + 1 :]
            yield (
                a + (e,),
                w,
                b,
                t * sign(j) * factorial(len(a) + 1) * factorial(len(b)),
            )
            yield (
                a,
                w,
                b + (e,),
                -t * sign(j) * factorial(len(a)) * factorial(len(b) + 1),
            )


def wedge(left, block, right):
    for j, i in enumerate(left):
        yield left[:j] + left[j + 1 :], (i,) + block, right, F(1, len(left))
    for j, i in enumerate(right):
        yield left, (i,) + block, right[:j] + right[j + 1 :], F(-1, len(right))


def koszul(v):
    def key(a, h, b):
        return tuple(sorted(a)), tuple(sorted(h)), tuple(sorted(b))

    z = Counter({key(*v): -1})
    for f, g in [(expand, wedge), (wedge, expand)]:
        for a, h, b, c in f(*v):
            for r, q, s, d in g(a, h, b):
                z[key(r, q, s)] += c * d * shuf(q)
    assert not clean(z)


def ordered(v):
    # Do both cuts on every word. Keep the coefficient of the ordered
    # determinant slots (-3,-2,-1) in the three intervals.
    z = Counter()
    for a, h, b, c in expand(*v):
        c /= factorial(len(a)) * factorial(len(b))
        for p in permutations(a):
            for q in permutations(b):
                s = tuple((x,) for x in p) + (h,) + tuple((x,) for x in q)
                for j in range(1, len(s)):
                    if j <= len(p):
                        for (u, w), d in quickj(s[j:]).items():
                            z[tuple(sorted(s[:j])), u, w] += c * d
                    else:
                        for (u, w), d in quickj(s[:j]).items():
                            z[u, w, tuple(sorted(s[j:]))] -= c * d
    # Verify the full alternating tensor, including all zero coefficients.
    q = Counter()
    for (a, b, d), c in coeffs0(len(v[0]) + len(v[2]), len(v[0])).items():
        for p in permutations(v[1]):
            k = tuple(((x,),) + tuple((i,) for i in s) for x, s in zip(p, (a, b, d)))
            q[k] += c * shuf(p)
    assert clean(z) == clean(q)


def windows(v):
    # Keep the untouched word. The three deleted labels are contracted
    # with one common functional and hence determined by the complement.
    z = Counter()
    for j in range(len(v) - 3):
        for i in range(3):
            k = j + i
            z[v[:j] + (v[k],) + v[j + 4 :]] += 1
            z[v[:j] + (v[k + 1],) + v[j + 4 :]] -= 1
    return clean(z)


def lower():
    # The even-even input has at most five singles on an open path,
    # at most four on a circle. Use both orientations of the mixed end.
    for n in range(1, 6):
        v = tuple(range(n))
        for a, b in product(range(2), repeat=2):
            z = Counter()
            for j in range(1, n):
                for i in range(4):
                    if j == 3 and i == 3 - a:
                        z[v[j:]] += sign(i + a)
                    if n - j == 3 and i == b:
                        z[v[:j]] += sign(i + b)
            assert windows(v) == clean(z)
    v = tuple(range(4))
    z = Counter()
    for j in range(4):
        z.update(windows(v[j:] + v[:j]))
    assert not clean(z)


def check():
    lower()
    for n in range(5):
        for j in range(n + 1):
            v = (tuple(range(j)), (-3, -2, -1), tuple(range(j, n)))
            koszul(v)
            ordered(v)
    print(
        "lower paths through five singles, Koszul and two cuts on 15 polarized blocks"
    )


if __name__ == "__main__":
    check()
