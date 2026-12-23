"""Diagonal of the equal-pair projection on the canonical path."""

from functools import cache
from fractions import Fraction as F
from collections import defaultdict
from math import factorial


def cross(w, i):
    v = tuple(x for y in w for x in [y, y])
    weights = {v: F(1)}
    for a in [1, 0, 2, 1]:
        j = 2 * i + a
        result = defaultdict(F)
        for u, x in weights.items():
            k, l = u[j : j + 2]
            h = u[:j]
            q = F(1, h.count(l) - l - h.count(k) + k + (k == l))
            result[u] += x * q
            if abs(q) != 1:
                result[h + (l, k) + u[j + 2 :]] += x * (1 - q)
        weights = result
    return weights[v]


@cache
def coeff(r):
    v = tuple(i for i, a in enumerate(r) for j in range((ord(a) - 64) // 2))
    a = {v: F(1)}
    queue = [v]
    for w in queue:
        for j, (k, l) in enumerate(zip(w, w[1:])):
            if k >= l or w[:j].count(l - 1) <= w[:j].count(l):
                continue
            u = w[:j] + (l, k) + w[j + 2 :]
            h = a[w] * (1 - cross(w, j)) / (1 - cross(u, j))
            if u in a:
                assert h == a[u]
            else:
                a[u] = h
                queue.append(u)
    return 1 / sum(a.values())


def factor(s, n):
    m = sum(ord(c) - 64 for c in s) // 2
    return coeff(s) * factorial(m) * (-2) ** m * (-4) ** (n - 1)
