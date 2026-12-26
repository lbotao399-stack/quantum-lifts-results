"""Tensor homotopy for one double, followed by projection of the cut."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb
from fractions import Fraction as F
from section import add, B, sign, clean, excess


@cache
def quickj(v):
    z = Counter()
    for t, m in [(v, 1), (v[::-1], -1)]:
        (j,) = [i for i, w in enumerate(t) if len(w) == 2]
        n = len(t) + 1
        for step in range(j + 1):
            u = t[step:j] + t[j + 1 :]
            for p in range(len(u) + 1):
                g = F((n - j - 1) * m, 2 * (n - step) * comb(n - step - 1, p))
                for ix in combinations(range(len(u)), p):
                    left = t[:step] + tuple(u[i] for i in ix)
                    right = tuple(w for i, w in enumerate(u) if i not in ix)
                    for h in (0, 1):
                        a, b = (
                            tuple(sorted(left + ((t[j][h],),))),
                            tuple(sorted(right + ((t[j][1 - h],),))),
                        )
                        z[(a, b) if m == 1 else (b, a)] += g * sign(h)
    return clean(z)


@cache
def quick(a, v, b):
    z = Counter()
    for (step, r), c in quickj(v).items():
        for k in range(4):
            add(z, ((a, step, k), (3 - k, r, b)), c * sign(k))
    return clean(z)


def applyJ(A):
    z = Counter()
    for w, c in A.items():
        (i,) = [k for k, v in enumerate(w) if excess(v[1])]
        f = w[i]
        assert f[0] >= 0
        rest = tuple(
            (a, tuple(sorted(u)), b) for k, (a, u, b) in enumerate(w) if k != i
        )
        # pass to front for applying an even operator, then leave in front
        d = sign(B.parity(f) * sum(B.parity(r) for r in w[:i]))
        for v, h in quick(*f).items():
            add(z, v + rest, c * d * h)
    return clean(z)


def telescoping(last=7):
    # H mu = 1 - Sym, followed by each possible cut of a tensor with distinct slots.
    for n in range(2, last + 1):
        w = tuple((i,) for i in range(n))
        R = Counter()
        for i in range(n - 1):
            R.update(quickj(w[:i] + (w[i] + w[i + 1],) + w[i + 2 :]))
        for i in range(1, n):
            R[w[:i], w[i:]] -= 1
            for a in combinations(w, i):
                R[a, tuple(t for t in w if t not in a)] += F(1, comb(n, i))
        assert not clean(R)
    print(f"bar contraction through { {7: 'seven', 8: 'eight'}[last] } singles")
