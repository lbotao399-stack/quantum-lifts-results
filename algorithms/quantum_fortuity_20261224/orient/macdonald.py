"""Macdonald multiplicities from each component of the orthogonal gauge group."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tower.schur_index import convolve, flavour, fold, pair, sift, times  # noqa: E402


def weights(n, reflection):
    """Vector eigenvalues as (torus weight, sign)."""
    rank = (n - 1) // 2 if reflection else n // 2
    elements = [
        (tuple(x * int(i == j) for j in range(rank)), 1)
        for i in range(rank)
        for x in (-1, 1)
    ]
    if n % 2 == 1:
        elements.append(((0,) * rank, 1))
        if reflection:
            elements = [(w, -s) for w, s in elements]
    elif reflection:
        elements.extend([((0,) * rank, 1), ((0,) * rank, -1)])
    assert len(elements) == n
    return elements


def denominator(n, reflection):
    # B_l, D_l or C_{l-1} on the component with one fixed positive and negative eigenvalue.
    rank = len(weights(n, reflection)[0][0])
    rho = tuple(n - 2 * i - 2 for i in range(rank))
    for w in permutations(rho):
        odd = sum(x < y for k, x in enumerate(w) for y in w[k + 1 :])
        for signs in product((1, -1), repeat=rank):
            if not reflection and n % 2 == 0 and prod(signs) < 0:
                continue
            yield (
                tuple((x - s * y) // 2 for x, y, s in zip(rho, w, signs, strict=True)),
                (-1) ** odd * prod(signs),
            )


@cache
def symmetric(n, reflection, k):
    """Traces on symmetric powers of the vector, allowing negative eigenvalues."""
    w = weights(n, reflection)
    z = [Counter() for i in range(k + 1)]
    z[0][(0,) * len(w[0][0])] = 1
    for u, s in w:
        for j in range(1, k + 1):
            for v, x in z[j - 1].items():
                z[j][times(u, v)] += s * x
    if not reflection:
        assert sum(z[k].values()) == comb(n + k - 1, k)
    return sift(z[k])


@cache
def multiplicity(n, reflection, parts, w):
    if not parts:
        return int(not any(w))
    if sum(parts) < sum(w):
        return 0
    return sum(
        c * multiplicity(n, reflection, parts[1:], fold(times(w, x)))
        for x, c in symmetric(n, reflection, parts[0]).items()
    )


def vector(n, reflection, limit):
    w = weights(n, reflection)
    adj = [(times(x, y), s * t) for (x, s), (y, t) in combinations(w, 2)]
    assert len(adj) == comb(n, 2)
    out = [Counter() for d in range(limit + 1)]
    out[0][0, (0,) * len(w[0][0])] = 1
    for j in range(1, limit + 1):
        for b in (0, 1):  # number of t factors in this gaugino
            for a, s in adj:
                for d in range(limit, j - 1, -1):
                    for (k, u), x in out[d - j].items():
                        if x:
                            out[d][k + b, times(u, a)] -= s * x
    reduced = [Counter() for d in range(limit + 1)]
    den = list(denominator(n, reflection))
    for d, terms in enumerate(out):
        for (k, u), x in terms.items():
            if x:
                for v, sign in den:
                    reduced[d][k, fold(times(u, v))] += x * sign
    return [sift(t) for t in reduced]


@cache
def matter(m, p, extra):
    # 2h = mp + 2 extra. Flavour projection at a fixed number of boxes.
    twice = m * p + 2 * extra
    ans = Counter()
    for w, c in flavour(m, Fraction(twice, 2), p).items():
        d = twice - sum(w)
        assert d >= 0 and d % 2 == 0
        terms = {(0, ()): 1}
        for t in w:
            terms = convolve(terms, pair(t, d), d)
        for (z, parts), u in terms.items():
            assert d >= z and z % 2 == 0
            ans[(d - z) // 2, parts] += c * u
    return sift(ans)


def coefficient(n, p, extra, reflection):
    m = n - 2
    vec = vector(n, reflection, extra)
    value = Counter()
    for (d, parts), x in matter(m, p, extra).items():
        assert 0 <= d <= extra
        for (k, w), c in vec[d].items():
            q = (m * p + 2 * extra - sum(parts)) // 2 - k
            assert 0 <= q <= extra
            value[q] += x * c * multiplicity(n, reflection, parts, w)
    return tuple(value[i] for i in range(extra + 1))


def check():
    expected = {
        1: ((0,), (-1, -1)),
        2: ((1,), (0, 1), (0, 2, 2), (0, 1, 5, 4)),
    }
    for n in (5, 6, 7):
        for p in (1, 2):
            for d in range(p * (p + 1) // 2 + 1):
                s = coefficient(n, p, d, False)
                t = coefficient(n, p, d, True)
                assert s == expected[p][d]
                assert t == tuple((-1) ** p * x for x in s)
                assert all((x - y) % 2 == 0 for x, y in zip(s, t, strict=True))
                print(
                    n,
                    p,
                    d,
                    "SO",
                    s,
                    "reflection",
                    t,
                    "O",
                    tuple((x + y) // 2 for x, y in zip(s, t, strict=True)),
                    flush=True,
                )
        multiplicity.cache_clear()


if __name__ == "__main__":
    check()
