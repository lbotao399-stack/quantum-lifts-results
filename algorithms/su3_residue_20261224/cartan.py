"""Commuting diagonal letters, quadratic products and the ten lowering images."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
from walls import words, label  # noqa: E402


# Low three bits are the exterior flavour subset. The two other digits
# are divided derivative orders. Only 0,1 of each is needed here.
def mask(t):
    i, j, k, p, q = t
    return i + 2 * j + 4 * k + 8 * p + 32 * q


@cache
def slots(t):
    return t & 1, (t >> 1) & 1, (t >> 2) & 1, (t >> 3) & 3, (t >> 5) & 3


@cache
def parity(t):
    return int((t & 7).bit_count() % 2 == 0)


def charge(w):
    return tuple(map(sum, zip(*(slots(t) for t in w)))) if w else (0,) * 5


@cache
def normalize(w):
    seen = set()
    sign = 1
    for t in w:
        if parity(t):
            if t in seen:
                return None, 0
            sign *= (-1) ** sum(j > t for j in seen)
            seen.add(t)
    return tuple(sorted(w)), sign


def plus(A, B, m=1):
    c = Counter(A)
    for k, v in B.items():
        c[k] += m * v
    return {w: x for w, x in c.items() if x}


def mul(A, B):
    c = Counter()
    for w, x in A.items():
        for v, y in B.items():
            k, s = normalize(w + v)
            if s:
                c[k] += x * y * s
    return {w: x for w, x in c.items() if x}


def trans(A, a, b=None):
    """Append a on the right, optionally contracting flavour b first."""
    out = Counter()
    for w, val in A.items():
        sign = 1
        for j, t in enumerate(w):
            u = t
            c = sign * val
            if b is not None:
                assert b in (1, 2, 4)
                if u & b:
                    u -= b
                    c *= (-1) ** ((u & 7) // b).bit_count()
                else:
                    c = 0
            if a <= 4:
                if u & a:
                    c = 0
                else:
                    c *= (-1) ** ((u & 7) // a).bit_count()
                    u += a
            else:
                u += a
                c *= u // a % 4
            if c:
                k, s = normalize(w[:j] + (u,) + w[j + 1 :])
                if s:
                    out[k] += s * c
            if (int(a <= 4) + int(b is not None)) % 2 and parity(t):
                sign = -sign
    return {w: x for w, x in out.items() if x}


def trace2():
    for w in combinations_with_replacement((1, 2, 4, 8, 32), 2):
        k, s = normalize(w)
        if not s:
            continue
        for flags in product((0, 1), repeat=5):
            if (8 in w and flags[3]) or (32 in w and flags[4]):
                continue
            p = {k: s}
            for t, flag in zip((1, 2, 4, 8, 32), flags, strict=True):
                if flag:
                    p = trans(p, t)
            if p:
                yield p


@cache
def order(w):
    return (
        len(w) - w.count(1),
        sum(t >= 8 and ((t & 7).bit_count() == 2 or t >= 40) for t in w),
        -sum(t in (2, 4, 8, 32) for t in w),
        -sum(t in (8, 32) for t in w),
        w,
    )


def eliminate(polynomials, key):
    piv = {}
    for x in polynomials:
        while x:
            w = min(x, key=key)
            if w not in piv:
                piv[w] = {v: Fraction(n, x[w]) for v, n in x.items()}
                break
            x = plus(x, piv[w], -x[w])
    return piv


def leading_pairs():
    first = eliminate(trace2(), lambda w: w)
    second = eliminate(first.values(), order)
    out = {}
    for w, p in second.items():
        assert all(n.denominator == 1 and charge(v) == charge(w) for v, n in p.items())
        out[w] = {v: int(n) for v, n in p.items()}
    assert len(out) == 97
    return out


PIVOTS = leading_pairs()


@cache
def pair(w):
    """Use one exact product for each word with a perfect pairing."""
    if not w:
        return {(): 1}
    s = w[-1]
    for j, t in enumerate(w[:-1]):
        if j and w[j - 1] == t:
            continue
        y = (t, s)
        if y not in PIVOTS:
            continue
        rest = pair(w[:j] + w[j + 1 : -1])
        if not rest:
            continue
        x = mul(PIVOTS[y], rest)
        assert min(x, key=order) == w and abs(x[w]) == 1
        return {z: n * x[w] for z, n in x.items()}
    return {}


def lists(B):
    assert B in (8, 9)
    Y = 3 * B - 2
    for v in words(1, 3):
        w = tuple(map(mask, v)) + (7,) * (B - 8)
        word = tuple(sorted(w + (1,) * (Y - len(w))))
        assert len(word) == Y and charge(word) == (3 * B - 5, B - 1, B - 1, 1, 1)
        yield word


def symmetric(k):
    # Same Cartan component of the two dotted first scalars.
    return any(9 in w and 33 in w for w in k)


def rows(w):
    """Reflection-invariant monomials with the exterior reordering sign."""
    c = Counter(w)
    det = tuple(t for t, i in c.items() if parity(t) and i == 2)
    letters = sorted([t for t in c if t not in det], key=lambda t: (t != 1, -c[t], t))
    assert letters[0] == 1
    dims = tuple(c[t] for t in letters)
    width = prod(x + 1 for x in dims[1:])
    raw = []
    for j, counts in enumerate(product(*(range(d + 1) for d in dims))):
        if (sum(counts) + len(det)) % 2:
            continue
        cen = tuple(
            sorted(
                det
                + tuple(
                    t
                    for t, idx in zip(letters, counts, strict=True)
                    for _ in range(c[t] - idx)
                )
            )
        )
        sm = tuple(
            sorted(
                det
                + tuple(
                    t
                    for t, idx in zip(letters, counts, strict=True)
                    for _ in range(idx)
                )
            )
        )
        odd = tuple(z for t in det for z in ((0, t), (1, t))) + tuple(
            (int(v >= c[t] - idx), t)
            for t, idx in zip(letters, counts, strict=True)
            if parity(t)
            for v in range(c[t])
        )
        sign = (-1) ** sum(a > b for a, b in combinations(odd, 2))
        assert len(sm) % 2 == 0
        raw.append(((cen, sm), sign, counts[0], j % width))
    return raw, dims


def act(A, a, b=None):
    out = Counter()
    for (cen, sm), i in A.items():
        for x, s in trans({cen: 1}, a, b).items():
            out[x, sm] += i * s
        sg = (-1) ** ((int(a <= 4) + int(b is not None)) * sum(map(parity, cen)))
        for x, s in trans({sm: 1}, a, b).items():
            out[cen, x] += i * s * sg
    return {k: x for k, x in out.items() if x}


def multiply(A, B):
    out = Counter()
    for (c, s), i in A.items():
        for (d, t), j in B.items():
            C, x = normalize(c + d)
            S, y = normalize(s + t)
            if x * y:
                out[C, S] += (
                    x * y * (-1) ** (sum(map(parity, d)) * sum(map(parity, s))) * i * j
                )
    return {k: x for k, x in out.items() if x}


D = act(act({((1,) * 3, ()): -2, ((1,), (1, 1)): 2}, 2), 4)


def generators():
    """Output letter, input flavour and preimage. Fill spare slots with x1."""
    num = {label(slots(j)): j for j in range(1, 48) if j % 32 < 16}

    def word(z, n):
        w = tuple(num[y] for y in z.split())
        assert n >= len(w)
        return tuple(sorted((1,) * (n - len(w)) + w))

    def make(a, b, c, s, central=10):
        return a, b, {(word(c, central), word(s, 22 - central)): 1}

    for b, t in [(4, "3"), (2, "2")]:
        for a, y in [(8, "1-"), (32, "1+")]:
            yield make(a, b, t + " 12 13 23", "12 13 23 123 123 123 " + y)
    yield make(4, 2, "2 2 12 13 1-", "12 13 23 123 123 123 1+")
    yield make(2, 1, "12 3 13 1-", "12 13 23 123 123 123 1+")
    yield make(4, 1, "2 12 13 1-", "12 13 23 123 123 123 1+")
    yield make(2, 1, "12 3 13 123 123 123 1+", "12 13 23 1-", 18)
    yield make(4, 1, "12 13 23", "12 13 23 123 123 12+ 1-")
    yield make(4, 1, "12 13 23", "12 13 23 123 123 1+ 12-")


def clear():
    pair.cache_clear()
    order.cache_clear()
    normalize.cache_clear()
