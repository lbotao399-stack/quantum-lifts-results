"""The universal character for all first-label degrees, through transverse degree seven."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb

from flint import fmpz_poly

X = fmpz_poly([0, 1])


@cache
def denominator(w):
    if not w:
        return X**0
    return denominator(w - 1) * (1 - X ** (2 * w))


def hooks(weight, e):
    """Number of semistandard hooks with e boxes below the corner."""
    q = e - sum(max(0, m - 1) for m in weight[3:])
    a = sum(m > 0 for m in weight)
    return comb(a - 1, q) if 0 <= q < a else 0


@cache
def transitions(b):
    w = sum(b)
    rows = []
    for d in product(*(range(n + 1) for n in b)):
        h = sum(d)
        if not h:
            continue
        for e in range(h + 1):
            k = 2 + e - h
            i = max(k, 1 + (k + 1) % 2)
            assert i in (1, 2) and (i + h - e) % 2 == 0 and i + h - e >= 2
            c0 = hooks((0,) + d, e) if k <= 0 and not k % 2 else 0
            c1 = hooks((i,) + d, e)
            odd = (i + d[0] + d[1]) % 2
            if not c0 and not c1:
                continue
            for j in range(1, w // h + 1):
                left = tuple(x - j * y for x, y in zip(b, d))
                if min(left) < 0:
                    break
                m = 1 - X ** (2 * j)
                multiplier, rem = divmod(denominator(w), m * denominator(sum(left)))
                assert not rem
                p = h * (-1) ** (odd * (j - 1)) * (c0 * m + c1 * X ** (i * j))
                rows.append((left, j * e, p * multiplier))
    return rows


@cache
def numerators(b):
    w = sum(b)
    if not w:
        return (X**0,)
    a = [fmpz_poly() for _ in range(w + 1)]
    for left, e, p in transitions(b):
        for i, v in enumerate(numerators(left)):
            a[i + e] += p * v
    assert all(all(n % w == 0 for n in v) for v in a)
    return tuple(v // w for v in a)


def magnetic(b, c, k):
    """At (2r+6-b-c,b,c), J_R=k, strip the scalar partition series."""
    rows = [fmpz_poly() for _ in range(8)]
    for s in range(k, c + 1):
        t = (b - s, c - s, s + k, s - k)
        assert sum(t) == b + c
        for e, p in enumerate(numerators(t)):
            rows[e] += p * X ** (b + c + s)
    # Coefficient x^(2r+6) before, z^(r+3) here. Odd powers do not enter.
    return [fmpz_poly(list(p)[::2]) for p in rows]


@cache
def parts(n, k):
    if n < 0:
        return 0
    if n == 0:
        return 1
    if k == 0:
        return 0
    if k > n:
        return parts(n, n)
    return parts(n, k - 1) + parts(n - k, k)


@cache
def common(n, k):
    # Partition series from the pure first flavour, then the extra finite product.
    if n < 0:
        return 0
    if not k:
        return parts(n, n)
    return common(n, k - 1) + common(n - k, k)


@cache
def dimensions(r, b, c, k):
    return tuple(
        sum(int(a) * common(r + 3 - i, b + c) for i, a in enumerate(p))
        for p in magnetic(b, c, k)
    )


def direct(r, b, c, k):
    """Independent finite check by the full hook character and direct products."""
    from blocks import weights

    goals = [
        (2 * r + 6 - b - c - s, b - s, c - s, s + k, s - k) for s in range(k, c + 1)
    ]
    allowed = set()
    for w in goals:
        allowed.update(product(*(range(n + 1) for n in w)))
    d = Counter({(0,) * 6: 1})
    for y in range(2 * r + 6, 1, -2):
        for e in range(b + c + 1):
            if y + e > 2 * r + 6:
                break
            for w, n in weights((y,) + (1,) * e).items():
                if w not in allowed:
                    continue
                assert n == hooks(w, e)
                odd = sum(w[:3]) % 2
                for u, h in list(d.items()):
                    for j in range(1, (n if odd else 2 * r + 6) + 1):
                        v = tuple(x + j * z for x, z in zip(u, w))
                        if v not in allowed:
                            break
                        d[v + (u[-1] + j * e,)] += h * (
                            comb(n, j) if odd else comb(n + j - 1, j)
                        )
    return tuple(sum(d[w + (e,)] for w in goals) for e in range(8))
