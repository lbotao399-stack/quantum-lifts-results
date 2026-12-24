"""Level 22. Trace coinvariants, independent character counts and finite identities."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, permutations, product

from leigh import deg, ferm, normal, odd
from traces18 import divide, arrangements, flip, project, reverse
from twined import colour, centralizer, partitions

SWAP = (0, 2, 1, 3, 5, 4, 6, 7)
PHASE = (2, 0, 0)


@cache
def projection(v, p, sign=1):
    """Negative charge conjugation, flip parity (-1)^p and the chosen Y,Z parity."""
    u, s = project(v, -1, (-1) ** p)
    if not s:
        return None, 0
    w, t = normal(tuple(tuple((SWAP[i], g, h) for i, g, h in a) for a in u))
    w, e = project(w, -1, (-1) ** p)
    assert e
    t *= sign
    if u == w and t * e == -1:
        return None, 0
    return (u, s) if u <= w else (w, s * t * e)


def project_column(c, p, sign=1):
    z = Counter()
    for k, x in c.items():
        w, s = projection(k, p, sign)
        if s:
            z[w] += s * x
    return {w: x for w, x in z.items() if x}


def clear():
    import leigh
    import triangle

    for fn in (
        raw,
        projection,
        project,
        flip,
        reverse,
        odd,
        triangle.one,
        leigh.cyclic,
        triangle.wire,
        antisym,
    ):
        fn.cache_clear()


@cache
def raw(u):
    """Permutations up to rotations and permutations of cycles, before odd signs."""
    if not u:
        return {()}
    t = u[-1:]
    out = set()
    for v in raw(u[:-1]):
        out.add(tuple(sorted(v + (t,))))
        for i, tr in enumerate(v):
            for j in range(len(tr)):
                ts = tr[:j] + t + tr[j:]
                a = min(ts[k:] + ts[:k] for k in range(len(ts)))
                out.add(tuple(sorted(v[:i] + (a,) + v[i + 1 :])))
    return out


def words(u):
    for t in raw(u):
        if any(len(x) < 2 for x in t):
            continue
        v, e = normal(t)
        if e:
            yield v


def types(p, length, phase=PHASE):
    """Undifferentiated letter multisets, taking one of each Y,Z exchange pair."""
    for ghosts in range(2 * p + 1):
        for a in combinations_with_replacement(range(7), length - ghosts):
            if sum(deg[i] for i in a) != 11 - 3 * p:
                continue
            if (
                tuple(
                    sum(deg[i] for i in a if i < 6 and i % 3 == k) % 3 for k in range(3)
                )
                != phase
            ):
                continue
            if sorted(SWAP[i] for i in a) >= list(a):
                yield a + (7,) * ghosts


def jets(a, p):
    spots = range(len(a))
    v = set()
    for plus in combinations_with_replacement(spots, p):
        for minus in combinations_with_replacement(spots, p):
            if any(a[i] == 7 and i not in plus + minus for i in spots):
                continue
            v.add(
                tuple(
                    sorted((z, plus.count(i), minus.count(i)) for i, z in enumerate(a))
                )
            )
    return sorted(v)


def groups(p, length, sign=1, *, phase=PHASE):
    for a in types(p, length, phase):
        vs = set()
        for t in jets(a, p):
            for u in words(t):
                k, e = projection(u, p, sign)
                if e:
                    vs.add(k)
            raw.cache_clear()
        yield sorted(vs)


@cache
def term(k, tr, swap, dot):
    """Trace of the symmetry around one permutation cycle, with the exterior sign."""
    out = Counter()
    for i in range(8):
        if swap and k % 2 and i in (1, 2, 4, 5):
            continue
        sign = (-1) ** ((k - 1) * ferm[i] + k * tr * (i >= 6))
        r = deg[i]
        c = [0] * 3
        if i < 6:
            if swap and i % 3:
                c[1] = c[2] = r * k // 2
            else:
                c[i % 3] = r * k
        for g, h in product(range(7), repeat=2):
            if dot and k % 2 and g != h:
                continue
            if i == 7 and g + h == 0:
                continue
            a, b = (k * g, k * h) if not dot else (k * (g + h) // 2,) * 2
            if max(a, b) <= 3 and 2 * k * r + 3 * (a + b) <= 22:
                out[k * r, a, b, tuple(x % 3 for x in c)] += sign
    return out


@cache
def char(y, tr, swap, dot):
    if not y:
        return {(0, 0, 0, (0, 0, 0)): 1}
    a = char(y[1:], tr, swap, dot)
    z = term(y[0], tr, swap, dot)
    ans = Counter()
    for (r, g, h, u), x in a.items():
        for (s, i, j, v), w in z.items():
            if g + i <= 3 and h + j <= 3 and 2 * (r + s) + 3 * (g + h + i + j) <= 22:
                ans[
                    r + s,
                    g + i,
                    h + j,
                    tuple((a + b) % 3 for a, b in zip(u, v, strict=True)),
                ] += x * w
    return ans


def count(length, p, n, sign=1, *, phase=PHASE):
    r = Fraction(0)
    for y in partitions(length, length):
        for t, s, d in product(range(2), repeat=3):
            a = char(y, t, s, d).get((11 - 3 * p, p, p, phase), 0)
            r += Fraction(
                a * sign**s * (-1) ** (t + p * d) * colour(y, n, t), 8 * centralizer(y)
            )
    assert r.denominator == 1
    return int(r)


@cache
def antisym(blocks):
    """Alternating colour sum. Either trace the first block or attach it to one successor."""
    if not blocks:
        return {(): 1}
    if any(a == b and odd(a) for a, b in zip(blocks, blocks[1:])):
        return {}
    first = blocks[0]
    rest = blocks[1:]
    result = Counter()
    if len(first) > 1:
        for w, c in antisym(rest).items():
            k, s = normal((first,) + w)
            if s:
                result[k] += c * s
    sig = -1
    for i, y in enumerate(rest):
        a = rest[:i] + (first + y,) + rest[i + 1 :]
        e = (-1) ** sum(
            odd(u) and odd(v) and u > v for j, u in enumerate(a) for v in a[j + 1 :]
        )
        for v, c in antisym(tuple(sorted(a))).items():
            result[v] += sig * e * c
        if odd(first) and odd(y):
            sig = -sig
    return {k: x for k, x in result.items() if x}


def identities(t, n):
    """Generate only as many paths as are needed to attain the exact character count."""
    d = len(t) - n - 1
    assert 0 <= d <= 2
    if d == 0:
        yield antisym(tuple((x,) for x in t))
    elif d == 1:
        for i, j in permutations(range(len(t)), 2):
            if i and t[i - 1] == t[i] or j and t[j - 1] == t[j] and j - 1 != i:
                continue
            yield antisym(
                tuple(
                    sorted(
                        ((t[i], t[j]),)
                        + tuple((x,) for k, x in enumerate(t) if k not in (i, j))
                    )
                )
            )
    else:
        for sizes in [(3,) + (1,) * n, (2, 2) + (1,) * (n - 1)]:
            for parts in divide(sizes, t):
                for r in product(*(tuple(arrangements(x)) for x in parts)):
                    yield antisym(tuple(sorted(r)))
        for parts in divide((2,) + (1,) * (n + 1), t):
            z = {}
            for w, c in antisym(parts[1:]).items():
                k, e = normal((parts[0],) + w)
                if e:
                    z[k] = e * c
            yield z


def relations(p, length, n, sign=1, *, phase=PHASE):
    for a in types(p, length, phase):
        for t in jets(a, p):
            if tuple(sorted((k, j, i) for k, i, j in t)) < t:
                continue
            for h in identities(t, n):
                z = project_column(h, p, sign)
                if z:
                    yield z
            antisym.cache_clear()
