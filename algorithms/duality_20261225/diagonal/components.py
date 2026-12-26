"""Small component calculation in the tilded conventions of the two-colour tower.

A letter is J + 8 p + 32 q + 64 c, with c indexing h, e, f.
Both dotted orders are at most one and the first fan has undotted inputs.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import gzip

HERE = Path(__file__).resolve().parent
BITS = (1, 2, 4)
COLOURS = range(3)
# Fundamental trace and adjoint bracket. g = -2 trace.
TRACE = {(0, 0): 2, (1, 2): 1, (2, 1): 1}
BRACKET = {
    (0, 1): (1, 2),
    (1, 0): (1, -2),
    (0, 2): (2, -2),
    (2, 0): (2, 2),
    (1, 2): (0, 1),
    (2, 1): (0, -1),
}


def odd(i):
    return (i & 7).bit_count() % 2 == 0


def sign(n):
    return -1 if n % 2 else 1


def exterior(i, j):
    assert not i & j
    return sign(sum((j & (b - 1)).bit_count() for b in BITS if i & b))


def normal(w):
    fermions = [x for x in w if odd(x)]
    if len(fermions) > len(set(fermions)):
        return (), 0
    return tuple(sorted(w)), sign(sum(i > j for i, j in combinations(fermions, 2)))


def add(out, word, value):
    if value:
        key, s = normal(word)
        if s:
            out[key] += s * value


def clean(z):
    return {k: x for k, x in z.items() if x}


def multiply(x, y):
    ans = Counter()
    for (u, a), (v, b) in product(x.items(), y.items()):
        add(ans, u + v, a * b)
    return clean(ans)


def read(name):
    path = HERE / name
    data = path.read_bytes()
    if name.endswith(".gz"):
        data = gzip.decompress(data)
    result = {}
    for line in data.splitlines():
        v, *letters = map(int, line.split())
        w = tuple(letters)
        assert v and w not in result and normal(w) == (w, 1)
        assert all(0 <= t < 192 and not t & 16 for t in w)
        result[w] = v
    return result


def traces(*blocks):
    """Ordered defining traces. Negative subset masks include a minus sign."""
    ans = {(): 1}
    for block in blocks:
        part = Counter()
        for colours in product(COLOURS, repeat=len(block)):
            if len(block) == 2:
                v = TRACE.get(colours, 0)
            else:
                i, j, k = colours
                other, n = BRACKET.get((j, k), (0, 0))
                v = n * TRACE.get((i, other), 0) // 2
            w = tuple(abs(b) + 64 * i for b, i in zip(block, colours, strict=True))
            add(part, w, sign(sum(b < 0 for b in block)) * v)
        ans = multiply(ans, part)
    return ans


def threshold():
    ans = Counter()
    f = (6, -5, 3)
    for indices in permutations(range(3)):
        i, j, k = indices
        eps = sign(sum(a > b for a, b in combinations(indices, 2)))
        for u, v in product(range(3), repeat=2):
            z = traces((1 << u, f[i]), (1 << v, f[j]), (f[u], f[v], f[k]))
            for w, c in z.items():
                ans[w] -= 16 * eps * c
    return clean(ans)


@cache
def split(t):
    """Full classical split, including both orientations of the constant ghost."""
    a, m = divmod(t, 64)
    parts = Counter()
    for i in range(m + 1):
        if i & ~m:
            continue
        j = m ^ i
        s = sign((m & 7).bit_count() + odd(i) * (j & 7).bit_count())
        s *= exterior(i & 7, j & 7)
        for (u, v), (c, n) in BRACKET.items():
            if c == a:
                add(parts, (i + 64 * u, j + 64 * v), s * n)
    return clean(parts)


def translate(i, t):
    if t & i:
        return {}
    return {(t + i,): sign(((t & 7) // (2 * i)).bit_count())}


def lower(i, t):
    if not t & i:
        return {}
    k = (t & 63).bit_count() - 1
    return {(t - i,): k * sign(((t & 7) // (2 * i)).bit_count())}


def inverse(i, t):
    """On two charged sites include 1/2 from the contracting average."""
    if t < 64 or t & i:
        return {}
    s = sign(1 + (t & 7).bit_count() + (t & (i - 1)).bit_count())
    return {(t + i,): Fraction(s * (3 - 2 * (t // 64)), 8)}


def derive(z, op, *args):
    ans = Counter()
    for w, v in z.items():
        for k, t in enumerate(w):
            for u, c in op(*args, t).items():
                add(ans, w[:k] + u + w[k + 1 :], v * c)
            if odd(t):
                v = -v
    return clean(ans)


def three(z, op=translate):
    for i in BITS:
        z = derive(z, op, i)
    return z


@cache
def fan_pair(x, y):
    """Sum the two ordered paths, with the jet determinant divided by two."""
    i, j = x & 7, y & 7
    a, b = x // 64, y // 64
    assert x % 64 == i and y % 64 == j
    u, v = 7 ^ i, 7 ^ j
    if u & v:
        return {}
    s = prod(sign(t.bit_count()) * exterior(t, 7 ^ t) for t in (i, j))
    s *= exterior(u, v)
    left = i & j
    s *= exterior(left, u | v) * sign((u | v).bit_count() * left.bit_count())
    out = Counter()
    for k in range(left + 1):
        if k & ~left:
            continue
        other = left ^ k
        w = s * exterior(k, other) * sign(odd(k) * other.bit_count())
        for c, d in product(COLOURS, repeat=2):
            # g^{ab}g_{cd} in the trace-dual basis.
            metric = (
                Fraction(TRACE.get((c, d), 0), TRACE[a, b]) if (a, b) in TRACE else 0
            )
            r = Fraction(int((a, b) == (d, c)) + int((a, b) == (c, d)), 2) - metric
            add(out, (k + 8 + c * 64, other + 32 + d * 64), w * r)
            add(out, (k + 32 + c * 64, other + 8 + d * 64), -w * r)
    return clean(out)


def fan(z):
    ans = Counter()
    for w, a in z.items():
        for i, j in combinations(range(len(w)), 2):
            p = fan_pair(w[i], w[j])
            if not p:
                continue
            rest = w[:i] + w[i + 1 : j] + w[j + 1 :]
            n = odd(w[i]) * sum(map(odd, rest[:i])) + odd(w[j]) * sum(
                map(odd, rest[: j - 1])
            )
            for pair, b in p.items():
                add(ans, pair + rest, sign(n) * a * b)
    return clean(ans)


def roots(z, n=2):
    return {w: a for w, a in z.items() if sum(t >= 64 for t in w) == n}


def corrected(z, bit):
    """Constant term in the order-one restriction to the diagonal."""
    v = roots(z)
    ans = Counter()
    for k in range(1, 1 + max((w.count(bit) for w in v), default=0)):
        terms = {}
        for w, a in v.items():
            if w.count(bit) >= k:
                j = w.index(bit)
                terms[w[:j] + w[j + k :]] = a * comb(w.count(bit), k)
        for j in range(k):
            if j:
                terms = roots(derive(terms, split))
            terms = derive(terms, inverse, bit)
        for w, a in roots(fan(terms), 0).items():
            ans[w] += sign(k) * a
    return clean(ans)
