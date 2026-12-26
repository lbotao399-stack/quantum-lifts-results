"""Diagonal restriction via coefficients using every available plane."""

import sys
from collections import Counter
from functools import cache, lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import series

ALG = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ALG / "sp4_product_20261221"))
import cartan as t  # noqa: E402

P = t.P
REVERSE = False


def weight(r, s):
    return s, s, 2 * r - 1 - s, 4 - s, 3 - s


@cache
def wt(a):
    p = q = 0
    x = y = z = 0
    for i in a:
        c, d, v = t.decode(i)
        p += c
        q += d
        x += int(0 in v)
        y += int(1 in v)
        z += int(2 in v)
    return p, q, x, y, z


@cache
def odd(v):
    return sum(t.O[x] for x in v) % 2


def minus(v, u):
    return tuple(x - y for x, y in zip(v, u))


def eliminate(z, table, coef=None):
    for x, v in table.items():
        if n := z.get(x, 0):
            if coef is not None:
                coef[x] = n
            for y, h in v.items():
                if m := (z.get(y, 0) - n * h) % P:
                    z[y] = m
                else:
                    z.pop(y, None)
    return z


def add(z, table):
    if not eliminate(z, table):
        return
    x = max(z) if REVERSE else min(z)
    q = pow(z[x], -1, P)
    table[x] = {y: h * q % P for y, h in z.items()}


basis = {}


@cache
def hook(w, length):
    e = sum(w) - length
    assert e >= 0
    out = {}
    for slots in combinations_with_replacement(
        range(4, -1, -1) if REVERSE else range(5), e
    ):
        n = Counter(slots)
        if any(n[i] > 1 for i in (2, 3, 4)):
            continue
        z = tuple(x - n[i] for i, x in enumerate(w))
        if min(z) < 0 or max(z[:2]) > 1:
            continue
        vec = dict(t.translated(t.flat(z), slots))
        add({k: v % P for k, v in vec.items() if v % P}, out)
    assert len(out) == series.hooks(w[2:] + w[:2], e), (w, length)
    basis.update(out)
    return out


@cache
def options(maxw, length, e):
    # generate all single hooks within the target
    groups = []
    for z in product(*(range(n + 1) for n in maxw[:2] + maxw[3:])):
        for h in range(e + 1):
            x = length + h - sum(z)
            if 0 <= x <= maxw[2]:
                w = z[:2] + (x,) + z[2:]
                for k in hook(w, length):
                    groups.append((k, w, h))
    return sorted(groups)


def inputs(w, length, e, r):
    # start from a sorted list of hook lengths
    @cache
    def recipes(w, ls, e):
        if not ls:
            if any(w) or e:
                return []
            return [()]
        s = []
        for x, u, h in options(w, ls[0], e):
            tail = minus(w, u)
            for v in recipes(tail, ls[1:], e - h):
                if v and ls[0] == ls[1] and (x > v[0] or (x == v[0] and odd(x))):
                    continue
                s.append((x,) + v)
        return s

    for n in range(r + 1, length // 2 + 1):
        extra = length // 2 - n
        assert 0 <= extra <= 2
        for ls in [((2 + 2 * extra,) + (2,) * (n - 1))] + (
            [(4, 4) + (2,) * (n - 2)] if extra == 2 else []
        ):
            yield from recipes(w, ls, e)
    recipes.cache_clear()


@cache
def merged(labels):
    col = Counter()
    for pick in product(*(basis[x].items() for x in labels)):
        sign, v = t.unit(b"".join(x for x, n in pick))
        a = sign
        for x, n in pick:
            a = a * n % P
        if a:
            col[v] += a
    if not col:
        return ()
    v = next(iter(col))
    table = hook(wt(v), len(v))
    coef = {}
    col = eliminate({x: a % P for x, a in col.items() if a % P}, table, coef)
    coef.update(col)
    return tuple(coef.items())


def sort(keys):
    u = []
    a = 0
    for k in keys:
        if not odd(k):
            continue
        if k in u:
            return 0, ()
        a += sum(q > k for q in u)
        u.append(k)
    return t.sg(a), tuple(sorted(keys))


@cache
def parts(n, delta):
    a = range(n)
    g = []
    if delta == 1:
        g = [(u,) for u in combinations(a, 2)]
    if delta == 2:
        g = [(u,) for u in combinations(a, 3)]
        for i, j, k, last in combinations(a, 4):
            g.extend([((i, j), (k, last)), ((i, k), (j, last)), ((i, last), (j, k))])
    return [(u, tuple(i for i in a if all(i not in v for v in u))) for u in g]


def collisions(xs, r):
    h = Counter()
    for blocks, tail in parts(len(xs), len(xs) - r):
        p = tuple(i for v in blocks for i in v) + tail
        ss = [i for i in p if odd(xs[i])]
        sign = t.sg(sum(i > j for s, i in enumerate(ss) for j in ss[s + 1 :]))
        rest = tuple(xs[i] for i in tail)
        for pick in product(*(merged(tuple(xs[i] for i in b)) for b in blocks)):
            if all(v in basis for v, m in pick):
                continue
            a, y = sort(tuple(v for v, m in pick) + rest)
            if not a:
                continue
            for v, m in pick:
                a = a * m % P
            h[y] += sign * a
    return {x: n % P for x, n in h.items() if n % P}


@lru_cache(maxsize=2048)
def orbit(v, n):
    # Direct labelled-plane recursion after expanding the hook factors.
    if n == 0 or len(v) < n:
        return (((), 1),) if not v and not n else ()
    if len(v) == n:
        return ((v, 1),)
    x, rest = v[0], v[1:]
    out = Counter()
    for w, c in orbit(rest, n - 1):
        a, q = t.sortpoly((x,) + w)
        if a:
            out[q] += c * a
    for w, c in orbit(rest, n):
        m = 0
        for j, z in enumerate(w):
            a, q = t.sortpoly(w[:j] + (x + z,) + w[j + 1 :])
            if a:
                out[q] += c * a * t.sg(m * odd(x))
            m += odd(z)
    return tuple((w, c) for w, c in out.items() if c)


@cache
def residual(x):
    return tuple(eliminate({x: 1}, hook(wt(x), len(x))).items())


def incidence(keys, r):
    # Extract one distinguished plane of length at least four and only
    # reduce this plane modulo the translated single traces.
    raw = Counter()
    for choice in product(*(basis[k].items() for k in keys)):
        a, v = t.sortpoly(tuple(x for x, c in choice))
        if not a:
            continue
        for x, c in choice:
            a = a * c % P
        for w, n in orbit(v, r):
            raw[w] += a * n
    out = Counter()
    for v, n in raw.items():
        if not n % P:
            continue
        m = 0
        for j, x in enumerate(v):
            if len(x) >= 4:
                for z, q in residual(x):
                    out[z, v[:j] + v[j + 1 :]] += t.sg(m * odd(x)) * q * n
            m += odd(x)
    return {x: n % P for x, n in out.items() if n % P}


# Columns indexed by rank 5,6,7,8. Each entry is the number of relations.
LOSSES = {
    (0, 0): (347, 370, 376, 377),
    (2, 0): (189, 190, 190, 190),
    (3, 1): (12,) * 4,
    (2, 2): (111,) * 4,
    (1, 3): (84,) * 4,
    (0, 4): (0,) * 4,
    (0, 2): (334, 337, 337, 337),
    (1, 1): (1445, 1462, 1463, 1463),
}


def run(r, s, e, independent):
    w = weight(r, s)
    length = sum(w) - e
    high = list(inputs(w, length, e, r))
    assert len(set(high)) == len(high)
    if REVERSE:
        high.reverse()
    digest = sha256()
    rows = t.Rows()
    for xs in high:
        v = (incidence if independent else collisions)(xs, r) if e else {}
        digest.update(repr(sorted(v.items())).encode("ascii"))
        rows.add(v)
    n = len(rows.rows)
    loss = len(high) - n
    print(P, r, s, e, length, len(high), n, loss, digest.hexdigest(), flush=True)
    assert loss == LOSSES[s, e][r - 5]
    t.sortpoly.cache_clear()
    orbit.cache_clear()
    return loss


def main(independent):
    global P, REVERSE
    assert not basis
    REVERSE = independent
    P = t.P = 1000033 if independent else 1000003
    assert all(P % i for i in range(2, 1001))
    print("marked plane" if independent else "hook quotient")
    print("prime rank dots excess length upper rank nullity matrix_digest")
    for r in range(5, 9):
        for s, e in LOSSES:
            run(r, s, e, independent)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--independent"]):
        raise ValueError("run with assertions, optionally --independent")
    main(bool(sys.argv[1:]))
