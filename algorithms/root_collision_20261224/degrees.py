"""Rank-two cohomological shifts, using principal weights and finite root characters."""

from collections import defaultdict
from itertools import product
from functools import cache
from collections import Counter


@cache
def roots(m):
    return [(1, 0), (0, 1), (1, 1), (2, 1)] + ([(3, 1), (3, 2)] if m == 6 else [])


@cache
def partition(m, i, j, r):
    if min(i, j) < 0:
        return Counter()
    if r == 2:
        return Counter({i + j: 1})
    a, b = roots(m)[r - 1]
    val = partition(m, i, j, r - 1).copy()
    val.update({k + 1: c for k, c in partition(m, i - a, j - b, r).items()})
    return val


@cache
def orbit(m, a, b):
    # a,b in root coords. Cartan pairings 2a-pb, -a+2b
    p = m // 2
    assert min(2 * a - p * b, 2 * b - a) >= 0
    c = [(1, a, b)]
    for i in (0, 1):
        x, y = a, b
        for j in range(1, m + i):
            if (i + j) % 2:
                x = -x + p * y - 1
            else:
                y = -y + x - 1
            c.append(((-1) ** j, x, y))
    assert len(set(c)) == 2 * m
    return c


@cache
def factor(m):
    e = Counter({0: 1})
    for i, j in roots(m):
        for k in range(i + j, 16 * (m - 1) + 1):
            e[k] += e[k - i - j]
    return e


@cache
def high(m, a, b):
    h = Counter()
    ch = Counter()
    for sg, x, y in orbit(m, a, b):
        if x + y < 0:
            continue
        for d, n in partition(m, x, y, m).items():
            h[d] += sg * n
        for d in range(x + y + 1):
            ch[d] += sg * factor(m)[x + y - d]
    assert min(ch.values()) >= 0 and min(h.values()) >= 0
    ce = Counter()
    for d in range(a + b + 1):
        ce[d] = h[d] - ch[d] + ch[d + 1] + ch[d + m - 1] - ch[d + m]
        assert ce[d] >= 0
    return max([k for k, v in ce.items() if v] + [-1])


def slots(b, p, q):
    for i, j, k, r, s in product(
        range(2), range(2), range(2), range(p + 1), range(q + 1)
    ):
        if j + k + r + s:
            yield i, (j, k, r, s, 1 - i), (i + j + k) % 2 == 0


@cache
def character(b, p, q, h, m):
    # Cohomology of the split linear in the regular nilpotent, before invariants.
    target = (b, b, p, q, h)
    values = {(0,) * 5: Counter({0: 1})}
    for i, step, odd in slots(b, p, q):
        for weight in (m - 1, 1) if i else (-1, 1 - m):
            nxt = defaultdict(Counter)
            for key, poly in values.items():
                cap = min((a - x) // z for a, x, z in zip(target, key, step) if z)
                for r in range(min(cap, 1 if odd else cap) + 1):
                    dest = tuple(x + r * z for x, z in zip(key, step))
                    for degree, mult in poly.items():
                        nxt[dest][degree + (weight + i) * r] += mult
            values = nxt
    return values[target]


@cache
def highest_cochain(m, b, u):
    # Column zero of M. With no slots without flavour one, every term has h=0.
    target = (b, b, u, u, 0)
    adjoint = sorted(
        [0, 0] + [sign * (x + y) for x, y in roots(m) for sign in (1, -1)], reverse=True
    )
    values = {(0,) * 5: 0}
    for i, step, odd in slots(b, u, u):
        if not i:
            continue
        nxt = {}
        for key, deg in values.items():
            cap = min((a - x) // z for a, x, z in zip(target, key, step) if z)
            for r in range(min(cap, len(adjoint) if odd else cap) + 1):
                dest = tuple(x + r * z for x, z in zip(key, step))
                w = sum(adjoint[:r]) if odd else (m - 1) * r
                nxt[dest] = max(nxt.get(dest, 0), deg + w + r)
        values = nxt
    return values[target]


def shifts(m, b, u):
    raw = []
    for h in range(3):
        x = character(b, u, u, h, m)
        y = character(b, u + 1, u - 1, h, m) if u else Counter()
        assert not (y - x)
        raw.append(max(x - y))
    first = max(raw[1], raw[0] - 1)
    incoming = (highest_cochain(m, b, u) + 2 * (b + u)) // 2
    second = max(raw[2], raw[1] - 1, raw[0] - m, incoming)
    print(
        "m,b,u; linear shifts, incoming, h=1,2:", m, b, u, raw, incoming, first, second
    )
    return first, second


def verify_weyl(m):
    # The two simple reflections in root coordinates; verify the positive-root order.
    p = m // 2
    reflections = (lambda x, y: (p * y - x, y), lambda x, y: (x, x - y))
    positive = set(roots(m))
    for f in reflections:
        routed = {f(*v) for v in positive}
        assert len(routed - positive) == 1 and len(positive - routed) == 1
    # Check all shifted orbits against a closure under ordinary simple reflections at rho.
    # Use twice the Weyl vector to avoid rational coordinates.
    r = sum(x for x, y in positive)
    s = sum(y for x, y in positive)
    assert (2 * r - p * s, 2 * s - r) == (2, 2)
    total = 0
    limit = 16 * (m - 1)
    for b in range(limit + 1):
        for a in range(limit - b + 1):
            if 2 * a < p * b or 2 * b < a:
                continue
            v = {(2 * x + r, 2 * y + s): sign for sign, x, y in orbit(m, a, b)}
            assert v[2 * a + r, 2 * b + s] == 1
            assert all(v[f(*t)] == -sign for t, sign in v.items() for f in reflections)
            assert 2 * high(m, a, b) <= a + b
            total += 1
    print(
        "Coxeter number, checked dominant root-lattice weights, height cap:",
        m,
        total,
        limit,
    )


def run():
    for m in (4, 6):
        verify_weyl(m)
        base = shifts(m, 6, 0)
        source = shifts(m, 8, 0)
        first = shifts(m, 7, 1)
        second = shifts(m, 6, 2)
        start = 8 * m - 12
        exact = start + 4
        # Shifts must be bounded by theta1 + m+1.
        assert base[1] <= start + 6 - 2 * (m - 2) + m + 1
        assert max(source) <= start + 10 + m + 1
        assert first[1] <= start + 9 + m + 1
        assert second[1] <= exact - 1 + 8 + m + 1
        assert (source[0], first[1], second[1]) == {4: (35, 34, 36), 6: (53, 52, 54)}[m]
        print("k for positive even, exact even, zero odd:", start, exact, exact - 1)


if __name__ == "__main__":
    run()
