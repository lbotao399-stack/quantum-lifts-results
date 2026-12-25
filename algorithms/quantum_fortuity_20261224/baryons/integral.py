"""Integer Macdonald integrals. Use ordinary Pieri and the gauge Weyl denominator only."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product, permutations
from math import prod


@cache
def pieri(part, limit):
    """Add a horizontal strip in the defining representation of GL(m)."""
    if limit == 0:
        return ((0, part),)
    choices = [range(part[i], part[i - 1] + 1) for i in range(1, len(part))]
    out = []
    for tail in product(*choices):
        d = sum(tail) - sum(part[1:])
        for e in range(limit - d + 1):
            out.append((d + e, (part[0] + e,) + tail))
    return tuple(out)


def variable(tab, scalar, degree, depth, order):
    result = Counter()
    for (d, h, part), x in tab.items():
        limit = degree - d
        if order:
            limit = min(limit, (depth - h) // order)
        for k, v in pieri(part, limit):
            result[d + k, h + k * order, v] += x * scalar**k
    return result


def hyper(m, weights, degree, depth):
    """Expand each colour symmetric power, with full derivative multiplicities."""
    a = {(0, 0, (0,) * m): 1}
    for j in range(depth + 1):
        for w in weights:
            a = variable(a, w, degree, depth, j)
    return a


def sign(v):
    return (-1) ** sum(y > x for i, x in enumerate(v) for y in v[i + 1 :])


def rectangular(m, n, p, depth):
    """Project the old GL(n) flavours to the rectangle (p^n) by an alternant."""

    @cache
    def row(d):
        a = hyper(m, [1], d, depth)
        return tuple((h, v, x) for (k, h, v), x in a.items() if k == d)

    @cache
    def apply(t, extra):
        if not extra:
            return {(0, t): 1}
        out = Counter()
        # Multiply the representations for one flavour, one derivative at a time.
        d = extra[0]
        a = {(0, 0, t): 1}
        for h in range(depth + 1):
            a = variable(a, 1, d, depth, h)
        if not any(t):
            assert sorted(row(d)) == sorted(
                (j, k, v) for (i, j, k), v in a.items() if i == d
            )
        for (r, h, v), x in a.items():
            if r != d:
                continue
            for (g, y), c in apply(v, extra[1:]).items():
                if g + h <= depth:
                    out[h + g, y] += x * c
        return out

    shapes = Counter()
    rho = tuple(reversed(range(n)))
    for v in permutations(rho):
        shapes[
            tuple(
                sorted((p + r - s for r, s in zip(rho, v, strict=True)), reverse=True)
            )
        ] += sign(v)
    result = Counter()
    for shape, x in shapes.items():
        if x and min(shape) >= 0:
            for (h, u), b in apply((0,) * m, tuple(d for d in shape if d)).items():
                result[n * p, h, u] += x * b
    apply.cache_clear()
    return {k: x for k, x in result.items() if x}


@cache
def vector(m, depth):
    """All roots with their signs, and m-1 zero weights at each positive order."""
    wt = [(0,) * m] * (m - 1) + [
        tuple(int(a == i) - int(a == j) for a in range(m))
        for i in range(m)
        for j in range(m)
        if i != j
    ]
    ans = [Counter() for _ in range(depth + 1)]
    ans[0][(0,) * m] = 1
    for d in range(1, depth + 1):
        for u in wt:
            for j in range(depth, d - 1, -1):
                for v, x in ans[j - d].items():
                    ans[j][tuple(a + b for a, b in zip(u, v, strict=True))] -= x
    return tuple(tuple((u, x) for u, x in t.items() if x) for t in ans)


@cache
def alternant(u, depth):
    """Multiply the vector polynomial into a single Weyl numerator and fold."""
    m = len(u)
    rho = tuple(reversed(range(m)))
    high = tuple(x + y for x, y in zip(u, rho, strict=True))
    ans = Counter()
    for g, shifts in enumerate(vector(m, depth)):
        for shift, x in shifts:
            a = tuple(j + k for j, k in zip(shift, high, strict=True))
            if len(set(a)) < m:
                continue
            t = tuple(v - r for v, r in zip(sorted(a, reverse=True), rho, strict=True))
            key = tuple(w - t[-1] for w in t)
            ans[g, key] += x * sign(a)
    return tuple((j, u, x) for (j, u), x in ans.items() if x)


def integrate(left, right, depth):
    """Projection to SU(m), including all determinant shifts."""
    terms = defaultdict(list)
    for (d, h, v), x in right.items():
        if x:
            terms[tuple(w - v[-1] for w in v)].append((d, h, x))
    out = Counter()
    for (a, h, u), x in left.items():
        if not x:
            continue
        for j, k, y in alternant(u, depth):
            for b, i, z in terms.get(k, ()):
                if h + i + j <= depth:
                    out[a, b, h + i + j] += x * y * z
    return {k: c for k, c in out.items() if c}


def jets(m, left, right, degree, depth):
    """Independent count of coefficients of the proposed generator presentation."""
    n = len(left)
    assert len(right) == n <= m
    items = [(1, 1, x * y, False) for x in left for y in right]
    if m == n:
        items.extend(
            [
                (n, 0, prod(left), False),
                (0, n, prod(right), False),
                (n, n, -prod(left) * prod(right), True),
            ]
        )
    t = {(0, 0, 0): 1}
    for h in range(depth + 1):
        for a, b, c, exterior in items:
            s = Counter()
            for (i, j, k), x in t.items():
                off = 0
                v = x
                while (
                    i + a * off <= degree
                    and j + b * off <= degree
                    and k + h * off <= depth
                ):
                    s[i + a * off, j + b * off, k + h * off] += v
                    off += 1
                    if exterior and off > 1:
                        break
                    v *= c
            t = s
    return {k: x for k, x in t.items() if x}


def run():
    for n, m, d, h in [
        (3, 3, 9, 8),
        (3, 4, 9, 6),
        (4, 4, 8, 6),
        (4, 5, 8, 5),
        (5, 5, 6, 4),
        (5, 6, 6, 4),
    ]:
        for varied in (False, True):
            x, y = (
                ([1] * n, [1] * n)
                if not varied
                else (list(range(1, n + 1)), [2 * i + 1 for i in range(n)])
            )
            lhs = integrate(hyper(m, x, d, h), hyper(m, y, d, h), h)
            rhs = jets(m, x, y, d, h)
            assert lhs == rhs, [
                (k, lhs.get(k, 0), rhs.get(k, 0))
                for k in (set(lhs) | set(rhs))
                if lhs.get(k, 0) != rhs.get(k, 0)
            ][:10]
            if not varied:
                r = rectangular(m, n, 1, h)
                old = [0] * (h + 1)
                old[0] = 1
                for part in range(1, n + 1):
                    for k in range(part, h + 1):
                        old[k] += old[k - part]
                projected = integrate(r, r, h)
                projs = [projected.get((n, n, k), 0) for k in range(h + 1)]
                assert projs == [x + (k if m == n else 0) for k, x in enumerate(old)]
                print("Determinants", projs, "current words", old, flush=True)
                print(
                    "SU",
                    m,
                    "old",
                    n,
                    "cut",
                    d,
                    h,
                    "coefficients",
                    (d + 1) ** 2 * (h + 1),
                    "degree n,n",
                    [lhs.get((n, n, i), 0) for i in range(h + 1)],
                    flush=True,
                )
        vector.cache_clear()
        alternant.cache_clear()
        pieri.cache_clear()
    for n in range(3, 6):
        for p in (1, 2):
            for m in (n, n + 1):
                r = rectangular(m, n, p, 1)
                a = integrate(r, r, 1)
                assert a == {(p * n, p * n, 0): 1, (p * n, p * n, 1): 1 + int(m == n)}
        print(
            "Old block",
            n,
            "rectangles of width 1,2. At each width the multiplicities are 2 and 1.",
        )
    print("All integrals and projected counts passed.")


if __name__ == "__main__":
    run()
