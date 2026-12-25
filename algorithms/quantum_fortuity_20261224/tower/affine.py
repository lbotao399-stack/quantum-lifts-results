"""Current module tests at the doubled rectangle in sp(2m)."""

from functools import cache, lru_cache
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, lcm

from fractions import Fraction as Q


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def addvec(d, v, c=1):
    for k, x in v:
        n = d.get(k, 0) + c * x
        if n:
            d[k] = n
        else:
            d.pop(k, None)
    return d


def arrays(m):
    # sp matrices in the ordered positive and negative symplectic frame
    w = [tuple(s * int(i == j) for j in range(m)) for s in (1, -1) for i in range(m)]
    basis = []
    for i in range(m):
        for j in range(m):
            basis.append((sub(w[i], w[j]), {(i, j): 1, (m + j, m + i): -1}))
        for j in range(i, m):
            basis.append((plus(w[i], w[j]), {(i, m + j): 1, (j, m + i): 1}))
            basis.append((plus(w[m + i], w[m + j]), {(m + i, j): 1, (m + j, i): 1}))
    basis.sort(key=lambda x: (sum(x[0]), x[0]))
    wt = [r for r, v in basis]
    vals = [v for r, v in basis]
    flip = [vals.index({(j, i): x for (i, j), x in v.items()}) for v in vals]
    raising = [wt.index(sub(w[i], w[i + 1])) for i in range(m - 1)] + [
        wt.index(plus(w[m - 1], w[m - 1]))
    ]
    comm = {}
    pairing = {}
    for i, a in enumerate(vals):
        for j, b in enumerate(vals):
            c = Counter()
            h = 0
            for (r, t), x in a.items():
                for (u, s), y in b.items():
                    if t == u:
                        c[r, s] += x * y
                        if r == s:
                            h += x * y
                    if s == r:
                        c[u, t] -= x * y
            d = {}
            for k, z in enumerate(vals):
                if wt[k] != plus(wt[i], wt[j]):
                    continue
                key = next(iter(z))
                v = c[key] * z[key]
                if v:
                    d[k] = v
                    for e, x in z.items():
                        c[e] -= x * v
            assert not any(c.values())
            comm[i, j] = tuple(d.items())
            pairing[i, j] = h
            assert bool(h) == (i == flip[j])
    return wt, flip, raising, comm, pairing, vals


def pbw(m, exterior=False):
    # The last token of a word has cost zero and specifies its top wedge.
    h = m + 3
    if exterior:
        assert m == 4
        h = 4
    wt, flip, raising, comm, metric, vals = arrays(m)

    mid = list(combinations(range(2 * m), m)) if exterior else [()]

    def colour(q):
        return tuple(int(i in q) - int(i + m in q) for i in range(m))

    def wedge(q, i):
        if i in q:
            return None, 0
        return tuple(sorted(q + (i,))), (-1) ** sum(j < i for j in q)

    def primitive(q):
        for j, i in enumerate(q):
            if i < m and i + m in q:
                yield (
                    tuple(a for a in q if a != i and a != i + m),
                    (-1) ** (j + q.index(i + m) - 1),
                )

    def act_top(i, position):
        p = mid[position]
        col = {}
        for j, b in enumerate(p):
            for (a, b1), x in vals[i].items():
                if b != b1:
                    continue
                y, t = wedge(p[:j] + p[j + 1 :], a)
                if t:
                    addvec(col, [(((0, mid.index(y)),), (-1) ** j * x * t)])
        return tuple(col.items())

    width = len(wt)
    # generator (positive cost, finite label). Mode number is minus cost.
    orders = [(d, i) for d in range(h, 0, -1) for i in range(width)]

    @cache
    def lists(pos, level, w):
        if level == 0:
            return ((),) if not any(w) else ()
        if sum(map(abs, w)) > 2 * level:
            return ()
        res = []
        for k in range(pos, len(orders)):
            d, i = orders[k]
            if d > level:
                continue
            z = sub(w, wt[i])
            if sum(map(abs, z)) > 2 * (level - d):
                continue
            if d == 1 and sum(z) < sum(wt[i]) * (level - 1):
                continue
            res.extend(((d, i),) + b for b in lists(k, level - d, z))
        return tuple(res)

    @lru_cache(maxsize=80000)
    def prepend(x, v):
        # Descending cost, tied costs ordered by increasing generator number.
        d, i = x
        if not v or d > v[0][0] or (d == v[0][0] and i <= v[0][1]):
            return (((x,) + v, 1),)
        (e, j), q = v[0], v[1:]
        out = {}
        for b, c in prepend(x, q):
            addvec(out, prepend((e, j), b), c)
        for k, c in comm[i, j]:
            addvec(out, prepend((d + e, k), q), c)
        return tuple(out.items())

    @lru_cache(maxsize=150000)
    def action(r, i, v):
        # r >= 0. Matrix of an affine current on an ordered word.
        if v[0][0] == 0:
            return act_top(i, v[0][1]) if r == 0 else ()
        (d, j), q = v[0], v[1:]
        out = {}
        for b, c in action(r, i, q):
            addvec(out, prepend((d, j), b), c)
        for k, c in comm[i, j]:
            a = action(r - d, k, q) if r >= d else prepend((d - r, k), q)
            addvec(out, a, c)
        if r == d and metric[i, j]:
            addvec(out, [(q, -Q((m + 2) * r * metric[i, j], 2))])
        return tuple(out.items())

    w = (2,) * m
    words = [
        v + ((0, position),)
        for position, q in enumerate(mid)
        for v in lists(0, h, sub(w, colour(q)))
    ]
    lists.cache_clear()
    print("weight space", m, len(words), flush=True)

    def highest():
        rows = defaultdict(dict)
        for position, x in enumerate(words):
            for a, x1 in primitive(mid[x[-1][1]]):
                rows[m, (x[:-1], a)][position] = x1
            for pos, i in enumerate(raising):
                for v, t in action(0, i, x):
                    rows[pos, v][position] = t
        print("raising", len(rows), sum(map(len, rows.values())), flush=True)
        # Use sparse integral elimination with exact rescaling.
        pivots = {}
        for a in sorted(rows.values(), key=len):
            while a:
                j = max(a)
                if j not in pivots:
                    g = gcd(*a.values())
                    pivots[j] = {k: x // g for k, x in a.items()}
                    break
                b = pivots[j]
                g = gcd(b[j], a[j])
                scale = b[j] // g
                c = -a[j] // g
                if scale != 1:
                    a = {k: x * scale for k, x in a.items()}
                addvec(a, b.items(), c)
        free = sorted(set(range(len(words))) - pivots.keys())
        print("free, nonzeros", len(free), sum(map(len, pivots.values())), flush=True)
        basis = []
        for i in free:
            v = {i: Q(1)}
            for j in sorted(pivots):
                b = pivots[j]
                x = sum(t * v[k] for k, t in b.items() if k in v)
                if x:
                    v[j] = -x / b[j]
            g = lcm(*(u.denominator for u in v.values()))
            col = {words[k]: int(x * g) for k, x in v.items()}
            for r in raising:
                assert not apply(col, 0, r)
            adj = {}
            for mon, y in col.items():
                for t, x in primitive(mid[mon[-1][1]]):
                    addvec(adj, [((mon[:-1], t), x * y)])
            assert not adj
            basis.append(col)
        print("highest support", list(map(len, basis)), flush=True)
        return basis

    def apply(col, grade, label):
        y = {}
        for v, x in col.items():
            addvec(y, action(grade, label, v), x)
        return y

    return words, highest, apply, flip, action, prepend
