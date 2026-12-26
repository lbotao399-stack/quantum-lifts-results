"""Force the ranks from inequalities, without using the proposed state ranks."""

from collections import Counter
from charges import code, domain, main, sizes, all_types
from jets import LOSSES
from collision import high
from resolution import beginning, build, read_minors, shift, solve


def bounds(r, by):
    v = Counter()
    for s in range(5):
        for t in domain(r, s):
            for g in "BC":
                q = by[g, r, s, t]
                for i, n in enumerate(sizes(g, r, t)):
                    y = 2 * r + 2 + i
                    v[g, t, y] = n - q[i - 1] - q[i]
                    if y % 2 and v[g, t, y]:
                        assert g == "B" and t[2] >= 3
                    if not i and s < 2:
                        assert v[g, t, y] == beginning(t, r)
                        if v[g, t, y]:
                            p = tuple(n - n % 2 for n in t if n >= 2)
                            assert len(p) <= 3
                    if s == 0 and i == 1:
                        assert not v[g, t, y]
    start = [(t, n) for t, n in main(r, 1).items() if beginning(t, r)]
    assert len(start) == 10 and sum(k for t, k in start) == 40
    return v


def force(r, by):
    h = bounds(r, by)
    rows = {}
    y = 2 * r + 4
    exceptional = {(2 * r, 3, 3), (2 * r + 1, 3, 3), (2 * r, 4, 3)}
    z = (2 * r - 3, 2, 2, 2, 2)
    assert high(z) == (1, 1, 4)
    assert h["B", z, y] == 1 and not h["B", z, y + 1]
    assert h["C", z, y] == 6
    upper = Counter()
    incoming = Counter()
    for s in range(5):
        for t in main(r, s):
            for k in range(2 * r + 3, sum(t) + 1, 2):
                if n := h["B", t, k]:
                    t2 = shift(t)
                    assert t2 in main(r, s + 1) and not upper[t2, k - 1]
                    upper[t2, k - 1] = n
    for s in range(5):
        for t, m in main(r, s).items():
            for k in range(2 * r + 2, sum(t) + 1, 2):
                e = sum(t) - k
                b, c = h["B", t, k], h["C", t, k]
                a = upper[t, k]
                # The common constructed relation space has codimension
                # <= delta in D. The independent five-row test bounds D(z).
                delta = int(t in exceptional and k == y)
                limit = min(b + a + delta, c)
                if t == z and k == y:
                    limit = min(limit, 5)
                rows[t, e] = limit, delta, b, c, a
                incoming[s, e] += m * limit
    assert incoming == Counter({k: v[r - 5] for k, v in LOSSES.items()})
    odd = []
    for (t, e), (limit, delta, b, c, a) in rows.items():
        k = sum(t) - e
        spare = int(t == z and k == y)
        assert b + a + delta - limit == spare
        if c > limit:
            assert c == limit + 1 and k == y
            odd.append(t)
        # Every B even term is forced. At Z the image is stable and
        # diagonal-vanishing so its rank is at most 5 - 1.
        if spare:
            assert (b, a, limit) == (1, 5, 5)
    assert set(odd) == {z, *map(shift, exceptional)}
    proposed, _ = solve(r, by)
    loss, _, inc, simple, _ = proposed
    for (t, e), (limit, delta, b, c, a) in rows.items():
        assert (limit, b, delta) == (loss["C", t, e], loss["B", t, e], simple[t, e])
        assert limit == b + delta + inc[t, e]

    # Lower-only inputs at the first identity length. An even-row parent
    # with a vertical strip supplies every required first-copy relation.
    first = 2 * r + 2
    lowerhits = set()
    destinations = set()
    for s in range(2, 6):
        types = domain(r, s) - main(r, s).keys() if s < 5 else set(all_types(r, s))
        for t in types:
            if s < 5 and h["B", t, first + 1]:
                lowerhits.add(t)
                destinations.add(shift(t))
            if s == 5:
                continue
            c = h["C", t, first]
            b = h["B", t, first]
            assert c == beginning(t, r)
            p = tuple(n - n % 2 for n in t if n >= 2)
            assert b == c * int(len(p) <= 3)
            assert (c - b) == int(t in destinations)
    assert len(lowerhits) == len(destinations) == 5
    assert {x for x in destinations if sum(x) == first} == {
        t for t in all_types(r, 5) if len(t) > 3 and all(not n % 2 for n in t)
    }
    print("forced", r, len(rows), "even tests", "C outside", *map(code, sorted(odd)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    by = build(read_minors(), 9)
    for r in range(5, 10):
        force(r, by)
