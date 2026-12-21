"""Crossings, nonzero closed-hook drops, transferred cycles and restriction bounds."""

from collections import Counter
from functools import cache
from fractions import Fraction
from dimensions import code, read, hooks, REGION, terminal, c
from native import dims
from limits import vertical, twice

MULTIPLES = set("GBBB ECBBA FBBBA FCBB".split())


@cache
def lr(u, v):
    # Only the single hooks of excess two are needed here.
    def coef(t):
        return sum(
            Fraction(
                c.character(u, x)
                * c.character(v, y)
                * c.character(t, tuple(sorted(x + y, reverse=True))),
                c.cen(x) * c.cen(y),
            )
            for x in c.partitions(sum(u))
            for y in c.partitions(sum(v))
        )

    return [
        (t, coef(t))
        for t in map(read, ("EDDA", "FDD", "EED", "CBBBBA", "CCBBB", "DBBBB"))
        if sum(t) == sum(u) + sum(v)
    ]


def first_drop(p, H, G, R, checks):
    tested = {}
    for row in R["prelog"].splitlines():
        tag, s, n = row.split()
        assert tag == "prehook"
        tested[s] = int(n)
    assert tested == {"FDD": 14, "EED": 8, "EDDA": 15}
    for line in R["droplog"].splitlines():
        v = line.split()
        if v[0] == "cross":
            continue
        assert v[0] == "drop" and int(v[3]) == tested.pop(v[1])
        print(line)
        t = read(v[1])

        def number(tag):
            return int(v[v.index(tag) + 1])

        assert number("failure") == 0 and number("cross") == checks[t]["cross"][1]
        k = number("joint") - number("cross")
        assert k == G[t, 3, 0] == int(v[1] != "EED")
        if v[1] == "FDD":
            assert "6/4 9/5 5/4 7/2 kernel [ 1 1 1 1]" in line
        if v[1] == "EDDA":
            assert "detect EDB 0 EDC=" + ("85" if p == "251" else "81") + " " in line
        checks[t]["first_drop"] = [int(v[3]), number("cross"), number("joint")]
        H[t, 1, 1] -= k
        G[t, 3, 0] -= k
    assert not tested


def transferred(a, b, checks, R):
    selected = {}
    bound = Counter()
    for row in R["picked"].splitlines():
        tag, s, *v = row.split()
        if tag == "op":
            i, h, r, _, k, n = map(int, v)
            assert checks[read(s)]["operation"][i] == [a[read(s), i], r, k, n]
        elif tag == "circle":
            w, r, m = v
            if s == "EDDA":
                assert w == "EDC"
            assert int(m) == checks[read(r)]["one"][1][2]
            bound[s] += a[read(r), 1]
        else:
            assert tag == "select" and s not in selected
            n, m, r, h, k, z, pivot = map(int, v)
            assert m >= r == bound[s] - int(s == "EDDA")
            assert h >= k == a[read(s), 2] and n == z + k + r
            selected[s] = [n, m, r, h, k, z, pivot]
    assert set(selected) == {
        code(t) for (t, i), n in b.items() if n and sum(t) - i == 14
    }
    for row in R["pickedTransfers"].splitlines():
        tag, s, *v = row.split()
        assert tag == "transfer"
        n, m, h, bad, trials, tests = map(int, v)
        z = selected.pop(s)
        t = read(s)
        assert n == z[5] and h == b[t, 0] and bad > 0
        checks[t]["transfer"] = z + [m, h]
        print("transfer", s, *z, m, h, "wrong order", bad, "tests", trials, tests)
    assert not selected
    needed = MULTIPLES.copy()
    for row in R["quadratic"].splitlines():
        tag, s, *v = row.split()
        if tag == "op":
            continue
        assert tag == "quadratic"
        needed.remove(s)
        h, m, r, i = map(int, v)
        assert h >= m == a[read(s), 1] == r + 1 and i == 1
        checks[read(s)]["quadratic"] = [h, m, r, i]
        print(row)
    assert not needed


def verify(p, D, a, b, checks, R):
    assert (sum(a.values()), sum(b.values())) == (1701, 28)
    bottom = list(map(read, ("FCC", "FDAA")))
    assert +Counter(
        {(t, i): n for (t, i), n in b.items() if sum(t) - i == 12}
    ) == +Counter(
        {(t, sum(t) - 12): sum(vertical(s, t) for s in bottom) for t in REGION}
    )
    H = hooks(a)
    G = hooks({(t, i + 2): v for (t, i), v in b.items()})
    first_drop(p, H, G, R, checks)
    assert all(not q for (t, i, q), n in G.items() if n)
    assert +Counter({(t, i): n for (t, i, q), n in G.items() if (sum(t) - i) % 2}) == {
        (read("ECCAA"), 2): 1
    }
    U = read("ECCAA")
    assert H[U, 0, 1] == 2 and not a[U, 1] and not checks[U]["cross"]
    ideal = Counter()
    summary = Counter()
    for part in (H, G):
        for (t, i, q), n in part.items():
            assert n >= 0
            y = sum(t) - i - q
            ideal[t, y] += n
            summary[y, q] += n
    print("ideal", sorted((k, n) for k, n in summary.items() if n))
    for t in REGION:
        assert terminal(t) == D[t]["stable"][sum(t)] - ideal[t, sum(t)]
    extra = Counter()
    for y in (10, 12):
        extra.update(twice(R["raw" + str(y)], y, H, {t: a[t, 0] for t in REGION}, lr))
    # Compare all non-scalar open coordinates and the complete one-hook projection.
    missing = Counter()
    keys = {(t, i) for (t, i), n in a.items() if i and n} | {
        (t, i + 1) for (t, i, q), n in H.items() if q == 1 and n
    }
    for row in R["operations"].splitlines():
        tag, s, *v = row.split()
        assert tag == "op"
        i, h, k, u, r, n = map(int, v)
        t = read(s)
        assert h >= a[t, i] >= k and u >= H[t, i - 1, 1] >= r
        assert i not in checks[t]["operation"]
        checks[t]["operation"][i] = [a[t, i], k, r, n]
        keys.discard((t, i))
        j = max(r, extra[t] if i == 2 else 0)
        assert j <= H[t, i - 1, 1] and k + r <= n
        missing[t, sum(t) - i] += a[t, i] - k + H[t, i - 1, 1] - j
    assert not keys
    assert checks[U]["operation"][1][2] == 2
    seed = tuple(map(read, ("EBBB", "CBBBB")))
    defect = Counter({(t, 10): sum(vertical(s, t) for s in seed) for t in REGION})
    defect.update({(read(s), 12): 1 for s in MULTIPLES})
    assert +missing == +defect and sum(defect.values()) == 16
    print("defects", sorted((code(t), y) for (t, y), n in defect.items() if n))
    transferred(a, b, checks, R)

    def kernel(t, y):
        return ideal[t, y] if y % 2 else defect[t, y]

    return dims("sp3", D.values(), ideal, checks, kernel)
