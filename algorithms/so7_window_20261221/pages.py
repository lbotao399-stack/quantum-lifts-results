"""Check saturation by Taylor type with both path sections and the exact systems."""

from collections import Counter
from spectrum import c
from spin import e, allr

LEVEL = 27
REGION = sorted(c.diagrams(7), key=lambda t: (sum(t), t))


def name(t):
    return "".join(chr(i + 64) for i in t)


def shape(s):
    return tuple(ord(i) - 64 for i in s)


def rows(file, tag):
    with open(file + ".log") as f:
        for line in f:
            z = line.split()
            if z and z[0] == tag:
                yield shape(z[1]), z[2:]


def rank(p):
    h = {}
    base = {}
    for t, v in rows("base" + p, "e2"):
        a = list(map(int, v[: v.index("cpu")]))
        assert len(a) == 3 * (sum(t) - 7) and t not in h
        b, r, h[t] = a[::3], a[1::3], a[2::3]
        assert b == [e[t].get(i, 0) for i in range(len(b))]
        assert min(r + h[t]) >= 0 and r[-1] == 0
        assert all(b[i] == r[i] + r[i - 1] + v for i, v in enumerate(h[t]))
        base[t] = list(zip(b, r, h[t]))
    assert set(h) == {t for t in REGION if e.get(t)}
    x = allr(h)
    need = {
        (t, i)
        for t, w in x.items()
        for i in range(2, sum(t) - 7)
        if w[i, 0] and w[i - 2, 1]
    }
    jump = Counter()
    for t, v in rows("single" + p, "part"):
        if v[1] != "q1":
            continue
        i, b, a, k = map(int, (v[0], *v[2:5]))
        need.remove((t, i))
        assert (a, b) == (x[t][i, 0], x[t][i - 2, 1]) and 0 <= k <= min(a, b)
        if k:
            x[t][i, 0] -= k
            x[t][i - 2, 1] -= k
            jump[t, i] = k
    assert not need
    marks = {}
    for t, v in rows("scalar" + p, "scalar"):
        d, m, r, n = map(int, v[:4])
        assert t not in marks and d == sum(t) and h[t][0] == m == r and 0 < r <= n
        marks[t] = r
    assert set(marks) == {t for t, w in h.items() if not sum(t) % 2 and w[0]}
    need = {
        (t, i)
        for t, w in x.items()
        for i in range(1, sum(t) - 7)
        if not (sum(t) - i) % 2 and (h[t][i] or w[i - 1, 1] + jump[t, i + 1])
    }
    ops = {}
    for t, v in rows("even" + p, "op"):
        i, m, r, b, u, n, j = map(int, v[:7])
        need.remove((t, i))
        assert (m, r) == (x[t][i, 0],) * 2 and j == jump[t, i] and n >= r + u
        assert b == u + jump[t, i + 1] and u == x[t][i - 1, 1]
        ops[t, i] = r, u
    assert not need
    need = {t for t, w in x.items() if sum(t) == 13 and w[1, 1] + w[0, 2] + jump[t, 3]}
    mixed = {}
    for t, v in rows("mixed" + p, "mixed"):
        need.remove(t)
        b, r, n = map(int, v[:3])
        assert (
            b == r + jump[t, 3]
            and r == x[t][1, 1] + x[t][0, 2]
            and n >= r
            and not x[t][2, 0]
        )
        mixed[t] = r
    assert not need
    assert all(
        q <= 1
        or (sum(t) - i - q == 10 and q <= 3)
        or (sum(t) == 13 and i == 0 and q == 2)
        for t, w in x.items()
        for (i, q), m in w.items()
        if m
    )
    ideal = Counter()
    for t, w in x.items():
        for (i, q), m in w.items():
            assert m >= 0
            if m:
                ideal[t, sum(t) - i - q] += m
    # All coordinates at length eleven have a positive hook.
    assert all(not v for t, w in h.items() for i, v in enumerate(w) if sum(t) - i == 11)
    # Check the dual product tests on every admissible zero-hook space.
    need = {
        (t, i) for t, w in h.items() for i, n in enumerate(w) if n and sum(t) - i >= 10
    }
    deletions = {}
    for t, v in rows("delete" + p, "primitive"):
        i, m, n = map(int, v[:3])
        need.remove((t, i))
        assert m == h[t][i] and 0 <= n <= m
        deletions[t, i] = (m, n)
    assert not need
    nonrow = shape("CCC")
    for t in REGION:
        assert ideal[t, 9] == int(
            len(t) >= 3
            and all(a - b in (0, 1) for a, b in zip(t, nonrow + (0,) * (len(t) - 3)))
        )
        assert not ideal[t, 13]
    print(
        "field",
        p,
        "open",
        sum(map(sum, h.values())),
        "jumps",
        sorted((name(t), i, n) for (t, i), n in jump.items()),
    )
    print(
        "marks",
        sum(marks.values()),
        "operations",
        len(ops),
        "mixed",
        sum(mixed.values()),
        "ideal",
        sum(ideal.values()),
    )
    for y in range(8, 14):
        print(
            y,
            "total",
            sum(m for (t, l), m in ideal.items() if l == y),
            "zero/one/higher",
            sum(a for (t, i), (a, b) in ops.items() if sum(t) - i == y),
            sum(b for (t, i), (a, b) in ops.items() if sum(t) - i == y),
            sum(
                m
                for t, w in x.items()
                for (i, q), m in w.items()
                if sum(t) - i - q == y and q >= 2
            ),
        )
    return base, x, jump, marks, ops, mixed, ideal, deletions


def exact(base, x, jump):
    need = {t for t, w in base.items() if sum(t) % 2 and w[0][2]}
    scalar = {}
    for t, v in rows("rational", "rational"):
        n, m, h = map(int, v[:3])
        need.remove(t)
        assert n == 8 and (m, h) == base[t][0][::2]
        scalar[t] = h
    assert not need
    need = {
        t for t, w in x.items() if sum(t) % 2 == 0 and w[1, 0] + w[0, 1] + jump[t, 2]
    }
    one = {}
    expected = set()
    for line in open("one.log"):
        v = line.split()
        if not v:
            continue
        if v[0] == "matrix":
            t = shape(v[1].partition(".")[0])
            n, k, m, nnz, bits = map(int, v[2:7])
            gauge = []
        if v[0] == "gauge":
            assert shape(v[1]) == t
            gauge.append(list(map(int, v[2:5])))
        if v[0] == "rank":
            assert shape(v[1]) == t and v[4] == "quotient"
            need.remove(t)
            r, h, diff = map(int, [v[2], v[3], v[5]])
            (width, b, _), (c0, g, rem) = gauge
            assert width == n and b == c0 and r + h == rem == n + k - g
            assert b - g == base[t][0][2] and r <= m
            assert diff == h - k == x[t][1, 0] - jump[t, 2]
            a = x[t][0, 1] + jump[t, 2]
            assert a <= k and h >= 0
            if h:
                expected.add(t)
            one[t] = dict(
                variables=n,
                hooks=k,
                rows=m,
                nonzeros=nnz,
                bits=bits,
                gauge_columns=b,
                gauge_rank=g,
                rank=r,
                verified=h,
                hook_space=a,
                dimension=h - k + a,
            )
        if v[0] == "verified":
            expected.remove(shape(v[1]))
            assert list(map(int, v[2:5])) == [r, h, diff]
    assert not need and not expected, (need, expected)
    print(
        "rational tops",
        len(scalar),
        sum(scalar.values()),
        "one-pair",
        len(one),
        sum(w["dimension"] for w in one.values()),
    )
    return scalar, one


def certify():
    first = rank("251")
    assert first == rank("239")
    base, x, jump, marks, ops, mixed, ideal, delete = first
    scalar, one = exact(base, x, jump)
    assert scalar == {shape("CCC"): 1}
    assert all(ideal[t, sum(t) - 1] == z["dimension"] for t, z in one.items())
    data = {}
    for t in base:
        rec = {
            "open": base[t],
            "graded": sorted((i, q, m) for (i, q), m in x.get(t, {}).items() if m),
        }
        for key, col in [("jump", jump), ("operations", ops), ("deletions", delete)]:
            z = [[i, col[t, i]] for i in range(6) if (t, i) in col]
            if z:
                rec[key] = z
        for key, col in [
            ("mark_rank", marks),
            ("mixed_rank", mixed),
            ("rational_top", scalar),
            ("rational_one_leg", one),
        ]:
            if t in col:
                rec[key] = col[t]
        data[t] = rec
    return ideal, data


if __name__ == "__main__":
    certify()
