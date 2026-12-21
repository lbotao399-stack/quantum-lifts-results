"""Certify dimensions by shape before expanding any native weight."""

import json
from collections import Counter
from spectrum import c
from spin import e, lr, allr

LEVEL = 33


def admitted(t):
    return sum(t) <= 16


def name(t):
    return "".join(chr(64 + i) for i in t)


def shape(s):
    return tuple(ord(i) - 64 for i in s)


EXCEPTION = shape("EDBBB")


def defect(t):
    return t == EXCEPTION or (sum(t) == 16 and vertical(EXCEPTION, t))


REGION = sorted((t for t in c.diagrams(9) if admitted(t)), key=lambda t: (sum(t), t))


def vertical(s, t):
    return len(s) <= len(t) and all(
        a - b in (0, 1) for a, b in zip(t, s + (0,) * len(t))
    )


def generate(z):
    out = Counter()
    for t in REGION:
        n = z.get(t, 0) - sum(m for s, m in out.items() if vertical(s, t))
        assert n >= 0, (name(t), n)
        if n:
            assert len(t) > 1
            out[t] = n
    return out


def rows(filename, tag):
    with open(filename + ".log") as f:
        for line in f:
            fields = line.split()
            if fields and fields[0] == tag:
                yield shape(fields[1]), fields[2:]


def cancel(prime):
    h = {}
    base = {}
    for t, v in rows("base" + prime, "e2"):
        z = list(map(int, v[: v.index("cpu")]))
        m, g, H = z[::3], z[1::3], z[2::3]
        assert t not in h and len(z) == 3 * (sum(t) - 9)
        assert m == [e[t].get(i, 0) for i in range(len(m))]
        assert (
            min(g + H) >= 0
            and not g[-1]
            and all(a == b + g[i] + g[i - 1] for i, (a, b) in enumerate(zip(m, H)))
        )
        h[t] = H
        base[t] = list(zip(m, g, H))
    assert set(h) == {t for t in REGION if e.get(t)}
    x = {t: y for t, y in allr(h).items() if admitted(t)}
    assert set(x) <= set(h)
    print(
        "prime",
        prime,
        "open",
        len(h),
        sum(map(sum, h.values())),
        "with spectators",
        sum(sum(w.values()) for w in x.values()),
    )
    need = {
        (t, p)
        for t, w in x.items()
        for p in range(2, sum(t) - 9)
        if w[p, 0] and w[p - 2, 1]
    }
    jump = Counter()
    for t, v in rows("single" + prime, "part"):
        if v[1] != "q1":
            continue
        p, n, m, r = map(int, (v[0], *v[2:5]))
        need.remove((t, p))
        w = x[t]
        assert w[p, 0] == m and w[p - 2, 1] == n and 0 <= r <= min(m, n)
        if r:
            jump[t, p] = r
    assert not need, need
    for (t, p), r in jump.items():
        x[t][p, 0] -= r
        x[t][p - 2, 1] -= r
    print(
        "cancellations",
        sum(jump.values()),
        sorted((name(t), p, r) for (t, p), r in jump.items()),
    )
    marks = {}
    for t, v in rows("scalar" + prime, "scalar"):
        d, m, r, n = map(int, v[:4])
        assert t not in marks and d == sum(t) and 0 < m == r == h[t][0] <= n
        marks[t] = r
    assert set(marks) == {t for t, w in h.items() if w[0] and not sum(t) % 2}
    extended = {}
    for t, v in rows("mixed" + prime, "mixed2"):
        b, r, n, c, k = map(int, v[:5])
        assert b == x[t][1, 1] + jump[t, 3] and r == x[t][1, 1]
        assert c <= n <= x[t][0, 2] and r + c <= k
        assert t not in extended
        extended[t] = r, c
    assert {name(t) for t in extended} == set("DDDBAA EEDB EDDBA".split())
    operations = {}
    for key in ["even", "odd"]:
        need = {
            (t, p)
            for t, w in x.items()
            for p in range(1, sum(t) - 9)
            if (
                not (sum(t) - p) % 2
                if key == "even"
                else sum(t) in (15, 16) and p == sum(t) - 13
            )
            and (h[t][p] or w[p - 1, 1] + jump[t, p + 1])
        }
        for t, v in rows(key + prime, "op"):
            p, m, r, b, u, n, j = map(int, v[:7])
            need.remove((t, p))
            assert m == x[t][p, 0] and j == jump[t, p] and r + u <= n
            assert b == x[t][p - 1, 1] + jump[t, p + 1]
            gap = int(t == EXCEPTION and p == 1)
            assert m == r + gap, (name(t), p, m, r, gap)
            if key == "even":
                extra = int(p == 2 and t in extended)
                assert u + extra == x[t][p - 1, 1], (name(t), p, b, u, x[t][p - 1, 1])
            operations[t, p] = r, u
        assert not need, need
    need = {
        t
        for t, w in x.items()
        if sum(t) in (15, 16)
        and w[sum(t) - 14, 1] + jump[t, sum(t) - 12] + w[sum(t) - 15, 2]
    }
    mixed = {}
    for t, v in rows("mixed" + prime, "mixed"):
        need.remove(t)
        b, r, n = map(int, v[:3])
        p = sum(t) - 13
        assert (
            b == r + jump[t, p + 1] == x[t][p - 1, 1] + jump[t, p + 1] + x[t][p - 2, 2]
            and n >= r
        ), (name(t), b, r, p)
        mixed[t] = r
    assert not need
    # Recompute every reachable even block without using the exceptional parent.
    parents = {
        EXCEPTION[:i] + (n - 1,) + EXCEPTION[i + 1 :]
        for i, n in enumerate(EXCEPTION)
        if i + 1 == len(EXCEPTION) or n > EXCEPTION[i + 1]
    }
    need = {
        t
        for t, p in operations
        if sum(t) == 16 and p == 2 and any(vertical(s, t) for s in parents)
    }
    for t, v in rows("omit" + prime, "op"):
        p, m, r, b, u, n, j = map(int, v[:7])
        need.remove(t)
        assert p == 2 and m == x[t][2, 0] and j == jump[t, p] and r + u <= n
        assert b == x[t][1, 1] + jump[t, 3]
        assert (r + int(defect(t)), u) == operations[t, p], (
            name(t),
            r,
            u,
            operations[t, p],
        )
    assert not need, need
    assert {name(t) for t in REGION if defect(t)} == set(
        "EDBBB EEBBB EDCBB FDBBB".split()
    )
    ideal = Counter()
    for t, w in x.items():
        for (p, q), m in w.items():
            assert m >= 0
            if m:
                ideal[t, sum(t) - p - q] += m
    need = {
        (t, p) for t, w in h.items() for p, n in enumerate(w) if n and sum(t) - p >= 12
    }
    primitive = Counter()
    deletion = {}
    for t, v in rows("delete" + prime, "primitive"):
        p, m, n = map(int, v[:3])
        need.remove((t, p))
        y = sum(t) - p
        assert h[t][p] == m and 0 <= n <= m
        if y % 2:
            assert n >= jump[t, p], (name(t), n, jump[t, p])
            n -= jump[t, p]
            deletion[t, p] = m - jump[t, p], n
            if n:
                primitive[t, y] = n
    assert not need
    for t in REGION:
        if ideal[t, 11]:
            primitive[t, 11] = ideal[t, 11]
    assert not any(n for (t, y), n in primitive.items() if y >= 15)
    print(
        "marks",
        sum(marks.values()),
        "operations",
        len(operations),
        "mixed",
        len(mixed),
        sum(mixed.values()),
        "identity total",
        sum(ideal.values()),
    )
    return base, x, jump, marks, operations, mixed, ideal, primitive, deletion, extended


def exact(base, x, jump):
    need = {t for t, w in base.items() if sum(t) % 2 and w[0][2]}
    scalar = {}
    for t, v in rows("rational", "rational"):
        n, m, h = map(int, v[:3])
        need.remove(t)
        assert n == 10 and (m, h) == base[t][0][::2]
        scalar[t] = h
    assert not need
    need = {
        t for t, w in x.items() if sum(t) % 2 == 0 and w[1, 0] + w[0, 1] + jump[t, 2]
    }
    need.add(EXCEPTION)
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
    assert one[EXCEPTION]["dimension"] == 14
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
    first = cancel("251")
    assert first == cancel("239")
    base, x, jump, marks, ops, mixed, ideal, primitive, delete, extended = first
    scalar, one = exact(base, x, jump)
    domain = Counter()
    for (s, y), n in ideal.items():
        if y != 11:
            continue
        for q in range(15 - sum(s)):
            for t, r in lr(s, (2,) + (1,) * q):
                if admitted(t):
                    domain[t] += n * r
    kernel = Counter({t: domain[t] - ideal[t, 13] + primitive[t, 13] for t in REGION})
    assert all(0 <= kernel[t] <= domain[t] for t in REGION)
    starts = generate(kernel)
    assert {name(t): m for t, m in starts.items()} == dict.fromkeys(
        "DCCBA ECCB EDCA EEC FDC EED".split(), 1
    )
    for t in starts:
        assert domain[t] - ideal[t, 13] == kernel[t]
    print(
        "quadratic products",
        sum(domain.values()),
        sum(kernel.values()),
        sum(domain.values()) - sum(kernel.values()),
    )
    roots = {}
    for y in (11, 13, 15):
        a = generate({t: ideal[t, y] for t in REGION})
        b = generate({t: primitive[t, y] for t in REGION})
        if y == 11:
            assert max(map(sum, a)) == y
        for t, r in b.items():
            roots[t, y] = r
        print(
            "length",
            y,
            "by degree",
            [
                (
                    d,
                    sum(ideal[t, y] for t in REGION if sum(t) == d),
                    sum(m for t, m in a.items() if sum(t) == d),
                    sum(primitive[t, y] for t in REGION if sum(t) == d),
                )
                for d in range(y, 17)
            ],
            "primitive seeds",
            [(name(t), r) for t, r in b.items()],
        )
    data = {}
    for t in REGION:
        if t not in base:
            continue
        z = dict(
            open=base[t],
            graded=sorted((p, q, r) for (p, q), r in x.get(t, {}).items() if r),
        )
        for field, part in [("jump", jump), ("operations", ops), ("deletions", delete)]:
            a = [[p, part[t, p]] for p in range(9) if (t, p) in part]
            if a:
                z[field] = a
        for field, part in [
            ("rational_top", scalar),
            ("rational_one_leg", one),
            ("mark_rank", marks),
            ("mixed_rank", mixed),
            ("extra_rank", extended),
        ]:
            if t in part:
                z[field] = part[t]
        if defect(t):
            z["restriction_codimension"] = 1
        if domain[t]:
            z["quadratic"] = [domain[t], kernel[t]]
        data[t] = z
    return ideal, primitive, roots, data


if __name__ == "__main__":
    certify()
