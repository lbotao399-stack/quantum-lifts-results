"""Rational rank bounds on every Taylor multiplicity, including terminal zero rows."""

from collections import Counter, defaultdict
import json
from spectrum import c
from spin import e, lr, allr


def name(t):
    return "".join(chr(i + 64) for i in t)


def shape(s):
    return tuple(ord(i) - 64 for i in s)


def vertical(s, t):
    return len(s) <= len(t) and all(
        a - b in (0, 1) for a, b in zip(t, s + (0,) * len(t))
    )


def split_translations(m):
    out = {}
    for t in sorted(c.diagrams(11), key=lambda a: (sum(a), a)):
        if sum(t) < 12:
            continue
        r = m.get(t, 0)
        for s, h in out.items():
            assert len(s) > 1
            if vertical(s, t):
                r -= h
        assert r >= 0, (t, r)
        if r:
            out[t] = r
    return out


def read(path, prefix):
    for line in open(path + ".log"):
        if line.startswith(prefix + " "):
            _, s, *v = line.split()
            yield shape(s), v


def reduction(prime):
    h = {}
    cells = {}
    for t, v in read("base" + prime, "e2"):
        assert t not in h
        v = list(map(int, v[: v.index("cpu")]))
        m, r, a = v[0::3], v[1::3], v[2::3]
        assert len(v) == 3 * (sum(t) - 11)
        assert m == [e[t].get(i, 0) for i in range(len(a))]
        assert min(r + a) >= 0 and not r[-1]
        assert all(x == y + r[i] + r[i - 1] for i, (x, y) in enumerate(zip(m, a)))
        h[t] = a
        cells[t] = list(zip(m, r, a))
    assert set(h) == {t for t, v in e.items() if v}
    x = allr(h)
    assert sum(sum(v.values()) for v in x.values()) == 9919
    # Only one positive hook is needed here. The q>1 diagnostic is optional mathematically.
    seen = set()
    jumps = Counter()
    for t, v in read("singleall" + prime, "delta"):
        p, m, n, r, zero, one, *more = map(int, v[:9])
        assert zero == 0 and n == one + sum(more) and m == x[t][p, 0]
        assert one == x[t][p - 2, 1] and 0 <= r <= min(m, n)
        if one:
            assert (t, p) not in seen
            seen.add((t, p))
        if r:
            assert (sum(t), p, n) == (18, 2, one)
            jumps[t] = r
    assert seen == {
        (t, p)
        for t, b in x.items()
        for p in range(2, sum(t) - 11)
        if b[p, 0] and b[p - 2, 1]
    }
    assert {name(t): n for t, n in jumps.items()} == dict(
        IFC=1, IED=1, HFD=1, HGC=1, GGD=1, HEE=2, GFE=2
    )
    marks = {}
    for t, v in read("scalarall" + prime, "scalar"):
        d, b, r, n = map(int, v[:4])
        assert t not in marks and d == sum(t) and n >= r == b == h[t][0] > 0
        marks[t] = r
    assert set(marks) == {t for t, a in h.items() if a[0] and not sum(t) % 2}
    operations = {}
    for key in ["even", "odd"]:
        need = {
            (t, p)
            for t, a in x.items()
            for p in range(1, sum(t) - 11)
            if ((sum(t), p) == (17, 2) if key == "odd" else not (sum(t) - p) % 2)
            and a[p, 0] + a[p - 1, 1]
        }
        for t, v in read(key + "all" + prime, "op"):
            p, b, r, a, u, n, f = map(int, v[:7])
            need.remove((t, p))
            assert n >= r + u and b == r == x[t][p, 0] - f and a == u == x[t][p - 1, 1]
            assert f == (jumps[t] if p == 2 else 0)
            operations[t, p] = (r, u)
        assert not need
    assert len(operations) == 525
    # Divide by the scalar products only on the odd lengths. There is no
    # transgression entering a zero-hook component of any of these lengths.
    primitive = Counter()
    expected = {
        (t, p) for t, v in h.items() for p, n in enumerate(v) if n and sum(t) - p >= 14
    }
    for t, v in read("deleteall" + prime, "primitive"):
        p, m, n = map(int, v[:3])
        expected.remove((t, p))
        assert 0 <= n <= m == h[t][p]
        if (sum(t) - p) % 2:
            primitive[t, sum(t) - p] = n
    assert not expected
    for t, a in x.items():
        if jumps[t]:
            a[0, 1] -= jumps[t]
            a[2, 0] -= jumps[t]
        assert min(a.values()) >= 0
    ideal = Counter()
    for t, a in x.items():
        for (p, q), m in a.items():
            ideal[t, sum(t) - p - q] += m
        primitive[t, 13] = ideal[t, 13]
    assert not any(n for (t, y), n in primitive.items() if y == 17)
    assert sum(ideal.values()) == 9901
    print(
        "prime",
        prime,
        "shapes",
        len(cells),
        "marks",
        sum(marks.values()),
        "operations",
        len(operations),
        "hook rank",
        sum(jumps.values()),
        "ideal bound",
        sum(ideal.values()),
    )
    return cells, x, jumps, marks, operations, ideal, primitive


def rational(cells, x, jumps):
    need = {t for t, v in cells.items() if v[0][2] and sum(t) % 2}
    top = {}
    for t, v in read("rational", "rational"):
        need.remove(t)
        n, m, h = map(int, v[:3])
        assert n == 12 and (m, h) == cells[t][0][::2]
        top[t] = h
    assert len(top) == 29 and sum(top.values()) == 42 and not need
    need = {
        t for t, a in x.items() if sum(t) in (16, 18) and a[1, 0] + a[0, 1] + jumps[t]
    }
    one = {}
    for line in open("one.log"):
        v = line.split()
        if not v:
            continue
        if v[0] == "matrix":
            t = shape(v[1].split(".")[0])
            n, k, m, nnz, bits = map(int, v[2:7])
            gauge = []
        if v[0] == "gauge":
            assert shape(v[1]) == t
            gauge.append(list(map(int, v[2:5])))
        if v[0] == "verified":
            assert t == shape(v[1])
            need.remove(t)
            r, h, diff = map(int, v[2:5])
            (width, b, _), (c0, g, rem) = gauge
            assert width == n and b == c0 and r + h == rem == n + k - g
            assert b - g == cells[t][0][2] and r <= m
            assert diff == h - k == x[t][1, 0] - jumps[t]
            a = x[t][0, 1] + jumps[t]
            assert a <= k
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
    assert not need and len(one) == 43
    print(
        "rational",
        len(top),
        sum(top.values()),
        "one leg",
        len(one),
        sum(v["dimension"] for v in one.values()),
    )
    return top, one


def products(ideal, primitive):
    domain = Counter()
    for (s, y), n in ideal.items():
        if not n or y != 13:
            continue
        for q in range(17 - sum(s)):
            for t, h in lr(s, (2,) + (1,) * q):
                domain[t] += n * h
    kernel = Counter()
    for t in c.diagrams(11):
        kernel[t] = domain[t] - (ideal[t, 15] - primitive[t, 15])
        assert 0 <= kernel[t] <= domain[t]
    k = split_translations(kernel)
    assert {name(t): v for t, v in k.items()} == dict.fromkeys(
        "EDCBA EECB EEDA FED GEC".split(), 1
    )
    for t, n in k.items():
        assert n == domain[t] - ideal[t, 15]
    print(
        "quadratic domain",
        sum(domain.values()),
        "product",
        sum(domain.values()) - sum(kernel.values()),
        "kernel",
        sum(kernel.values()),
    )
    return domain, kernel


def certify():
    a = reduction("251")
    assert reduction("239") == a
    cells, x, jumps, marks, op, ideal, primitive = a
    top, one = rational(cells, x, jumps)
    domain, kernel = products(ideal, primitive)
    init = {}
    for y in (13, 15, 17):
        full = split_translations({t: m for (t, z), m in ideal.items() if z == y})
        roots = split_translations({t: m for (t, z), m in primitive.items() if z == y})
        assert all(sum(t) <= (13 if y == 13 else 17 if y == 15 else 18) for t in full)
        print(
            "length",
            y,
            "all",
            sum(n for (t, r), n in ideal.items() if r == y),
            "new by degree",
            dict(
                Counter(
                    {
                        d: sum(n for t, n in full.items() if sum(t) == d)
                        for d in range(y, 19)
                    }
                )
            ),
            "mod products",
            sum(n for (t, r), n in primitive.items() if r == y),
            "roots",
            [(name(t), n) for t, n in roots.items()],
        )
        for t, h in roots.items():
            init[t, y] = h
    data = {}
    for t in c.diagrams(11):
        item = {}
        if t in cells:
            item["base"] = cells[t]
        if t in x:
            item["graded"] = sorted((p, q, n) for (p, q), n in x[t].items() if n)
        if jumps[t]:
            item["rank_one_hook"] = jumps[t]
        if t in marks:
            item["mark_rank"] = marks[t]
        ops = [[p, *op[t, p]] for p in range(1, 7) if (t, p) in op]
        if ops:
            item["operation"] = ops
        if t in top:
            item["rational_top"] = top[t]
        if t in one:
            item["rational_one_leg"] = one[t]
        if domain[t]:
            item["quadratic"] = [domain[t], kernel[t]]
        data[t] = item
    return ideal, primitive, init, data


if __name__ == "__main__":
    certify()
