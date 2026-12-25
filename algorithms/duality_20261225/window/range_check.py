"""All right spins and both level parities through transverse degree eight."""

import csv
import gzip
import io
import sys
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations
from flint import fmpz_poly

from charges import ALG, HERE, blocks, code, all_types, base, domain, sizes
from resolution import back, build, neighbours, primitive, read_minors, shift, special
from series import X, common, numerators


def core(r, by):
    """All transposed Taylor diagrams, including the scalar and lower ends."""
    loss, added, inc, simple, left = (
        Counter(),
        Counter(),
        Counter(),
        Counter(),
        Counter(),
    )
    frames = {}
    for s in range(6):
        types = {t for t in all_types(r, s) if sum(t[3:]) <= 2 * s}
        if s < 5:
            assert types == domain(r, s)
        for t in sorted(types):
            for g in "BC":
                if s == 5:
                    h = [
                        int(
                            len(t) <= (3 if g == "B" else 5)
                            and all(not x % 2 for x in t)
                        )
                    ]
                else:
                    n = sizes(g, r, t)
                    a = by[g, r, s, t]
                    h = [x - a[i - 1] - a[i] for i, x in enumerate(n)]
                for i, m in enumerate(h):
                    y = 2 * r + 2 + i
                    e = sum(t) - y
                    assert m >= 0
                    if i % 2:
                        if m:
                            assert g == "B" and t[2] >= 3
                            u = shift(t)
                            survivor = int(t == primitive(r) and e == 1)
                            inc[u, e] += m - survivor
                            added[g, t, e + 1] = m
                            if survivor:
                                left[t, e + 1] = 1
                    else:
                        q = int(g == "C" and i == 2 and neighbours(t, r))
                        assert m >= q
                        loss[g, t, e] = m - q
                        if q:
                            added[g, t, e + 1] = 1
                            if t in special(r):
                                simple[back(t), e + 1] = 1
            frames[t] = s
    assert all(t in frames for t, e in inc + simple)
    assert len(simple) == 3 and len(left) == 1
    for t, s in frames.items():
        for e in range(7):
            assert loss["B", t, e] + inc[t, e] == loss["C", t, e] - simple[t, e], (
                r,
                s,
                t,
                e,
                loss["B", t, e],
                inc[t, e],
                loss["C", t, e],
                simple[t, e],
            )
            if added["C", t, e]:
                assert added["C", t, e] == simple[back(t), e] + left[back(t), e]
            if added["B", t, e]:
                assert added["B", t, e] == inc[shift(t), e - 1] + left[t, e]
    # The two scalar tests for the exterior-pair calculation.
    a = 2 * r - 4
    assert inc[(a, 2, 2, 2, 2), 0] == 2 and inc[(a + 1, 2, 2, 2, 1), 0] == 1
    assert inc[(a + 1, 2, 2, 2, 2), 1] == 4
    assert added["B", primitive(r), 2] == 5
    assert sizes("B", r, shift(primitive(r))) == (18, 47, 37, 7)
    assert sizes("C", r, shift(primitive(r))) == (34, 93, 83, 18)
    b5 = base("B")[shift(primitive(5))]
    assert b5["stable"][14] - b5["stable_image"][14] == 1
    for g in "BC":
        assert sizes(g, r, (2 * r, 4, 1, 1)) == sizes(
            g, min(r, 6), (2 * min(r, 6), 4, 1, 1)
        )
    assert inc[primitive(r), 2] == 5 and loss["B", primitive(r), 2] == 8
    assert loss["C", primitive(r), 2] == 13 and loss["C", shift(primitive(r)), 1] == 5
    test_products(r, added)
    print("diagrams", r, *[sum(x == s for x in frames.values()) for s in range(6)])
    return loss, added, inc, simple, left


def chamber(j):
    # Twice each conserved weight, including the right magnetic spin.
    for c in range(j % 2, 9, 2):
        for b in range(c, 17 - c, 2):
            a = j - b - c
            if a < b:
                continue
            for k in range(j % 2, c + 1, 2):
                yield (a, b, c, k)


def weights(a, b, c, k):
    for h in range(k, c + 1, 2):
        yield (a - h) // 2, (b - h) // 2, (c - h) // 2, (h + k) // 2, (h - k) // 2


@cache
def series(b, c, k):
    poly = [fmpz_poly() for _ in range(9)]
    for w in weights(b, b, c, k):
        # The first weight b is a dummy. Transverse powers fix the offsets.
        m = sum(w[1:]) + sum(w[3:]) // 2
        for e, p in enumerate(numerators(w[1:])):
            poly[e] += p * X**m
    return tuple(poly)


@cache
def universal(j, b, c, k):
    n = j // 2
    return tuple(
        sum(
            int(v) * common((n - power) // 2, (b + c) // 2)
            for power, v in enumerate(p)
            if (n - power) % 2 == 0
        )
        for p in series(b, c, k)
    )


def native(r, label, correction):
    a, b, c, k = label
    j = a + b + c
    u = universal(j, b, c, k)
    result = [[n, n, 0, 0, n, 0, 0] for n in u]
    if j < 4 * r + 4:
        return result
    loss, added, inc, simple, left = correction
    for w in weights(*label):
        s = 2 * r + 7 - sum(w)
        if s > 5:
            continue
        assert 0 <= s and sum(w[3:]) <= 2 * s
        for t in all_types(r, s):
            m = blocks.multiplicity(t, w)
            if not m:
                continue
            assert sum(t[3:]) <= sum(w[3:])
            if s < 5:
                assert t in domain(r, s)
            for e in range(7 - s):
                v = result[e]
                v[1] += m * (added["B", t, e] - loss["B", t, e])
                v[2] += m * inc[t, e]
                v[3] += m * (added["B", t, e] - left[t, e])
                v[4] += m * (added["C", t, e] - loss["C", t, e])
                v[5] += m * simple[t, e]
                v[6] += m * left[t, e]
    return result


def compact(magnetic):
    tops = {}
    for label in magnetic:
        a, b, c, k = label
        v = [[0] * 7 for _ in range(9)]
        for perm in permutations(range(3)):
            w = tuple(x + 2 * (perm[i] - i) for i, x in enumerate((a, b, c)))
            if min(w) < 0:
                continue
            sign = (-1) ** sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :])
            for q in (k, k + 2):
                key = tuple(sorted(w, reverse=True)) + (q,)
                if q > key[2]:
                    continue
                for e, row in enumerate(magnetic[key]):
                    for col, h in enumerate(row):
                        v[e][col] += h * (sign if q == k else -sign)
        assert min(map(min, v)) >= 0
        tops[label] = v
    # Invert using the two entries in the interlacing row below the triple.
    for (x, y, z, p), rows in magnetic.items():
        out = [[0] * 7 for e in range(9)]
        for (a, b, c, k), v in tops.items():
            if p > k or a < x or c > z:
                continue
            lo = max(b, x, x + y - b)
            hi = min(a, x + y - c)
            m = max((hi - lo) // 2 + 1, 0)
            if m:
                for e, row in enumerate(v):
                    for col, n in enumerate(row):
                        out[e][col] += m * n
        assert out == rows, (x, y, z, p)
    return tops


def reference(r):
    root = (
        ALG
        / ("so7_sp3_window_20261221" if r == 3 else "so9_sp4_window_20261221")
        / "data"
    )
    out = {}
    for name in ["physical-magnetic", "physical-compact", "marked"]:
        tab = {}
        with gzip.open(root / (name + ".csv.gz"), "rt") as f:
            rows = csv.reader(f)
            next(rows)
            for row in rows:
                if name == "marked":
                    j, _, a, b, c, e, k, *v = map(int, row)
                    a, b, c = a + e, b + e, c + e
                else:
                    j, a, b, c, k, e, *v = map(int, row)
                if j <= 4 * r + 14 and a >= b >= c >= k >= 0 and b + c <= 16:
                    assert a + b + c == j and (a, b, c, k, e) not in tab
                    tab[a, b, c, k, e] = v
        out[name] = tab
    return out


def small(j, ref):
    result = {}
    for label in chamber(j):
        a, b, c, k = label
        v = []
        for e, n in enumerate(universal(j, b, c, k)):
            key = (*label, e)
            z = ref["marked"].pop(key, [0] * 7)
            w = ref["physical-magnetic"].pop(key, [0] * 13)
            assert n == z[1] == z[2] + z[3]
            assert w[8] == w[7] == z[0] == z[3] + z[6]
            assert z[3] == z[4] + z[5] and w[11] == z[6] and w[12] == z[5] + z[6]
            v.append([n, w[0], w[3], w[4], w[8], z[5], z[6]])
        result[label] = v
    return result


def dimension(a, b, c, k):
    numer = ((a - b) // 2 + 1) * ((a - c) // 2 + 2) * ((b - c) // 2 + 1) * (k + 1)
    assert not numer % 2
    return numer // 2


def test_level(r, j, correction, ref):
    if ref is None:
        m = {u: native(r, u, correction) for u in chamber(j)}
    else:
        m = small(j, ref)
    tops = compact(m)
    total = Counter()
    for label, v in tops.items():
        for e, row in enumerate(v):
            n, h, inc, out, end, gain, rest = row
            assert end == h - inc - out and end >= rest + gain
            assert inc == (v[e + 1][3] if e < 8 else 0)
            assert rest == int(j == 4 * r + 14 and label[1:] == (8, 8, 0) and e == 2)
            assert gainer(j - 4 * r, e, gain)
            if ref:
                x = ref["physical-compact"].pop((*label, e), [0] * 13)
                assert row[1:5] == [x[i] for i in [0, 3, 4, 8]]
                assert x[11:] == [rest, rest + gain]
            for col, k in enumerate(row):
                total[col] += dimension(*label) * k
    assert total[2] == total[3]
    return tops, total


def gainer(offset, e, n):
    return n == 0 or (offset in (12, 13, 14) and e in (2, 3))


def run(r, by):
    small_rank = r < 5
    correction = None if small_rank else core(r, by)
    ref = reference(r) if small_rank else None
    acc = Counter()
    tables = {}
    for j in range(4 * r + 15):
        v, a = test_level(r, j, correction, ref)
        acc.update(a)
        if j >= 4 * r + 4:
            tables[j - 4 * r] = v
            print("range", r, j, *[a[i] for i in range(7)])
    print("through", r, *[acc[i] for i in range(7)])
    if small_rank:
        assert all(not any(map(any, tab.values())) for tab in ref.values())
    return tables


def test_products(r, added):
    from scalars import strips, even

    t = primitive(r)
    # Each positive trace costs at least two letters. One added quadratic
    # hook has (2,1) = (2)(1) - (3) in the representation ring.
    q = Counter()
    for v in strips(t, 2):
        m = added["B", v, 2]
        if m:
            q[v, 2] = m
    for v in strips(t, 1):
        for w in strips(v, 2):
            q[w, 1] += added["B", w, 1]
    for w in strips(t, 3):
        q[w, 1] -= added["B", w, 1]
    assert +q == Counter(
        {
            ((2 * r - 2, 3, 3), 2): 1,
            ((2 * r - 3, 3, 3, 1), 2): 1,
            ((2 * r - 4, 3, 3, 2), 2): 1,
            ((2 * r - 3, 3, 3), 1): 1,
        }
    )
    assert min(q.values()) >= 0
    # A final translation after the quartic action can only use one parent.
    via = [(v, w) for v in strips(t, 1) for w in strips(v, 3) if even(w)]
    assert {x for x, _ in via} == {(2 * r - 2, 3, 2, 2)}
    assert {y for _, y in via} == {(2 * r - 4, 2, 2, 2), (2 * r - 2, 2, 2)}

    # Incoming product relations at the two bottoms, without any shift rule.
    def label(u, y):
        h = sum(u[3:])
        return (*(2 * x + h for x in (u + (0,) * 3)[:3]), u[3:].count(1), sum(u) - y)

    goal = label(t, 2 * r + 4)
    assert goal == label(shift(t), 2 * r + 3)
    allowed = [
        u
        for s in range(6)
        for u in all_types(r, s)
        if not sum(u) % 2 and label(u, sum(u) - 2) == goal
    ]
    assert allowed == [t]
    print(
        "products",
        r,
        *[f"{code(u)}.{e}={k}" for (u, e), k in sorted((+q).items())],
        "via",
        code(via[0][0]),
    )


def signature(tables):
    return {
        (j, b, c, k, e): (n - h, inc, out, n - end, gain, left)
        for j, table in tables.items()
        for (a, b, c, k), v in table.items()
        for e, (n, h, inc, out, end, gain, left) in enumerate(v)
    }


def polynomials(tables):
    t = fmpz_poly([0, 1])
    values = {}
    for (j, b, c, k, e), v in signature(tables).items():
        a = 4 * t + j - b - c
        p = (a - b + 2) * (a - c + 4) * (b - c + 2) * (k + 1)
        assert all(not u % 16 for u in p)
        dim = p // 16
        for col, n in enumerate(v):
            values[j, col] = values.get((j, col), fmpz_poly()) + n * dim
    for j in sorted(tables):
        assert values[j, 1] == values[j, 2]
        assert values[j, 4] == {12: 1, 13: 6, 14: 18}.get(j, 0) * (t - 1) * (2 * t - 1)
        assert values[j, 5] == int(j == 14) * (t - 2) * (2 * t - 3)
        print("polynomials", j, *[str(values[j, i]) for i in (2, 3, 4, 5)], sep=" | ")
    print(
        "sum polynomials",
        *[str(sum(values[j, i] for j in tables)) for i in (2, 3, 4, 5)],
        sep=" | ",
    )
    return values


def audit(tables):
    # Compare to the separate highest-level program in its original labels.
    seen = set()
    with (HERE / "spins.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        next(reader)
        for line in reader:
            r = int(line[0])
            if line[1] != "compact":
                continue
            a, b, c, k, e, *v = map(int, line[2:])
            label = 2 * a, 2 * b, 2 * c, 2 * k
            assert tables[r][14][label][e] == v
            seen.add((r, label, e))
    assert len(seen) == 9 * sum(len(v[14]) for v in tables.values())
    print("common compact entries", len(seen))
    stable = signature(tables[9])
    for r in range(5, 9):
        prior = signature(tables[r])
        changes = Counter()
        for key, row in stable.items():
            a = prior.get(key, (0,) * 6)
            for i, (x, y) in enumerate(zip(a, row, strict=True)):
                if x != y:
                    changes[i] += 1
        print("rank", r, "differences from rank nine", *[changes[i] for i in range(6)])
        assert not changes[4] and not changes[5]
        if r >= 7:
            assert not changes[2] and not changes[1]
    return polynomials(tables[9])


def write_csv(tables, write):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(
        "rank level 2a 2b 2c 2JR excess universal B_classical B_in B_out C_classical_and_survivors C_simple outside_products".split()
    )
    for r, table in sorted(tables.items()):
        for j, lines in sorted(table.items()):
            if j == 14:
                continue
            for key, v in sorted(lines.items()):
                for e, row in enumerate(v):
                    if any(row):
                        writer.writerow((r, 4 * r + j, *key, e, *row))
    path = HERE / "lower.csv"
    data = buf.getvalue().encode("ascii")
    if write:
        path.write_bytes(data)
    assert path.read_bytes() == data
    print(path.name, len(data.splitlines()) - 1, sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise RuntimeError("enable assertions")
    by = build(read_minors(), 9)
    tables = {r: run(r, by) for r in range(3, 10)}
    audit(tables)
    write_csv(tables, bool(sys.argv[1:]))
