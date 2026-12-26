"""All left spins, all contributing compact modules, and both lower-rank controls."""

import sys
import csv
import gzip
import io
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations, product
from math import comb
from flint import fmpz_poly

from charges import ALG, HERE, main as magnetic, blocks, previous
from resolution import verify
from series import X, common, hooks, numerators


def chamber(r):
    return [
        (b, c, k)
        for b in range(9)
        for c in range(b + 1)
        if b + c <= 8 and 2 * r + 7 - b - c >= b
        for k in range(c + 1)
    ]


@cache
def series(b, c, k):
    poly = [fmpz_poly() for _ in range(9)]
    for s in range(k, c + 1):
        for e, p in enumerate(numerators((b - s, c - s, s + k, s - k))):
            poly[e] += p * X ** (b + c + s)
    # Extract odd powers for 2r+7, then strip the initial x.
    return [fmpz_poly(list(p)[1::2]) for p in poly]


def universal(r, b, c, k):
    return tuple(
        sum(int(n) * common(r + 3 - i, b + c) for i, n in enumerate(p))
        for p in series(b, c, k)
    )


def direct(r, b, c, k):
    """Direct graded products of tableau weights, without a logarithm."""
    targets = [
        (2 * r + 7 - b - c - s, b - s, c - s, s + k, s - k) for s in range(k, c + 1)
    ]
    allowed = set()
    for t in targets:
        allowed.update(product(*(range(x + 1) for x in t)))
    poly = Counter({(0,) * 6: 1})
    for y in range(2 * r + 6, 1, -2):
        for e in range(min(b + c, 2 * r + 7 - y) + 1):
            for w, n in blocks.weights((y,) + (1,) * e).items():
                if w not in allowed:
                    continue
                assert n == hooks(w, e)
                odd = sum(w[:3]) % 2
                for u, h in list(poly.items()):
                    for j in range(1, (n if odd else 2 * r + 7) + 1):
                        v = tuple(x + j * z for x, z in zip(u, w))
                        if v not in allowed:
                            break
                        poly[v + (u[-1] + j * e,)] += h * (
                            comb(n, j) if odd else comb(n + j - 1, j)
                        )
    return tuple(sum(poly[t + (e,)] for t in targets) for e in range(9))


@cache
def terms(r, b, c, k):
    result = {}
    for s in range(k, c + 1):
        w = (2 * r + 7 - b - c - s, b - s, c - s, s + k, s - k)
        for t in magnetic(r, s):
            n = blocks.multiplicity(t, w)
            if n:
                result[t] = n
    return result


def large(r, results):
    loss, outside, hit, gain, extra = results
    out = {}
    for b, c, k in chamber(r):
        w = terms(r, b, c, k)
        if r >= 7:
            assert terms(r - 1, b, c, k) == {previous(t): m for t, m in w.items()}
        for e, h in enumerate(universal(r, b, c, k)):

            def total(a, *prefix):
                return sum(m * a[(*prefix, t, e)] for t, m in w.items())

            cb = h - total(loss, "B") + total(outside, "B")
            cc = h - total(loss, "C") + total(outside, "C")
            inc = total(hit)
            left = total(extra)
            rank = total(outside, "B") - left
            new = total(gain)
            assert left == total(outside, "C") - new
            out[b, c, k, e] = h, cb, inc, rank, cc, new, left
    return out


def small(r):
    src = ALG / ("so7_sp3_window_20261221" if r == 3 else "so9_sp4_window_20261221")
    j = 4 * r + 14
    native, marked, compact = {}, {}, {}
    for book, name in [
        (native, "physical-magnetic"),
        (marked, "marked"),
        (compact, "physical-compact"),
    ]:
        with gzip.open(src / "data" / (name + ".csv.gz"), "rt") as f:
            reader = csv.reader(f)
            next(reader)
            for row in reader:
                if int(row[0]) != j:
                    continue
                if book is marked:
                    _, _, x, y, z, e, v, *a = map(int, row)
                    x, y, z = x + e, y + e, z + e
                else:
                    _, x, y, z, v, e, *a = map(int, row)
                if x >= y >= z >= v >= 0 and y + z <= 16:
                    assert x + y + z == j and not (x | y | z | v) % 2
                    key = y // 2, z // 2, v // 2, e
                    assert key not in book
                    book[key] = tuple(a)
    out = {}
    for line in chamber(r):
        for e, h in enumerate(universal(r, *line)):
            at = (*line, e)
            v = marked.pop(at, (0,) * 7)
            w = native.pop(at, (0,) * 13)
            assert h == v[1] == v[2] + v[3] and v[0] == w[8] == w[7] == v[3] + v[6]
            assert v[3] == v[4] + v[5] and w[11] == v[6] and w[12] == v[5] + v[6]
            out[at] = h, w[0], w[3], w[4], w[8], v[5], v[6]
    assert not native and not any(any(x) for x in marked.values())
    return out, compact


def compact(r, a, ref):
    out = {}
    for b, c, k, e in a:
        row = [0] * 7
        for p in permutations(range(3)):
            w = tuple(n + p[i] - i for i, n in enumerate((2 * r + 7 - b - c, b, c)))
            if min(w) < 0:
                continue
            sign = (-1) ** sum(i > j for h, i in enumerate(p) for j in p[h + 1 :])
            _, y, z = sorted(w, reverse=True)
            for spin in (k, k + 1):
                if spin > z:
                    continue
                for i, n in enumerate(a[y, z, spin, e]):
                    row[i] += sign * (-1) ** (spin - k) * n
        assert min(row) >= 0
        if ref is not None:
            orig = ref.pop((b, c, k, e), (0,) * 13)
            assert row[1:5] == [orig[i] for i in (0, 3, 4, 8)]
            assert row[6] == orig[11] and row[5] + row[6] == orig[12]
        out[b, c, k, e] = tuple(row)
    assert not ref
    return out


def invert(r, a, tops):
    out = Counter()
    for (b, c, k, e), row in tops.items():
        if not any(row):
            continue
        h = 2 * r + 7 - b - c
        for y, z, j in chamber(r):
            if j > k:
                continue
            x = 2 * r + 7 - y - z
            m = sum(
                i + q == x + y and q <= x <= i
                for i in range(b, h + 1)
                for q in range(c, b + 1)
            )
            if m:
                for col, n in enumerate(row):
                    out[y, z, j, e, col] += m * n
    for key, row in a.items():
        assert row == tuple(out[(*key, i)] for i in range(7))


def validate(r, table, tops):
    total = Counter()
    for key, row in table.items():
        b, c, k, e = key
        u, before, inc, rank, end, simple, left = row
        assert 0 <= end == before - inc - rank and simple + left <= end
        assert inc == (table[b, c, k, e + 1][3] if e < 8 else 0)
        assert not rank or e
        if tops:
            a = 2 * r + 7 - b - c
            dim = (a - b + 1) * (a - c + 2) * (b - c + 1) * (2 * k + 1) // 2
            for i, n in enumerate(row):
                total[i] += n * dim
            if rank or simple or left:
                print("top", r, b, c, k, e, rank, simple, left)
            assert left == int((b, c, k, e) == (4, 4, 0, 2)), (r, key, row)
    if tops:
        assert total[2] == total[3] and total[6] == (r - 2) * (2 * r - 3)
        print("sum", r, *[total[i] for i in range(7)])
    else:
        print("magnetic", r, "ranks", *[table[4, 4, 0, e][3] for e in range(4, 0, -1)])
        for e in (3, 2, 1):
            print("weight", r, e, *table[4, 4, 0, e])
    return total


def rows(data):
    for r in range(3, 10):
        if r <= 4:
            table, ref = small(r)
        elif r in data:
            table = large(r, data[r])
            ref = None
        else:
            continue
        highest = compact(r, table, ref)
        invert(r, table, highest)
        validate(r, table, False)
        validate(r, highest, True)
        yield r, table, highest


def run(write):
    results = verify()
    for test in [(4, 4, 4, 0), (5, 5, 3, 2), (6, 6, 2, 1), (5, 4, 4, 4)]:
        assert direct(*test) == universal(*test)
        print("direct product agrees", *test)
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(
        "rank kind first second third JR excess universal B_classical B_in B_out C_classical_and_survivors C_simple outside_products".split()
    )
    for r, table, tops in rows(results):
        for kind, book in (("magnetic", table), ("compact", tops)):
            for (b, c, k, e), v in sorted(book.items()):
                writer.writerow((r, kind, 2 * r + 7 - b - c, b, c, k, e, *v))
    data = buf.getvalue().encode("ascii")
    path = HERE / "spins.csv"
    if write:
        path.write_bytes(data)
    assert data == path.read_bytes()
    print("spins.csv", len(data.splitlines()) - 1, sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise RuntimeError("enable assertions")
    run(bool(sys.argv[1:]))
