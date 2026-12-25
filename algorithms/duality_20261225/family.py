"""All spins and compact components in the fixed-charge comparison."""

import csv
import gzip
import io
import sys
from collections import Counter
from hashlib import sha256
from itertools import permutations
from pathlib import Path

import series as chars
from occupied import LOSSES

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
sys.path.insert(0, str(ALG / "so_sp_magnetic_20261223"))
import verify as previous  # noqa: E402
from blocks import census, dims, multiplicity  # noqa: E402
from blocks import previous as drop  # noqa: E402


def chamber(r):
    # First flavour is 2r+6-b-c, right magnetic spin is k.
    return [
        (b, c, k)
        for b in range(8)
        for c in range(b + 1)
        if b + c <= 7 and 2 * r + 6 - b - c >= b
        for k in range(c + 1)
    ]


def ideals(r, result):
    losses, outside = Counter(), Counter()
    for s in range(4):
        for t in census(r, s):
            for group in "BC":
                n = dims(group, r, s, t)
                ranks = result[group, r, s, t]
                for i, size in enumerate(n):
                    y = 2 * r + 2 + i
                    h = size - ranks[i - 1] - ranks[i]
                    m = previous.special(group, r, s, t, y)
                    assert h >= m
                    e = sum(t) - y
                    losses[group, t, e] = h - m
                    outside[group, t, e + 1] = m
    # Each extra orthogonal source is paired to a stable target. At C there
    # is instead a divided marker for each missing symplectic input.
    incoming, divide = Counter(), Counter()
    for (g, t, e), m in (+outside).items():
        if g == "B":
            assert t[2] >= 3 and e > 0
            u = tuple(k - 1 for k in t[:3]) + (2,) + t[3:]
            incoming[u, e - 1] += m
        else:
            assert (t, e, m) == ((2 * r - 1, 2, 2, 2), 2, 1)
            u = tuple(k + 1 for k in t[:3])
            divide[u, e] += m
    assert (sum(incoming.values()), sum(divide.values())) == (12, 1)
    for key, value in (incoming + divide).items():
        assert ("B", *key) in losses and value > 0
    for g, t, e in losses:
        assert losses["B", t, e] + incoming[t, e] == losses["C", t, e] - divide[t, e]
    observed = Counter()
    for (group, t, e), n in losses.items():
        s = 2 * r + 6 - sum(t)
        assert len(t) < 3 or t[2] <= 3
        if group == "C" and n:
            observed[s, e] += n * census(r, s)[t]
    assert observed == Counter({k: v[r - 5] for k, v in LOSSES.items()})
    return losses, outside, incoming, divide


def weights(r, b, c, k):
    # Same data as in the (4,3,0) census, selecting multiplicities anew.
    for s in range(k, c + 1):
        goal = (2 * r + 6 - b - c - s, b - s, c - s, s + k, s - k)
        for t in census(r, s):
            n = multiplicity(t, goal)
            if n:
                yield t, n


def large(r, records):
    losses, outside, incoming, divide = records
    answer = {}
    for b, c, k in chamber(r):
        stable = chars.dimensions(r, b, c, k)
        terms = dict(weights(r, b, c, k))
        for e, u in enumerate(stable):
            loss, diff = {}, {}
            for g in "BC":
                loss[g] = sum(n * losses[g, t, e] for t, n in terms.items())
                diff[g] = sum(n * outside[g, t, e] for t, n in terms.items())
            entered = sum(n * incoming[t, e] for t, n in terms.items())
            new = sum(n * divide[t, e] for t, n in terms.items())
            assert new == diff["C"]
            assert new == int(e == 2 and k == 0 and c == 3 and b in (3, 4))
            assert 0 <= loss["B"] + entered == loss["C"] - new <= u
            answer[b, c, k, e] = (
                u,
                u - loss["B"] + diff["B"],
                entered,
                diff["B"],
                u - loss["C"] + new,
                new,
            )
    return answer


def small(r):
    root = ALG / ("so7_sp3_window_20261221" if r == 3 else "so9_sp4_window_20261221")
    j = 4 * r + 12
    native, marked, compact = {}, {}, {}
    for book, filename in (
        (native, "physical-magnetic"),
        (marked, "marked"),
        (compact, "physical-compact"),
    ):
        with gzip.open(root / "data" / (filename + ".csv.gz"), "rt") as f:
            reader = csv.reader(f)
            next(reader)
            for line in reader:
                if int(line[0]) != j:
                    continue
                if book is marked:
                    _, _, x, y, z, e, v, *row = map(int, line)
                    x, y, z = x + e, y + e, z + e
                else:
                    _, x, y, z, v, e, *row = map(int, line)
                if x >= y >= z >= v >= 0 and y + z <= 14:
                    assert x + y + z == j and not (x | y | z | v) % 2
                    key = (y // 2, z // 2, v // 2, e)
                    assert key not in book
                    book[key] = tuple(row)
    answer = {}
    for u in chamber(r):
        for e, h in enumerate(chars.dimensions(r, *u)):
            key = (*u, e)
            m = marked.pop(key, (0,) * 7)
            a = native.pop(key, (0,) * 13)
            assert h == m[1] and m[0] == m[3] == a[8] == a[7] == m[4] + m[5]
            assert m[6] == a[11] == 0 and a[12] == m[5]
            answer[key] = h, a[0], a[3], a[4], a[8], m[5]
    assert not native and not any(any(x) for x in marked.values())
    return answer, compact


def irreps(r, table, reference=None):
    out = {}
    for b, c, k, e in table:
        a = 2 * r + 6 - b - c
        row = [0] * 6
        for p in permutations(range(3)):
            mu = [n + p[i] - i for i, n in enumerate((a, b, c))]
            sign = (-1) ** sum(u > v for i, u in enumerate(p) for v in p[i + 1 :])
            if min(mu) < 0:
                continue
            _, y, z = sorted(mu, reverse=True)
            assert y + z <= b + c
            for spin in (k, k + 1):
                if spin > z:
                    continue
                value = table[y, z, spin, e]
                for j, n in enumerate(value):
                    row[j] += sign * (-1) ** (spin - k) * n
        assert min(row) >= 0
        if reference is not None:
            line = reference.pop((b, c, k, e), (0,) * 13)
            assert row[1:] == [line[i] for i in (0, 3, 4, 8, 12)]
        out[b, c, k, e] = tuple(row)
    assert not reference
    return out


def inverse(r, table, highest):
    # Gelfand-Tsetlin restriction to one weight (including the JR test).
    check = Counter()
    for (b, c, k, e), v in highest.items():
        a = 2 * r + 6 - b - c
        for y, z, spin in chamber(r):
            if spin > k:
                continue
            x = 2 * r + 6 - y - z
            m = sum(
                i + j == x + y and j <= x <= i
                for i in range(b, a + 1)
                for j in range(c, b + 1)
            )
            if m:
                for h, n in enumerate(v):
                    check[y, z, spin, e, h] += m * n
    for key, v in table.items():
        assert v == tuple(check[(*key, i)] for i in range(6))


def inspect(r, values, label):
    sums = Counter()
    for key, row in values.items():
        b, c, k, e = key
        a = 2 * r + 6 - b - c
        d = (a - b + 1) * (a - c + 2) * (b - c + 1) * (2 * k + 1) // 2
        u, so, inc, out, sp, gain = row
        assert 0 <= sp == so - inc - out <= u and 0 <= gain <= sp
        assert out == (values[b, c, k, e - 1][2] if e else 0)
        if e == 7:
            assert not inc
        if label == "compact":
            for i, n in enumerate(row):
                sums[i] += n * d
            if out or gain:
                print(
                    "  flavour",
                    a,
                    b,
                    c,
                    "JR",
                    k,
                    "2JL",
                    e,
                    "rank out",
                    out,
                    "new",
                    gain,
                )
    if label == "compact":
        assert sums[5] == (r - 1) * (2 * r - 1)
        assert (
            sums[2] == sums[3] == {3: 148, 4: 855}.get(r, 160 * r * r - 456 * r + 281)
        )
        if r >= 5:
            assert {
                (b, c, k, e): x[3] for (b, c, k, e), x in values.items() if x[3]
            } == {
                (3, 3, 0, 2): 2,
                (3, 3, 1, 1): 1,
                (4, 2, 0, 1): 1,
                (4, 3, 0, 1): 3,
                (4, 3, 0, 2): 6,
                (4, 3, 0, 3): 2,
                (4, 3, 1, 1): 3,
                (4, 3, 1, 2): 2,
                (4, 3, 1, 3): 2,
                (5, 2, 0, 1): 1,
                (5, 2, 0, 3): 1,
            }
        print(r, "complete irreps including all weights", *[sums[i] for i in range(6)])


def rows():
    by = previous.incidents()
    for r in range(3, 9):
        if r < 5:
            table, reference = small(r)
        else:
            data = ideals(r, by)
            table = large(r, data)
            reference = None
            if r >= 7:
                for b, c, k in chamber(r):
                    assert dict(weights(r - 1, b, c, k)) == {
                        drop(t): n for t, n in weights(r, b, c, k)
                    }
        highest = irreps(r, table, reference)
        inverse(r, table, highest)
        print("rank", r, "dominant charge lines", len(chamber(r)))
        inspect(r, table, "magnetic")
        inspect(r, highest, "compact")
        for e in range(8):
            print(r, "2JL", e, *table[4, 3, 0, e])
        yield r, table, highest


def main():
    for e, p in enumerate(chars.magnetic(4, 3, 0)):
        print("universal numerator", e, *list(p))
    for trial in [(6, 4, 3, 0), (5, 5, 2, 1), (5, 3, 3, 2), (3, 4, 3, 3)]:
        assert chars.dimensions(*trial) == chars.direct(*trial)
        print("direct product agrees", *trial)
    b = io.StringIO()
    writer = csv.writer(b, lineterminator="\n")
    writer.writerow(
        "rank kind first second third JR 2JL universal SO_classical rank_in rank_out Sp_classical_and_survivors Sp_simple".split()
    )
    for r, table, highest in rows():
        for label, values in (("magnetic", table), ("compact", highest)):
            for (i, j, k, e), v in sorted(values.items()):
                writer.writerow((r, label, 2 * r + 6 - i - j, i, j, k, e, *v))
    path = HERE / "spins.csv"
    data = b.getvalue().encode("ascii")
    if "--write" in sys.argv:
        path.write_bytes(data)
    assert path.read_bytes() == data
    print("spins.csv", len(data.splitlines()) - 1, sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise RuntimeError("enable assertions")
    main()
