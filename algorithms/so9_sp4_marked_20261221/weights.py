"""Check the marked image and the quotient at each native, physical and compact weight."""

import csv
from collections import Counter
import gzip
from hashlib import sha256
import io
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent / "so9_sp4_33_20261221" / "data"
sys.path.insert(0, str(ROOT.parent / "so9_sp4_window_20261221"))
from compare import charges, shape, strip, shifted, diagram  # noqa: E402
from saturation import compact_counts  # noqa: E402


def writer(file, columns, rows, record):
    data = io.StringIO()
    w = csv.writer(data, lineterminator="\n")
    w.writerow(columns.split())
    w.writerows(rows)
    raw = data.getvalue().encode()
    location = ROOT / "data" / file
    if record:
        location.parent.mkdir(exist_ok=True)
        location.write_bytes(
            gzip.compress(raw, mtime=0) if file.endswith(".gz") else raw
        )
    assert raw == (
        gzip.decompress(location.read_bytes())
        if file.endswith(".gz")
        else location.read_bytes()
    )
    print(file, len(rows), sha256(raw).hexdigest())


def table(file):
    with gzip.open(BASE / file, "rt") as f:
        for r in csv.reader(f):
            if r[0] != "j":
                yield tuple(map(int, r))


def content(t):
    for v, n in strip.weights(t).items():
        if 2 * sum(t) + sum(v[3:]) <= 33:
            yield v[3:] + v[:3], n


def physical(v):
    out = Counter()
    for (q, y), n in v.items():
        out[charges(q, y)] += n
    return out


def inspect(record):
    # Each gain has multiplicity one in the indicated transposed diagram.
    B = [("CCCBBA", 12), ("DCCBB", 12)]
    C = [(s, 11) for s in "GBBB HBBB GCBB GBBBA HCBB GCCB HBBBA GCBBA".split()]
    C += [(s, 13) for s in "GDBB HCBB IBBB HBBBA GCBBA EDDB FEBB FDBBA EEBBA".split()]
    rows = []
    gains = []
    for g, r, targets in [("SO9", 2, B), ("Sp4", 1, C)]:
        z = Counter()
        with (BASE / "marked-shifts.csv").open() as f:
            candidates = list(csv.DictReader(f))
        for t, y in targets:
            u = shape(t)
            found = [
                x
                for x in candidates
                if x["target"] == t
                and int(x["length"]) == y
                and int(x["order"]) == r
                and int(x[g + "_outside"])
            ]
            assert len(found) == 1
            s = found[0]["input"]
            p = shape(s)
            assert shifted(p, r) == u and int(found[0]["Y"]) == y + r
            a = Counter()
            for w, n in content(u):
                z[w, y] += n
                a[charges(w, y)[0]] += n
            assert physical(Counter({(w, y): n for w, n in content(u)})) == physical(
                Counter({(w, y + r): n for w, n in content(p)})
            )
            rows.append(
                [g, s, y + r, r, t, y, *[a[j] for j in range(28, 34)], a.total()]
            )
        gains.append(z)
        print(g, "gain", z.total())
    writer(
        "gains.csv",
        "group source Y valuation target length j28 j29 j30 j31 j32 j33 total",
        rows,
        record,
    )
    x, z = gains
    assert (x.total(), z.total()) == (23, 6731)
    out = Counter()
    other = Counter()
    for j, *a in table("native.csv.gz"):
        key = tuple(a[:5]), a[5]
        for v, w, h in ((out, x, a[-2]), (other, z, a[-1])):
            value = h - w.get(key, 0)
            assert value >= 0
            if value:
                v[key] = value
    assert out.total() == other.total() == 986 and physical(out) == physical(other)
    qb = physical(out)
    obs = physical(x)
    sym = physical(z)
    algebra = Counter()
    for t, v in diagram(ROOT.parent / "sp4_33_20261221", "sp4").items():
        for q, n in content(t):
            for y, k in enumerate(v["stable"]):
                if k:
                    algebra[charges(q, y)] += n * k
    data = []
    total = Counter()
    image = Counter()
    for line in table("physical.csv.gz"):
        k = line[:7]
        n, b, c = line[-3:]
        g, h = obs[k], sym[k]
        assert n == line[-4] and b - g == c - h == qb[k]
        rank = n - qb[k]
        assert 0 <= rank <= algebra[k]
        total[k] = n
        image[k] = rank
        data.append(
            [*k, algebra[k], n, n - b, n - c, g, h, rank, algebra[k] - rank, qb[k]]
        )
    assert total.total() == 118848816 and image.total() == 118847830
    assert set(obs) | set(sym) | set(qb) | set(algebra) <= set(total)
    assert len(data) == 79579
    print(
        "all charges",
        len(data),
        "input",
        algebra.total(),
        "image",
        image.total(),
        "relations",
        algebra.total() - image.total(),
        "quotient",
        qb.total(),
    )
    writer(
        "physical.csv.gz",
        "j 2E 2R1 2R2 2R3 2JL 2JR input survivors SO9_leading Sp4_leading SO9_double Sp4_simple Laurent_rank relations quotient",
        data,
        record,
    )
    levels = []
    for j in sorted(set(row[0] for row in data)):
        h = [sum(z[i] for z in data if z[0] == j) for i in range(7, 16)]
        levels.append([j, *h])
        if j >= 28:
            print(j, *h)
    writer(
        "levels.csv",
        "j input survivors SO9_leading Sp4_leading SO9_double Sp4_simple Laurent_rank relations quotient",
        levels,
        record,
    )
    q = compact_counts(qb)
    b = compact_counts(obs)
    c = compact_counts(sym)
    compact = []
    for row in table("physical-compact.csv.gz"):
        k = row[:6]
        n = row[14]
        assert row[-2] - b[k] == row[-1] - c[k] == q[k]
        if row[-1] or row[-2]:
            compact.append(
                [*k, n, n - row[-2], n - row[-1], b[k], c[k], n - q[k], q[k]]
            )
            if k == (33, 11, 11, 11, 1, 2):
                print("reversal", compact[-1])
    assert {tuple(k[:6]) for k in compact} == set(q) | set(b) | set(c)
    writer(
        "compact.csv",
        "j 2R1_plus_2JL 2R2_plus_2JL 2R3_plus_2JL 2JR 2JL survivors SO9_leading Sp4_leading SO9_double Sp4_simple Laurent_rank quotient",
        compact,
        record,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    inspect("--record" in sys.argv)
