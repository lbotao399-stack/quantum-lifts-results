"""Expand the two long exact sequences and all native weight blocks."""

from dimensions import REGION, code
from prepare import ROOT
from collections import Counter, defaultdict
from aggregate import weights, j
from pathlib import Path
import gzip, csv, json, hashlib, io

FIELDS = "cover finite relations cover_out ideal_out ideal_H stable Q0_out H stable_image products stable_products seeds".split()
EXCEPTIONS = {"EBBB", "CBBBB", "FBBB", "ECBB", "EBBBA"}


def ranks(c, h):
    z = []
    r = 0
    for v, n in zip(c, h, strict=True):
        r = v - r - n
        assert r >= 0
        z.append(r)
    assert not r
    return z


def tables(D, ideal, checks):
    for t in REGION:
        row = D[t]
        n = 1 + sum(t)
        x = code(t) in EXCEPTIONS
        row.update(
            checks=checks[t],
            ideal_H=[ideal[t, y] for y in range(n)],
            seeds=[int(y == 9 and code(t) in {"EBBB", "CBBBB"}) for y in range(n)],
        )
        row["ideal_out"] = ranks(row["relations"], row["ideal_H"])
        row["cover_out"] = ranks(row["cover"], row["stable"])
        s = [v - ideal[t, y] + int(y == 10 and x) for y, v in enumerate(row["stable"])]
        m = [
            v - int(not t or y in (2, 4, 6) and t == (y,) + (1,) * (sum(t) - y))
            for y, v in enumerate(s)
        ]
        assert min(m) >= 0
        h = [v + int(y == 9 and x) for y, v in enumerate(s)]
        row.update(
            stable_image=s,
            H=h,
            products=m,
            stable_products=m,
            Q0_out=ranks(row["finite"], h),
        )
        yield row


def save(D, ideal, checks, record):
    table = list(tables(D, ideal, checks))
    a = defaultdict(Counter)
    for row in table:
        t = row["t"]
        for q, n in weights(t).items():
            if j(q) > 27:
                continue
            for i in range(sum(t) + 1):
                if not row["cover"][i]:
                    continue
                for k in FIELDS:
                    a[q, i][k] += row[k][i] * n
    levels = defaultdict(Counter)
    full = io.StringIO()
    put = csv.writer(full, lineterminator="\n").writerow
    with gzip.open(ROOT.parent / "so7_window_20261221/data/so7.csv.gz", "rt") as f:
        it = csv.reader(f)
        header = next(it)
        put(header)
        for line in it:
            lvl, x, z, i, k, l, y, sgn = map(int, line[:8])
            q = (x, z, i, k, l)
            assert lvl == j(q) <= 27 and sgn == 1
            w = a[q, y]
            rr = a.get((q, y - 1), Counter())["Q0_out"]
            h, s, m, c = [w[k] for k in FIELDS[8:12]]
            assert h + rr + w["Q0_out"] == w["finite"]

            def earlier(b, d):
                t = (x - b, z - d, i, k, l)
                if any(t):
                    return a.get((t, y), Counter())
                return Counter()

            P = earlier(1, 0) + earlier(0, 1)
            P.subtract(earlier(1, 1))
            r, u, v, b = [P[k] for k in FIELDS[8:12]]
            assert (
                0 <= b == v <= u <= r <= h
                and b <= m == c <= s <= h
                and u <= s
                and r - u <= h - s
            )
            out = [w[k] for k in FIELDS[:7]] + [
                rr,
                w["Q0_out"],
                h,
                s,
                m,
                c,
                r,
                u,
                v,
                b,
                h - s,
                h - m,
                h - m - r + v,
                h - s,
                h - s - r + u,
                w["seeds"],
            ]
            assert min(out) >= 0 and out[-1] <= out[-2]
            assert list(map(int, line[8:9] + line[11:12] + line[14:15])) == [
                out[0],
                out[3],
                out[6],
            ]
            put(line[:8] + out)
            v = levels[lvl]
            v.update(dict(zip(header[8:], out, strict=True)))
            v.update(
                dict(
                    charges=int(not y),
                    support=int(
                        not y
                        and any(
                            a.get((q, k), Counter())["H"] for k in range(sum(q) + 1)
                        )
                    ),
                    blocks=1,
                    empty_cochains=int(not w["finite"]),
                    nonzero=int(bool(h)),
                    odd_length=h * (y % 2),
                )
            )
    fields = (
        "charges support blocks empty_cochains nonzero odd_length".split() + header[8:]
    )
    csvs = io.StringIO()
    put = csv.writer(csvs, lineterminator="\n").writerow
    put(["level", "omitted"] + fields)
    for i, v in sorted(levels.items()):
        put([i, 0] + [v[k] for k in fields])
    total = {k: sum(v[k] for v in levels.values()) for k in fields}
    print("complete", total)
    description = {"level": 27, "complete": total}

    def write(name, data):
        p = ROOT / "data" / name
        if record:
            p.parent.mkdir(exist_ok=True)
            p.write_bytes(
                gzip.compress(data, mtime=0) if name.endswith(".gz") else data
            )
        b = p.read_bytes()
        assert data == (gzip.decompress(b) if name.endswith(".gz") else b)
        print(name, hashlib.sha256(data).hexdigest())
        return hashlib.sha256(data).hexdigest()

    for label, name, raw in [
        ("native", "sp3.csv.gz", full.getvalue()),
        (
            "diagrams",
            "sp3.json.gz",
            json.dumps(table, sort_keys=True, separators=(",", ":")),
        ),
        ("levels", "levels.csv", csvs.getvalue()),
    ]:
        description[label + "_sha256"] = write(name, raw.encode())
    write(
        "summary.json",
        (json.dumps(description, sort_keys=True, indent=2) + "\n").encode(),
    )
