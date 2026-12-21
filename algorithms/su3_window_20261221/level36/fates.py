"""Pass from the complete classical graph to perturbative cohomology."""

import csv
import gzip
import io
from pathlib import Path
from tempfile import TemporaryDirectory

import physical
from window import shape

# The order of a coordinate is j, two dotted degrees, three flavours,
# length, charge-conjugation sign. Only one copy of each weight is paired.
SOURCE = (36, 0, 0, 6, 6, 6, 11, -1)
TARGET = (36, 1, 1, 5, 5, 5, 11, -1)


def compact_key(row):
    j, u, v, i, k, l, y, sign = row
    return (
        j,
        2 * i + u + v,
        2 * k + u + v,
        2 * l + u + v,
        u - v,
        sign,
        u + v + i + k + l - y,
    )


def expand(work, rows, write):
    original = physical.DATA / "su3-36.csv.gz"
    reduced = work / "harmonic.csv.gz"
    counts = [0, 0, 0, 0]
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    with gzip.open(original, "rt") as f, gzip.open(reduced, "wt") as g:
        rd = csv.reader(f)
        wr = csv.writer(g, lineterminator="\n")
        head = next(rd)
        ix = head.index("classical")
        w.writerow(
            head[:8]
            + [
                "classical",
                "r_in_bound",
                "r_out_bound",
                "d1_in_rank",
                "d1_out_rank",
                "after_d1",
                "surviving",
            ]
        )
        # Adapter for the existing magnetic and highest-weight verifier.
        wr.writerow(head[:8] + ["classical"])
        for row in rd:
            key = tuple(map(int, row[:8]))
            j, u, v, i, k, l, y, sign = key
            h = int(row[ix])
            incoming = int(key == TARGET)
            outgoing = int(key == SOURCE)
            remaining = h - incoming - outgoing
            assert remaining >= 0
            assert u + v + i + k + l >= y and min(u, v) >= incoming
            assert min(i, k, l, y) >= outgoing
            if incoming or outgoing:
                print("Native pair", *key, "H", h, "remaining", remaining)
            w.writerow(
                [
                    *key,
                    h,
                    min(u, v),
                    min(i, k, l, y),
                    incoming,
                    outgoing,
                    remaining,
                    remaining,
                ]
            )
            if remaining:
                wr.writerow([*key, remaining])
            for a, n in enumerate((h, incoming, outgoing, remaining)):
                counts[a] += n
    assert counts[1:3] == [1, 1] and counts[0] == counts[3] + 2
    physical.store("fates.csv.gz", out.getvalue().encode(), write)
    print("Classical, incoming, outgoing, surviving", *counts)
    return original, reduced, counts


def verify(rows, write):
    after = rows.copy()
    for t in (shape("FFF"), shape("EEEB")):
        r = rows[t]
        h = r["H"].copy()
        h[11] -= 1
        assert h[11] - r["opposite"][11] == (1 if t == shape("FFF") else 10)
        after[t] = dict(r, H=h)
    a, b = compact_key(SOURCE), compact_key(TARGET)
    assert a == (36, 12, 12, 12, 0, -1, 7) and b == physical.adjacent(a, -1)
    with TemporaryDirectory() as tmp:
        original, reduced, counts = expand(Path(tmp), rows, write)
        before, highest, _ = physical.expand(3, original)
        assert counts[0] == sum(before.values())
        for key in (a, b):
            assert highest[key] and before[key]
            print("Remove one", *key, "magnetic", before[key], "highest", highest[key])
            before[key] -= 1
            highest[key] -= 1
        mag, compact, _ = physical.expand(3, reduced)
        assert mag == before and compact == highest
        assert physical.matrices(3, reduced, write, after, 36) == counts[3]
