"""Signed rational ranks, diagonal products, and all five-variable native blocks."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import csv
import io
import gzip
import json
import sys

from colour_check import colour

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE.parent / "frontier_20261220"))
from unitary import dimension, expand, stable_colour
from manifest import weights, charges, level
from review import decompose
import characters as c

CAP = 27
c.LIMIT[5] = CAP
if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def name(t):
    return "".join(chr(i + 64) for i in t)


def signed(file):
    result = {}
    for line in file.read_text().splitlines():
        marker, s, b, *values = line.split()
        b = int(b)
        assert marker == "row" and b in (0, 1) and (s, b) not in result
        v = list(map(int, values))
        assert min(v) >= 0 and not v[-2]
        result[s, b] = list(zip(v[::2], v[1::2], strict=True))
    return result


def assemble():
    ranks = signed(DATA / "ranks-251.txt")
    assert ranks == signed(DATA / "ranks-239.txt")
    image = Counter()
    for line in (DATA / "cartan.txt").read_text().splitlines():
        s, y, n, m = line.split()
        assert (s, int(y)) not in image and 0 <= int(m) <= int(n)
        image[s, int(y)] = int(m)
    rows = []
    for d in range(CAP // 2 + 1):
        for u in c.partitions(d):
            assert tuple(colour(u, e) for e in (1, -1)) == c.ad(5, u)
    print("All ordinary and transpose colour traces through", CAP // 2)
    for t in c.diagrams(5):
        s = name(t)
        d = sum(t)
        assert {q: n for q, n in weights(t).items() if level(q) <= CAP} == decompose(
            t, CAP
        )
        counts = c.cochains(5, t)
        rr = [ranks.pop((s, b)) if t else [(0, 1 - b)] for b in (0, 1)]
        row = dict(
            t=t,
            C=counts,
            H=[],
            rank_by_sign=[],
            stable=[],
            opposite=[],
            proper_by_sign=[],
        )
        for b in (0, 1):
            assert len(rr[b]) == d + 1
            assert sum((-1) ** (y + b) * n[b] for y, n in enumerate(counts)) == sum(
                h for r, h in rr[b]
            )
        for y, (n, a, b) in enumerate(zip(counts, *rr, strict=True)):
            assert n == [rr[i][y - 1][0] + sum(rr[i][y]) for i in (0, 1)]
            assert not rr[1 - y % 2][y][1]
            h = a[1] + b[1]
            assert h == (image.pop((s, y), 0) if t else 1), (s, y, h)
            hook = y in (2, 3, 4, 5) and t == (y,) + (1,) * (d - y)
            proper = h - int(hook or not t)
            assert proper >= 0
            row["H"].append(h)
            row["rank_by_sign"].append([a[0], b[0]])
            row["stable"].append(h)
            row["opposite"].append(0)
            row["proper_by_sign"].append([proper, 0] if y % 2 == 0 else [0, proper])
        assert row["H"][-1] == c.top(5, t)
        rows.append(row)
    assert not ranks and not image
    print(
        "Diagrams",
        len(rows),
        "signed multiplicity positions",
        2 * sum(len(r["C"]) for r in rows),
    )
    return rows


def compute(rows, record):
    d = expand(rows, CAP)
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    head = (
        "finite_cochains incoming outgoing classical stable proper translations "
        "translation_stable translation_proper outside_stable outside_proper quotient "
        "stable_cochains relations survivors"
    ).split()
    writer.writerow(
        "j n_plus n_minus theta_1 theta_2 theta_3 length conjugation".split() + head
    )
    empty = [0] * 4
    sums = [Counter() for _ in range(CAP + 1)]
    for q in charges(CAP):
        j = level(q)
        total = sums[j]
        total["charges"] += 1
        canonical = tuple(sorted(q[:2]) + sorted(q[2:]))
        count = 0
        for e in (1, -1):
            incoming = 0
            for y in range(sum(q) + 1):
                n, h, s, p = d.get((q, y, e), empty)
                assert n == dimension(y, canonical, e, colour)
                inf = dimension(y, canonical, e, stable_colour)

                def parent(i, k):
                    u = (q[0] - i, q[1] - k) + q[2:]
                    return d.get((u, y, e), empty)[1:] if any(u) else empty[1:]

                t, a, b = [
                    x + z - u
                    for x, z, u in zip(parent(1, 0), parent(0, 1), parent(1, 1))
                ]
                outgoing = n - incoming - h
                assert s == h and 0 <= b <= a == t <= h and b <= p
                stat = [
                    n,
                    incoming,
                    outgoing,
                    h,
                    s,
                    p,
                    t,
                    a,
                    b,
                    h - s,
                    h - p,
                    h - p - t + b,
                    inf,
                    inf - n,
                    h,
                ]
                assert min(stat) >= 0
                writer.writerow([j, *q, y, e, *stat])
                total.update(dict(zip(head, stat, strict=True)))
                total.update(
                    blocks=1,
                    nonzero_cochain_blocks=int(n > 0),
                    nonzero_blocks=int(h > 0),
                )
                count += h
                incoming = outgoing
            assert not incoming
        total["nonzero_charges"] += int(count > 0)
    assert sum(v["nonzero_cochain_blocks"] for v in sums) == len(d)
    totals = dict(sum(sums, Counter()))
    summary = dict(
        group="SU5",
        cap=CAP,
        diagrams=len(rows),
        totals=totals,
        levels=list(map(dict, sums)),
    )
    for f, raw in [
        ("native.csv.gz", stream.getvalue().encode()),
        (
            "diagrams.json.gz",
            (json.dumps(rows, sort_keys=True, separators=(",", ":")) + "\n").encode(),
        ),
        (
            "levels.json",
            (json.dumps(summary, sort_keys=True, indent=2) + "\n").encode(),
        ),
    ]:
        path = DATA / f
        if record:
            path.write_bytes(gzip.compress(raw, mtime=0) if f.endswith(".gz") else raw)
        data = path.read_bytes()
        assert raw == (gzip.decompress(data) if f.endswith(".gz") else data)
        print(f, len(raw), sha256(raw).hexdigest())
    for j in [CAP - 1, CAP]:
        print("SU5 level", j, dict(sums[j]))
    print("SU5 through", CAP, totals)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    for f in sorted(HERE.glob("*.py")) + sorted(DATA.glob("*.txt")):
        print(sha256(f.read_bytes()).hexdigest(), f.name)
    compute(assemble(), bool(sys.argv[1:]))
