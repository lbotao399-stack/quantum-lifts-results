"""Check all residual state shifts, marked product shifts and charge positions."""

from collections import Counter, defaultdict
from functools import cache
from pathlib import Path
from hashlib import sha256
import csv, gzip, io, sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "so9_sp4_window_20261221"
sys.path.insert(0, str(BASE))
from compare import code, shape, charges, moved, diagram, shifted, strip
from saturation import compact_counts


def key(t, y):
    n = sum(t[3:])
    return tuple(2 * x + n for x in (t + (0,) * 3)[:3]) + (t[3:].count(1), sum(t) - y)


@cache
def weights(t):
    return {
        w[3:] + w[:3]: m
        for w, m in strip.weights(t).items()
        if 2 * sum(t) + sum(w[3:]) <= 34
    }


def emit(name, columns, rows, record):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(columns.split())
    writer.writerows(rows)
    out = HERE / "data" / name
    raw = buf.getvalue().encode()
    if record:
        out.write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
    assert raw == (
        gzip.decompress(out.read_bytes()) if name.endswith(".gz") else out.read_bytes()
    )
    print(name, len(rows), sha256(raw).hexdigest())


def vertical(t, u):
    return len(t) <= len(u) and all(
        j - i in (0, 1) for i, j in zip(t + (0,) * len(u), u)
    )


def check_primaries(D):
    trial = Counter()
    for t, v in D.items():
        for y, n in enumerate(v["seeds"]):
            if n:
                assert len(t) > 1 and n == 1
                for u in D:
                    if vertical(t, u):
                        trial[u, y] += 1
    for t, v in D.items():
        for y, n in enumerate(v["H"]):
            quotient = (
                n - v["stable_image"][y] - v["products"][y] + v["stable_products"][y]
            )
            assert quotient == trial[t, y], (code(t), y, quotient, trial[t, y])
    print(
        "Taylor primitive quotient by length",
        sorted(Counter(y for (_, y), n in trial.items() for _ in range(n)).items()),
    )
    fresh = {
        (code(t), y): n * sum(weights(t).values())
        for t, v in D.items() if 2 * sum(t) + sum(t[3:]) == 34
        for y, n in enumerate(v["seeds"]) if n
    }
    assert fresh == {("FCBBB", 13): 24, ("EDBBB", 13): 15, ("GEBB", 13): 42}
    print("New classical generators at 34", sorted(fresh.items()), sum(fresh.values()))
    for u, s in (("ECCBB", "EBBBB"), ("GCCB", "GBBB"), ("FECB", "FEBB")):
        n = 11 if u != "FECB" else 13
        assert vertical(shape(s), shape(u))
        assert D[shape(u)]["H"][n] == D[shape(s)]["seeds"][n] == 1
        assert shape(s)[2] == 2
    for u in ("GDCB", "HCCB"):
        v = D[shape(u)]
        assert v["H"][13] == v["products"][13] == 2
    assert D[shape("EDBBB")]["H"][13] == 2 and D[shape("EDBBB")]["products"][13] == 1


def run(record):
    D = diagram(HERE, "sp4")
    check_primaries(D)
    R = Counter({((), 0): 1})
    for line in (HERE / "cartan.txt").read_text().splitlines():
        s, y, h, m = line.split()
        R[shape(s), int(y)] = int(m)
    index = defaultdict(set)
    H = Counter()
    rel = Counter()
    gap = Counter()
    for t, v in D.items():
        for y, n in enumerate(v["H"]):
            index[key(t, y)].add((t, y))
            a = v["stable_image"][y]
            assert n >= a >= R[t, y]
            H[t, y] = n
            if n > a:
                gap[t, y] = n - a
            if v["stable"][y] > a:
                rel[t, y] = v["stable"][y] - a
    print(
        "outside", len(gap), sum(gap.values()), "relations", len(rel), sum(rel.values())
    )
    for offset, inputs, filename in [(1, gap, "states.csv"), (0, rel, "marked.csv")]:
        out = []
        for (t, y), m in sorted(inputs.items()):
            if len(t) < 3:
                continue
            *z, d = key(t, y)
            expected = {(u, l) for u, l in index[(*z, d - offset)] if sum(u) < sum(t)}
            found = set()
            for r in range(1, t[2] - 1):
                u = shifted(t, r)
                l = y + offset - r
                if not 0 <= l <= sum(u):
                    continue
                assert key(u, l) == (*z, d - offset)
                found.add((u, l))
                assert {moved(w, r): n for w, n in weights(t).items()} == weights(u)
                out.append(
                    [
                        code(t),
                        y,
                        m,
                        r,
                        code(u),
                        l,
                        H[u, l],
                        R[u, l],
                        gap[u, l],
                        sum(weights(t).values()),
                    ]
                )
            assert expected == found
        emit(
            filename,
            "input Y multiplicity order target length classical plane_rank outside components_per_copy",
            out,
            record,
        )
        if offset:
            residual = [
                (s, y, r, u, m, n) for s, y, k, r, u, m, n, b, z, c in out if n > b
            ]
            assert len(out) == 15 and sum(bool(v[6]) for v in out) == 9
            assert residual == [
                ("ECCBB", 11, 1, "DBBBBB", 11, 1),
                ("FECB", 13, 1, "EDBBB", 13, 2),
                ("GCCB", 11, 1, "FBBBB", 11, 1),
                ("GDCB", 13, 1, "FCBBB", 13, 2),
                ("HCCB", 13, 1, "GBBBB", 13, 2),
            ]
        for line in out:
            if line[6] and (line[8] or offset):
                print(filename, *line)
    physical = Counter()
    leading = Counter()
    with gzip.open(HERE / "data/sp4.csv.gz", "rt") as f:
        for row in csv.reader(f):
            if row[0] == "j":
                continue
            j, a, b, x, z, w, y, s, *v = map(int, row)
            pos = charges((a, b, x, z, w), y)
            assert pos[0] == j and s == 1
            physical[pos] += v[9]
            leading[pos] += v[10]
    assert all(physical[q] >= leading[q] for q in physical)
    compact = compact_counts(physical)
    regular = compact_counts(leading)
    line = (34, 14, 12, 8, 0)
    print(
        "native physical positions",
        len(physical),
        "nonzero",
        sum(n > 0 for n in physical.values()),
        "classical",
        sum(physical.values()),
    )
    print(
        "highest",
        line,
        "spin, total, leading",
        sorted((q[-1], v, regular[q]) for q, v in compact.items() if q[:-1] == line),
    )
    emit(
        "compact.csv",
        "j 2R1_plus_2JL 2R2_plus_2JL 2R3_plus_2JL 2JR 2JL classical leading higher_spin lower_spin",
        [
            [
                *q,
                n,
                regular[q],
                compact[(*q[:-1], q[-1] + 1)],
                compact[(*q[:-1], q[-1] - 1)],
            ]
            for q, n in sorted(compact.items())
        ],
        record,
    )
    print("Taylor shifts at", line)
    assert len(physical) == 91327 and sum(physical.values()) == 198308979
    assert compact[(*line, 2)] == 2851 and regular[(*line, 2)] == 2842
    assert {(code(t), y, H[t, y]) for t, y in index[(*line[1:], 2)]} == {
        ("EDBBB", 13, 2),
        ("FECB", 14, 189),
        ("GFD", 15, 0),
    }
    for j in range(1, 4):
        for t, y in sorted(index[(*line[1:], j)]):
            print(code(t), y, H[t, y], gap[t, y], rel[t, y], R[t, y])
    for s in ("EDBBB", "GFD", "FECB"):
        print(s, len(weights(shape(s))), sum(weights(shape(s)).values()))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError("enable assertions, optionally --record")
    run(bool(sys.argv[1:]))
