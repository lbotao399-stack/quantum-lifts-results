"""Every length, magnetic charge and compact spin, recomputed from Taylor data."""

from collections import Counter
from contextlib import redirect_stdout
import csv
from functools import cache
import gzip
from hashlib import sha256
import io
import sys
from data34 import ALG, C, HERE, MARKED, ODD, PREVIOUS, diagram, name, level
from states34 import states
from marked34 import check

sys.path.insert(0, str(ALG / "so9_sp4_window_20261221"))
from compare import charges, strip
from saturation import compact_counts

FIELDS = "input SO9_classical first_out first_in Sp4_classical SO9_leading Sp4_leading SO9_simple SO9_double Sp4_simple survivors marked relations outside mixed_outside outside_all"
JETS = "j 2E 2R1 2R2 2R3 2JL 2JR"
COMPACT = "j 2R1_plus_2JL 2R2_plus_2JL 2R3_plus_2JL 2JR 2JL"


@cache
def weights(t):
    v = {
        w[3:] + w[:3]: n
        for w, n in strip.weights(t).items()
        if 2 * sum(t) + sum(w[3:]) <= 34
    }
    assert min(charges(w, 0)[0] for w in v) == level(t)
    return v


def readfile(path):
    with gzip.open(path, "rt") as f:
        rows = csv.reader(f)
        next(rows)
        for row in rows:
            yield tuple(map(int, row))


def emit(file, columns, data, record):
    s = io.StringIO()
    writer = csv.writer(s, lineterminator="\n")
    header = columns.split()
    writer.writerow(header)
    for row in data:
        assert len(row) == len(header)
        writer.writerow(row)
    raw = s.getvalue().encode()
    path = HERE / "data" / file
    zipped = path.suffix == ".gz"
    if record:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(gzip.compress(raw, mtime=0) if zipped else raw)
    assert raw == (gzip.decompress(path.read_bytes()) if zipped else path.read_bytes())
    print(file, len(data), sha256(raw).hexdigest())


def magnetic(G, gains, div, quot, record):
    # Include all allowed length blocks, including the empty ones.
    test = {}
    for j, *r in readfile(ODD / "symplectic/data/sp4.csv.gz"):
        q, y = tuple(r[:5]), r[5]
        k = charges(q, y)
        assert k[0] == j and (q, y) not in test
        test[q, y] = (r[13], r[16], r[17])
    assert len(test) == 163254
    native = {k: [0] * 16 for k in test}
    extras = Counter()
    gainrows = []
    for d in gains:
        s, t, i, y = d.t, d.u, d.order, d.y
        z = Counter()
        for w, n in weights(s).items():
            q = charges(w, y)
            z[q[0]] += d.h * n
        assert {charges(w, y): m for w, m in weights(s).items()} == {
            charges(w, y - i): m for w, m in weights(t).items()
        }
        extra = d.group, t, y - i, i
        assert not extras[extra]
        extras[extra] = d.h
        gainrows.append(
            (
                d.group,
                name(s),
                y,
                i,
                name(t),
                y - i,
                d.h,
                *[z[j] for j in range(28, 35)],
                z.total(),
            )
        )
    emit(
        "gains.csv",
        "group input Y order output length multiplicity j28 j29 j30 j31 j32 j33 j34 total",
        sorted(gainrows),
        record,
    )
    first = Counter()
    diagrams = []
    mixed = {(diagram(a), 14) for a in ("GDCB", "HCCB")}
    bytype = {}
    for (t, y), b in G["SO9"].items():
        c = G["Sp4"][t, y]
        k = C[t]["stable"][y]
        g = extras["SO9", t, y, 1]
        h = extras["SO9", t, y, 2]
        l = extras["Sp4", t, y, 1]
        a = div[t, y]
        x = quot["SO9"][t, y]
        m = int((t, y) in mixed)
        w = (
            k,
            b.classical,
            b.outgoing,
            b.incoming,
            c.classical,
            b.leading,
            c.leading,
            g,
            h,
            l,
            b.after,
            a,
            k - a,
            x,
            m,
            x - m,
        )
        assert b.after - x == b.leading + g + h
        assert c.after - quot["Sp4"][t, y] == c.leading + l
        assert min(w) >= 0
        if level(t) == 34 and any(w):
            diagrams.append(
                (name(t), y, *w[:10], b.after, c.after, a, k - a, x, quot["Sp4"][t, y])
            )
        if not any(w):
            continue
        for q, n in weights(t).items():
            record0 = native[q, y]
            for i, v in enumerate(w):
                if v:
                    record0[i] += n * v
            if b.outgoing:
                first[charges(q, y)[0], y] += n * b.outgoing
        if x:
            bytype[name(t), y] = sum(
                n * x for q, n in weights(t).items() if charges(q, y)[0] == 34
            )
    # The first ten columns in the Taylor table are indexed by the actual
    # type, including the receiving type of each gain. The two columns
    # indexed by the marked input are listed separately.
    emit(
        "new.csv",
        "shape Y "
        + " ".join(FIELDS.split()[:10])
        + " SO9_after Sp4_after marked_by_input kernel_by_input SO9_outside Sp4_outside",
        sorted(diagrams),
        record,
    )
    values = {}
    sym = Counter()
    for (q, y), v in native.items():
        assert (v[0], v[4], v[6]) == test[q, y]
        k = charges(q, y)
        z = values.setdefault(k, [0] * 16)
        for i, h in enumerate(v):
            z[i] += h
    for (t, y), h in quot["Sp4"].items():
        if h:
            for q, n in weights(t).items():
                sym[charges(q, y)] += h * n
    assert {k: v[13] for k, v in values.items() if v[13]} == sym
    for k, v in values.items():
        assert v[1] - v[2] - v[3] == v[4] == v[10], (k, v)
        assert v[5] + v[7] + v[8] == v[6] + v[9] == v[11] == v[10] - v[13]
        assert v[0] == v[11] + v[12]
        j, e, x, y, z, l, r = k
        assert (
            v[2] == values.get((j, e + 1, x + 1, y + 1, z + 1, l - 1, r), [0] * 16)[3]
        )
    for path, idx in [
        (PREVIOUS / "physical.csv.gz", [1, 4, 2, 3, 10, 10]),
        (MARKED / "data/physical.csv.gz", [0, 10, 5, 6, 8, 9, 11, 12, 13]),
    ]:
        checked = 0
        for r in readfile(path):
            z = values[r[:7]]
            assert tuple(z[i] for i in idx) == r[7 : 7 + len(idx)]
            checked += 1
        assert checked == 79579 == sum(k[0] <= 33 for k in values)
    print("first at 34", sorted((y, n) for (j, y), n in first.items() if j == 34))
    print("outside at 34", sorted(bytype.items()))
    return values


def compact(values):
    out = {}
    for i in range(16):
        with redirect_stdout(io.StringIO()):
            v = compact_counts({k: m[i] for k, m in values.items() if m[i]})
        for k, m in v.items():
            out.setdefault(k, [0] * 16)[i] = m
    for r in readfile(PREVIOUS / "physical-compact.csv.gz"):
        m = out[r[:6]]
        assert [m[i] for i in [1, 3, 2, 4, 10]] == [r[i] for i in [6, 9, 10, 13, 14]]
        assert [m[10] - m[i] for i in [5, 6]] == list(r[-2:])
    for k, v in out.items():
        assert v[1] - v[2] - v[3] == v[4] == v[10]
        assert v[5] + v[7] + v[8] == v[6] + v[9] == v[11] == v[10] - v[13]
        assert v[2] == out.get((*k[:-1], k[-1] - 1), [0] * 16)[3]
    return out


def report(G, record):
    gains, div, quot = check(G)
    values = magnetic(G, gains, div, quot, record)
    comp = compact(values)
    for a, path, keys in [
        (values, "physical.csv.gz", JETS),
        (comp, "compact.csv", COMPACT),
    ]:
        emit(
            path,
            keys + " " + FIELDS,
            [(*k, *v) for k, v in sorted(a.items()) if k[0] == 34],
            record,
        )
    rows = []
    print("total through 34", *map(sum, zip(*values.values())))
    for j in sorted({k[0] for k in values}):
        a = [v for k, v in values.items() if k[0] == j]
        totals = list(map(sum, zip(*a)))
        sizes = [
            len(a),
            sum(bool(v[10]) for v in a),
            sum(v[1] != v[4] for v in a),
            sum(v[5] != v[6] for v in a),
            sum(v[5] + v[7] != v[6] + v[9] for v in a),
        ]
        # One common simple direction at FECB cancels on the two ends.
        poles = totals[8]
        zeros = totals[9] - totals[7]
        units = totals[11] - poles - zeros
        assert min(poles, units, zeros) >= 0
        rows.append((j, *sizes, *totals, poles, units, zeros, zeros - 2 * poles))
        if j >= 30:
            print("level", *rows[-1])
    columns = (
        "j positions support classical_mismatch leading_mismatch simple_mismatch "
        + FIELDS
        + " power_minus2 power0 power1 determinant_order"
    )
    emit("levels.csv", columns, rows, record)
    assert (rows[-1][10], sum(v[4] for v in values.values())) == (79460163, 198308979)
    assert sum(v[14] for v in values.values()) == 45
    print("all totals", *map(sum, zip(*(r[1:] for r in rows))))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    report(states(), bool(sys.argv[1:]))
