"""Pair the two physical characters using every native weight and every length."""

from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import importlib.util
import json
import csv
import gzip
import io
import sys

ROOT = Path(__file__).resolve().parent
SO = ROOT.parent / "so9_window_20261221"
SP = ROOT.parent / "sp4_window_20261221"
spec = importlib.util.spec_from_file_location(
    "strip", ROOT.parent / "so9_window_20261221/audit.py"
)
strip = importlib.util.module_from_spec(spec)
spec.loader.exec_module(strip)


def code(t):
    return "".join(chr(n + 64) for n in t)


def shape(t):
    return tuple(ord(n) - 64 for n in t)


def shifted(t, r=1):
    assert len(t) >= 3 and t[2] >= r + 2
    return tuple(n - r for n in t[:3]) + (2,) * r + t[3:]


def moved(q, r=1):
    return (q[0] + r, q[1] + r) + tuple(n - r for n in q[2:])


def charges(q, y):
    a, b, x, z, w = q
    h = x + z + w
    return (
        2 * h + 3 * (a + b),
        h + y + 2 * (a + b),
        2 * x - h + y,
        2 * z - h + y,
        2 * w - h + y,
        h + a + b - y,
        a - b,
    )


def diagram(folder, name):
    return {
        tuple(v["t"]): v
        for v in json.load(gzip.open(folder / "data" / (name + ".json.gz")))
    }


def contents(t):
    v = {}
    for w, n in strip.weights(t).items():
        q = w[3:] + w[:3]
        if 2 * sum(t) + sum(q[:2]) <= 31:
            v[q] = n
    return v


def first():
    so = diagram(SO, "so9")
    sp = diagram(SP, "sp4")
    from products import bounds

    so = {t: r for t, r in so.items() if 2 * sum(t) + sum(t[3:]) <= 31}
    assert so.keys() == sp.keys() and len(so) == 466
    ranks = bounds(so)
    arrows = Counter()
    for t, u in so.items():
        for y, n in enumerate(u["H"]):
            h = n - u["stable_image"][y]
            if h:
                assert y in (10, 12, 14)
                dst = shifted(t)
                k = ranks.pop((dst, y), 0)
                if (code(t), y) == ("FCCB", 12):
                    assert h == 4 and so[dst]["H"][y] == k == 3 and t[2] == 3
                else:
                    assert h == k, (code(t), code(dst), y, h, k)
                assert so[dst]["stable_image"][y] >= k
                arrows[t, y] = k
            if sp[t]["H"][y] > sp[t]["stable_image"][y]:
                assert y == 11 and t[2] == 2
    assert not ranks, ranks
    assert arrows[shape("GDD"), 12] == 4
    assert so[shape("EEC")]["H"][12] == so[shape("EEC")]["stable_image"][12]
    assert so[shape("DBBBB")]["H"][12] == 1
    for label, length in (("BBBBB", 10), ("BBBBBB", 12), ("DBBB", 10)):
        row = so[shape(label)]
        assert (
            row["ideal_H"][length] == 0
            and row["stable_image"][length] == row["stable"][length]
        )
    for label in ("EDBB", "DDBBA"):
        t = shape(label)
        for i in range(len(t)):
            s = list(t)
            s[i] -= 1
            u = tuple(x for x in s if x)
            if u in so and len(u) > 3 and u[3] == 2:
                prev = tuple(x + 1 for x in u[:3]) + u[4:]
                assert not arrows[prev, 12]
    totals = Counter()
    left = Counter()
    right = Counter()
    for (t, y), n in sorted(arrows.items()):
        s = shifted(t)
        q = contents(t)
        assert {moved(w): v for w, v in q.items()} == contents(s)
        assert so[s]["stable_image"][y] >= n
        for w, v in q.items():
            a = moved(w)
            assert min(a) >= 0 and charges(w, y)[0] == charges(a, y)[0]
            left[w, y] += v * n
            right[a, y] += v * n
        totals[y] += n * sum(q.values())
        print(code(t), code(s), y, n, n * sum(q.values()))
    assert left.total() == right.total() == totals.total()
    assert totals == {10: 8363, 12: 13546, 14: 238}
    print("first ranks", sorted(totals.items()))
    return left, right


def emit(name, data, record):
    p = ROOT / "data" / name
    raw = data.getvalue().encode()
    if record:
        p.parent.mkdir(exist_ok=True)
        p.write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
    other = gzip.decompress(p.read_bytes()) if name.endswith(".gz") else p.read_bytes()
    assert raw == other
    print(name, hashlib.sha256(raw).hexdigest())


def source(p):
    with gzip.open(p, "rt") as f:
        for line in csv.DictReader(f):
            if int(line["j"]) > 31:
                continue
            yield {k: int(v) for k, v in line.items()}


def main(record):
    left, right = first()
    chargeset = defaultdict(Counter)
    native = io.StringIO()
    write = csv.writer(native, lineterminator="\n").writerow
    write(
        "j n_plus n_minus theta_1 theta_2 theta_3 length SO9_classical Sp4_classical SO9_d1_out SO9_d1_in SO9_after Sp4_after SO9_outside_stable_after Sp4_outside_stable_after".split()
    )
    fields = "SO9_classical Sp4_classical SO9_d1_out SO9_d1_in SO9_after Sp4_after SO9_outside_stable_after Sp4_outside_stable_after".split()
    for x, y in zip(
        source(SO / "data/so9.csv.gz"), source(SP / "data/sp4.csv.gz"), strict=True
    ):
        base = list(x.values())[:7]
        assert base == list(y.values())[:7]
        j, *w, u = base
        q = tuple(w)
        idx = left.pop((q, u), 0)
        r = right.pop((q, u), 0)
        a = x["classical"]
        b = y["classical"]
        c = x["outside_stable"] - idx
        d = y["outside_stable"]
        assert x["stable_image"] >= r and c >= 0
        key = charges(q, u)
        assert (
            j == key[0]
            and 2 * j == 2 * (key[1] + key[5])
            and key[1] == sum(key[2:5]) + 2 * key[5]
        )
        vals = [a, b, idx, r, a - idx - r, b, c, d]
        write(base + vals)
        chargeset[key].update(dict(zip(fields, vals, strict=True)))
    assert not left and not right
    emit("native.csv.gz", native, record)
    physical = io.StringIO()
    put = csv.writer(physical, lineterminator="\n").writerow
    put("j 2E 2R1 2R2 2R3 2JL 2JR".split() + fields)
    totals = defaultdict(Counter)
    for key, z in sorted(chargeset.items()):
        assert z["SO9_after"] == z["Sp4_after"], (key, z)
        assert z["SO9_outside_stable_after"] <= z["Sp4_outside_stable_after"]
        put(list(key) + [z[k] for k in fields])
        level = totals[key[0]]
        level.update(z)
        level.update(
            dict(
                charges=1,
                support=int(z["Sp4_after"] > 0),
                classical_differences=int(z["SO9_classical"] != z["Sp4_classical"]),
            )
        )
    emit("physical.csv.gz", physical, record)
    levels = io.StringIO()
    put = csv.writer(levels, lineterminator="\n").writerow
    order = ["charges", "support", "classical_differences"] + fields
    put(["j"] + order)
    for i, v in sorted(totals.items()):
        assert v["SO9_d1_in"] == v["SO9_d1_out"]
        put([i] + [v[k] for k in order])
    emit("levels.csv", levels, record)
    S = Counter()
    for v in totals.values():
        S.update(v)
    print(dict(S))
    assert (S["charges"], S["support"], S["classical_differences"]) == (
        59914,
        21267,
        2486,
    )
    assert [S[k] for k in fields] == [
        42325682,
        42281388,
        22147,
        22147,
        42281388,
        42281388,
        70,
        1435,
    ]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError("assertions required")
    main("--record" in sys.argv)
