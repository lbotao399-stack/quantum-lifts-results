"""Pair the two physical characters using every native weight and every length."""

from collections import Counter, defaultdict
from pathlib import Path
import hashlib, importlib.util, json, csv, gzip, io, sys

ROOT = Path(__file__).resolve().parent
SO = SP = ROOT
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
        if 2 * sum(t) + sum(q[:2]) <= 29:
            v[q] = n
    return v


def ranks(so, sp):
    from first import bounds

    lo = bounds(so)
    assert so.keys() == sp.keys() and len(so) == 358
    R = Counter({((), 0): 1})
    for line in (ROOT / "data/cartan.txt").read_text().splitlines():
        a, y, h, k = line.split()
        R[shape(a), int(y)] = int(k)
    arrows = Counter()
    keep = set()
    other = set()
    for t, u in so.items():
        for y, n in enumerate(u["H"]):
            e = n - u["stable_image"][y]
            if e and t[2] >= 3:
                d = shifted(t)
                assert y in (8, 10)
                k = lo.pop((t, 8) if y == 8 else (d, 10), 0)
                z = so[d]["stable_image"][y] - R[d, y]
                assert k == min(e, z), (code(t), e, k, z)
                arrows[t, y] = k
                if k < e:
                    assert e == k + 1 and t[2] == 3
                    keep.add((code(t), y))
            elif e:
                assert e == 1 and y == 11 and t[2] == 2
            v = sp[t]
            if v["H"][y] > v["stable_image"][y] and t[2] > 2:
                other.add((code(t), y))
                w = shifted(t)
                if y == 10:
                    assert sp[w]["H"][10] == R[w, 10]
                else:
                    assert t == shape("ECCB") and w == shape("DBBBB")
    assert other == {("ECCB", 9), ("ECCAA", 10)}
    assert keep == {(a, 10) for a in ("DCCB", "DCCBA", "ECCB", "DDCB", "ECCAA")}
    assert not lo
    return +arrows


def first():
    so = diagram(SO, "so7")
    sp = diagram(SP, "sp3")
    arrows = ranks(so, sp)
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
        print(code(t), code(s), y, n, n * sum(q.values()))
    assert left.total() == right.total() == 5283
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
            yield {k: int(v) for k, v in line.items()}


def main(record):
    left, right = first()
    chargeset = defaultdict(Counter)
    native = io.StringIO()
    write = csv.writer(native, lineterminator="\n").writerow
    write(
        "j n_plus n_minus theta_1 theta_2 theta_3 length SO7_classical Sp3_classical SO7_d1_out SO7_d1_in SO7_after Sp3_after SO7_outside_stable_after Sp3_outside_stable_after".split()
    )
    fields = "SO7_classical Sp3_classical SO7_d1_out SO7_d1_in SO7_after Sp3_after SO7_outside_stable_after Sp3_outside_stable_after".split()
    for x, y in zip(
        source(SO / "data/so7.csv.gz"), source(SP / "data/sp3.csv.gz"), strict=True
    ):
        base = list(x.values())[:7]
        assert base == list(y.values())[:7]
        j, *w, u = base
        q = tuple(w)
        l = left.pop((q, u), 0)
        r = right.pop((q, u), 0)
        a = x["classical"]
        b = y["classical"]
        c = x["outside_stable"] - l
        d = y["outside_stable"]
        assert x["stable_image"] >= r and c >= 0
        key = charges(q, u)
        assert (
            j == key[0]
            and 2 * j == 2 * (key[1] + key[5])
            and key[1] == sum(key[2:5]) + 2 * key[5]
        )
        vals = [a, b, l, r, a - l - r, b, c, d]
        write(base + vals)
        chargeset[key].update(dict(zip(fields, vals, strict=True)))
    assert not left and not right
    emit("native.csv.gz", native, record)
    physical = io.StringIO()
    put = csv.writer(physical, lineterminator="\n").writerow
    put("j 2E 2R1 2R2 2R3 2JL 2JR".split() + fields)
    totals = defaultdict(Counter)
    for key, z in sorted(chargeset.items()):
        assert z["SO7_after"] == z["Sp3_after"], (key, z)
        assert z["SO7_outside_stable_after"] <= z["Sp3_outside_stable_after"]
        put(list(key) + [z[k] for k in fields])
        level = totals[key[0]]
        level.update(z)
        level.update(
            dict(
                charges=1,
                support=int(z["Sp3_after"] > 0),
                classical_differences=int(z["SO7_classical"] != z["Sp3_classical"]),
            )
        )
    emit("physical.csv.gz", physical, record)
    levels = io.StringIO()
    put = csv.writer(levels, lineterminator="\n").writerow
    order = ["charges", "support", "classical_differences"] + fields
    put(["j"] + order)
    for i, v in sorted(totals.items()):
        assert v["SO7_d1_in"] == v["SO7_d1_out"]
        put([i] + [v[k] for k in order])
    emit("levels.csv", levels, record)
    S = Counter()
    for v in totals.values():
        S.update(v)
    print(dict(S))
    assert [S[k] for k in fields] == [
        12423506,
        12412940,
        5283,
        5283,
        12412940,
        12412940,
        666,
        3296,
    ]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError("assertions required")
    main("--record" in sys.argv)
