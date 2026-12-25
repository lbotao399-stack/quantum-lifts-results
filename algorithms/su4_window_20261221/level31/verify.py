"""Two signed rank profiles, absolute native dimensions and charge checks at 31."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import shutil
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE.parent))
import run as prior

if not __debug__:
    raise RuntimeError("enable assertions")


def code(t):
    return "".join(chr(i + 64) for i in t)


def shape(s):
    return tuple(ord(i) - 64 for i in s)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def extras():
    return {
        ("DBBBBA", 9),
        ("DBBBBA", 10),
        ("DBBBB", 9),
        ("EBBBB", 9),
        ("DCBBB", 9),
        ("BBBBBB", 9),
        ("EBBBB", 10),
    }


def read(file):
    ranks = {}
    for line in file.read_text().splitlines():
        tag, s, b, *values = line.split()
        t = shape(s)
        b = int(b)
        assert tag == "row" and b in (0, 1) and (t, b) not in ranks
        assert all(i > 0 for i in t) and sorted(t, reverse=True) == list(t)
        assert (len(t) <= 3 or t[3] <= 2) and level(t) == 31
        v = list(map(int, values))
        assert len(v) == 2 * (sum(t) + 1) and min(v) >= 0 and not v[-2]
        assert not any(v[2 * (1 - b) + 1 :: 4])
        ranks[t, b] = list(zip(v[::2], v[1::2]))
    assert len(ranks) == 84
    return ranks


def assemble(ranks, diagonal):
    old = json.load(gzip.open(HERE.parent / "level30/data/su4-30.json.gz"))
    assert len(old) == 424
    rows = {tuple(v["t"]): v for v in old}
    for t in sorted({t for t, b in ranks}, key=lambda t: (sum(t), t)):
        assert t not in rows
        row = {
            k: []
            for k in (
                "C",
                "H",
                "ranks",
                "rank_by_sign",
                "stable",
                "products",
                "proper_by_sign",
                "opposite",
            )
        }
        row["t"] = list(t)
        for y in range(sum(t) + 1):
            parts = [ranks[t, b][y] for b in (0, 1)]
            r = [v[0] for v in parts]
            c = [sum(parts[b]) + ranks[t, b][y - 1][0] for b in (0, 1)]
            h = parts[y % 2][1]
            assert parts[1 - y % 2][1] == 0
            stable = h - int((code(t), y) in extras())
            proper = stable - int(y in (2, 3, 4) and t == (y,) + (1,) * (sum(t) - y))
            assert 0 <= proper <= stable <= h
            row["C"].append(c)
            row["H"].append(h)
            row["rank_by_sign"].append(r)
            row["ranks"].append(sum(r))
            row["opposite"].append(0)
            row["stable"].append(stable)
            row["products"].append(proper)
            row["proper_by_sign"].append([proper, 0] if y % 2 == 0 else [0, proper])
        rows[t] = row
    missing = Counter()
    for t, row in rows.items():
        if not t:
            continue
        for y, h in enumerate(row["stable"]):
            k = h - diagonal[code(t), y]
            assert k >= 0
            if k:
                missing[code(t), y] = k
    assert missing == Counter(
        {
            ("FDDA", 11): 1,
            ("FDDA", 12): 1,
            ("FDD", 11): 1,
            ("GDD", 11): 1,
            ("GDD", 12): 1,
            ("DDDB", 11): 1,
            ("FED", 11): 1,
        }
    ), missing
    print("Independent finite image tests", sorted(missing))
    return rows


def stable_parents(rows, t, y):
    # Leave the final translation, quadratic, cubic or quartic formal.
    result = []
    for u, row in rows.items():
        k = sum(t) - sum(u)
        if k not in (1, 2, 3, 4) or not u or len(u) not in (len(t) - 1, len(t)):
            continue
        if not all(a >= b for a, b in zip(t, u)):
            continue
        if not all(a >= b for a, b in zip(u, t[1:])):
            continue
        m = y - (0 if k == 1 else k)
        if 0 <= m <= sum(u):
            result.append((code(u), m, row["stable"][m]))
    return sorted(result)


def product_bounds(rows):
    a = stable_parents(rows, shape("BBBBBB"), 9)
    assert a == [("BBBBB", 7, 0), ("BBBBBA", 9, 0)], a
    print("All possible last parents at BBBBBB", a)
    for t, y, n in [
        ("DBBBBA", 10, 33),
        ("FDDA", 12, 860),
        ("EBBBB", 10, 62),
        ("FDD", 11, 176),
        ("DDDB", 11, 120),
        ("GDD", 11, 310),
        ("GDD", 12, 362),
    ]:
        assert sum(m for _, _, m in stable_parents(rows, shape(t), y)) == n, (t, y)
        print("Last columns", t, y, n)
    for t, y, c, r, q, h in [
        ("DBBBBA", 10, 20003, 13386, 6608, 9),
        ("BBBBBB", 9, 720, 470, 249, 1),
        ("EBBBB", 10, 12591, 7817, 4753, 21),
    ]:
        row = rows[shape(t)]
        assert row["C"][y][y % 2] == c
        assert (
            row["rank_by_sign"][y - 1][y % 2] == r
            and row["rank_by_sign"][y][y % 2] == q
        )
        assert row["H"][y] == h == c - r - q
        assert row["products"][y] == row["stable"][y] == h - 1


def selection(rows):
    assert {
        (code(t), y)
        for t, v in rows.items()
        for y, h in enumerate(v["H"])
        if h > v["stable"][y]
    } == extras()
    primary = []
    gains = []
    for s, y in sorted(extras(), key=lambda k: (sum(shape(k[0])), k)):
        t = shape(s)
        assert t[2] == 2
        parents = [
            (v, i)
            for v, i in primary
            if i == y
            and len(v) <= len(t)
            and all(a - b in (0, 1) for a, b in zip(t, v + (0,) * len(t)))
        ]
        if parents:
            assert parents == [(shape("DBBBB"), 9)]
            print(s, y, "translated from", code(parents[0][0]))
            continue
        primary.append((t, y))
        for r in range(1, 1 + t[3:].count(2)):
            u = tuple(i + r for i in t[:3]) + t[3 + r :]
            assert u in rows and level(u) == level(t)
            if (y + r) % 2 == y % 2:
                gains.append((s, y, r, code(u), y + r))
    assert set(gains) == {
        ("DBBBB", 9, 2, "FDD", 11),
        ("BBBBBB", 9, 2, "DDDB", 11),
        ("EBBBB", 10, 2, "GDD", 12),
        ("DBBBBA", 10, 2, "FDDA", 12),
    }
    print("Potential new leading images", sorted(gains))


def verify(rows, alt):
    assert rows.keys() == alt.keys() and len(rows) == 466
    assert sum(2 * len(r["C"]) for r in rows.values()) == 11590
    for t, row in rows.items():
        d = sum(t)
        assert row["opposite"] == [0] * (d + 1)
        for b in (0, 1):
            assert sum((-1) ** y * c[b] for y, c in enumerate(row["C"])) == (
                (-1) ** b * sum(row["H"][b::2])
            )
        for y, h in enumerate(row["H"]):
            assert h - row["stable"][y] == int((code(t), y) in extras())
            assert row["stable"][y] - row["products"][y] == int(
                not t or y in (2, 3, 4) and t == (y,) + (1,) * (d - y)
            )
    print("Signed Euler tests", 2 * len(rows))


def finite_counts(rows):
    sys.path.insert(0, str(HERE.parent.parent / "su_windows_20261220"))
    import characters as c

    c.LIMIT[4] = 31
    assert set(rows) == set(c.diagrams(4))
    for t, row in rows.items():
        assert c.cochains(4, t) == row["C"]
        assert c.top(4, t) == row["H"][-1]
        if code(t) in ("GEC", "HDC"):
            assert c.top(4, t) == 1 and sum(t) == 15
            for b in (0, 1):
                a = row["C"][-2][b]
                incoming = row["rank_by_sign"][-3][b]
                n = row["C"][-1][b]
                outgoing = n - b
                assert row["rank_by_sign"][-2][b] == outgoing
                assert a - incoming - outgoing == (row["H"][-2] if b == 0 else 0)
                print(
                    "terminal",
                    code(t),
                    b,
                    14,
                    a,
                    incoming,
                    outgoing,
                    a - incoming - outgoing,
                    "top",
                    n,
                    b,
                )
    print("All signed cochain multiplicities and all scalar quotients agree")
    sys.path.pop(0)


def check(work, record):
    prior.stage(work)
    import unitary
    import results
    import audit
    import four

    raw = (HERE.parent / "level30/data/cartan.txt").read_text()
    diagonal = Counter()
    for line in raw.splitlines():
        s, y, n, h = line.split()
        assert 0 <= int(h) <= int(n) and (s, int(y)) not in diagonal
        diagonal[s, int(y)] = int(h)
    spectra = []
    for p in (251, 239):
        f = DATA / f"ranks-{p}.txt"
        print(f.name, sha256(f.read_bytes()).hexdigest())
        spectra.append(assemble(read(f), diagonal))
    a, b = spectra
    assert a == b
    finite_counts(a)
    selection(a)
    product_bounds(a)
    folder = work / "data"
    shutil.copytree(HERE.parent / "level30/data", folder, dirs_exist_ok=True)
    target = folder / "su4-31-239.json"
    data = (
        json.dumps(results.pack(b), separators=(",", ":"), sort_keys=True) + "\n"
    ).encode()
    if record:
        target.write_bytes(data)
    else:
        shutil.copytree(DATA, folder, dirs_exist_ok=True)
    assert target.read_bytes() == data
    unitary.write("SU4", 31, list(a.values()), record)
    four.verify(
        {t: v for t, v in a.items() if level(t) < 30},
        {t: v for t, v in b.items() if level(t) < 30},
    )
    four.verify = verify
    audit.complete("SU4", 31)

    import types

    charges = types.ModuleType("charges31")
    path = HERE.parent / "charges.py"
    charges.__file__ = str(path)
    text = path.read_text()
    assert text.count("30: 424") == 1
    exec(
        compile(text.replace("30: 424", "30: 424,31:466"), str(path), "exec"),
        charges.__dict__,
    )

    charges.check(work, 31, record)
    with (
        gzip.open(folder / "su4-31.csv.gz") as f,
        gzip.open(folder / "su4-30.csv.gz") as g,
    ):
        assert next(f) == next(g)
        assert [r for r in f if int(r.split(b",", 1)[0]) <= 30] == list(g)
    print("Signed native rows agree through 30")
    if record:
        for name in (
            "su4-31.json.gz",
            "su4-31-239.json",
            "su4-31.csv.gz",
            "su4-31-summary.json",
            "physical-su4.csv.gz",
            "partners.csv",
        ):
            shutil.copyfile(folder / name, DATA / name)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    with TemporaryDirectory() as tmp:
        check(Path(tmp), bool(sys.argv[1:]))
