"""Native length ledger and independent finite, stable and power-sum checks."""


import csv, gzip, hashlib, io, json, sys
from collections import defaultdict, Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEVEL = 29
sys.path.insert(0, str(ROOT.parent / "su_windows_20261220"))
sys.path.append(str(ROOT.parent / "so11_window_20261220"))
import scope, review_native
from aggregate import weights, j
from review_native import decompose, orbit, native, stable_test

KEYS = "cover finite relations cover_out ideal_out ideal_H stable Q0_out H stable_image products stable_products seeds".split()
TYPES = "H stable_image products stable_products".split()


def ranks(z, h):
    result = []
    r = 0
    for i, n in zip(z, h, strict=True):
        r = i - n - r
        assert r >= 0
        result.append(r)
    assert not r
    return result


def name(t):
    return "".join(chr(64 + x) for x in t)


def diag():
    V = Counter({((), 0): 1})
    for v in (ROOT / "data/cartan.txt").read_text().splitlines():
        a, y, n, k = v.split()
        t = tuple(ord(i) - 64 for i in a)
        key = (t, int(y))
        assert key not in V and int(n) >= int(k) >= 0
        V[key] = int(k)
    assert len(V) == 895
    return V


def dims(group, inputs, ideal, checks, defect):
    # defect(t,y) is the kernel dimension of H^y(I) -> H^y(C).
    R = diag()
    z = []
    for item in inputs:
        t = tuple(item["t"])
        d = sum(t)
        item["checks"] = checks.get(t, {})
        item["ideal_H"] = [ideal[t, y] for y in range(d + 1)]
        item["ideal_out"] = ranks(item["relations"], item["ideal_H"])
        item["cover_out"] = ranks(item["cover"], item["stable"])
        item["ideal_kernel"] = []
        for k in KEYS[8:]:
            item[k] = []
        for y, v in enumerate(item["stable"]):
            e = defect(t, y)
            assert 0 <= e <= ideal[t, y] and (y % 2 == 0 or e == ideal[t, y] and not v)
            item["ideal_kernel"].append(e)
            a = v - ideal[t, y] + e
            h = a + defect(t, y + 1)
            c = a - int(not t or y in (2, 4, 6) and t == (y,) + (1,) * (d - y))
            b = c
            if group == "so7":
                if y == 10:
                    b += h - a - int(name(t) == "ECCAA")
                seed = (
                    (y == 8 and name(t) == "CCC")
                    or (y == 10 and name(t) == "ECCAA")
                    or y == 11
                    and h > a
                )
            else:
                if y == 11:
                    b += h - a
                seed = (y == 9 and name(t) in ("EBBB", "CBBBB")) or (
                    y == 10 and name(t) == "ECCAA"
                )
            assert (
                0 <= c <= min(a, b) <= max(a, b) <= h
                and 0 <= int(seed) <= h - a - b + c
            )
            assert v >= a >= R[t, y] and (e == 0 or a == R[t, y]), (
                name(t),
                y,
                a,
                e,
                R[t, y],
            )
            for k, n in zip(KEYS[8:], (h, a, b, c, int(seed)), strict=True):
                item[k].append(n)
        item["Q0_out"] = ranks(item["finite"], item["H"])
        z.append(item)
    z.sort(key=lambda v: (sum(v["t"]), v["t"]))
    assert len(z) == len({tuple(v["t"]) for v in z}) == 358
    return z


def expansion(table):
    state = defaultdict(Counter)
    connected = Counter()
    for row in table:
        t = tuple(row["t"])
        qs = {q: n for q, n in weights(t).items() if j(q) <= LEVEL}
        assert qs and qs == decompose(t, LEVEL)
        if t and not t[0] % 2 and all(i == 1 for i in t[1:]):
            for q, n in qs.items():
                connected[q, t[0]] += n
        for y in range(1 + sum(t)):
            cols = [(k, row[k][y]) for k in KEYS if row[k][y]]
            if not cols:
                continue
            for q, r in qs.items():
                if q != orbit(q):
                    continue
                dst = state[q, y]
                for k, v in cols:
                    dst[k] += r * v
    stable_test(state, connected)
    return state


def sha(data):
    return hashlib.sha256(data).hexdigest()


def save(filename, data, record):
    path = DATA / filename
    compressed = filename.endswith(".gz")
    if record:
        DATA.mkdir(exist_ok=True)
        path.write_bytes(
            gzip.compress(data, compresslevel=9, mtime=0) if compressed else data
        )
    b = path.read_bytes()
    assert data == (gzip.decompress(b) if compressed else b)
    print(filename, sha(data), len(data))
    return sha(data)


def dotted(state, q, y):
    def prev(a, b):
        r = (q[0] - a, q[1] - b) + q[2:]
        if min(r) < 0 or not any(r):
            return Counter()
        return state.get((orbit(r), y), Counter())

    x, z, w = prev(1, 0), prev(0, 1), prev(1, 1)
    return [x[k] + z[k] - w[k] for k in TYPES]


def ledger(group, table, record):
    global DATA
    DATA = ROOT / "data"
    OLD = ROOT.parent / "so11_window_20261220"
    if group == "sp3":
        from dimensions import finite

        review_native.weyl = finite
    raw = "".join(scope.blocks()).encode()
    assert (
        sha(raw) == "4ee30ad73b4009c1904170675c1d6a876c48d6ff6afba54fbf3c864b24a92f7e"
    )
    assert raw == gzip.decompress((OLD / "scope.csv.gz").read_bytes())
    src = csv.reader(io.StringIO(raw.decode()))
    extra = "stable_cochains finite_cochains finite_identities stable_Q0_out ideal_Q0_out ideal_H stable_H Q0_in Q0_out classical stable_image proper_products stable_products translations translated_stable translated_products translated_stable_products outside_stable outside_products outside_products_and_translations outside_stable_and_products outside_stable_products_and_translations seeds_mod_stable_products".split()
    header = next(src) + extra
    s = io.StringIO()
    write = csv.writer(s, lineterminator="\n").writerow
    write(header)
    rows = defaultdict(Counter)
    state = expansion(table)
    empty = Counter()
    omitted = Counter()
    for line in src:
        level, m, n, i, k, l, y, sign = map(int, line)
        q = m, n, i, k, l
        if level > LEVEL:
            omitted[level] += 1
            continue
        assert j(q) == level and sign == 1
        r = orbit(q)
        row = state.get((r, y), empty)
        prev = state.get((r, y - 1), empty)
        assert (row["cover"], row["finite"]) == native(y, r)
        assert row["cover"] - row["finite"] == row["relations"]
        h, a, b, c = [row[t] for t in TYPES]
        tp, ta, tb, tc = dotted(state, q, y)
        assert h == row["finite"] - prev["Q0_out"] - row["Q0_out"]
        assert (
            0 <= tc <= ta <= tp <= h
            and tc <= tb <= tp
            and tc <= c
            and tb <= b
            and ta <= a
        )
        assert ta + tb - tc <= tp and a + b - c <= h and b + tp - tb <= h
        exc = h - a - b + c
        reduced = exc - tp + ta + tb - tc
        assert 0 <= row["seeds"] <= reduced <= exc
        vals = [row[t] for t in KEYS[:7]] + [
            prev["Q0_out"],
            row["Q0_out"],
            h,
            a,
            b,
            c,
            tp,
            ta,
            tb,
            tc,
            h - a,
            h - b,
            h - b - tp + tb,
            exc,
            reduced,
            row["seeds"],
        ]
        assert min(vals) >= 0
        write(line + vals)
        target = rows[level]
        target.update(dict(zip(extra, vals, strict=True)))
        target.update(
            dict(
                charges=int(not y),
                blocks=1,
                nonzero=int(h > 0),
                empty_cochains=int(not row["finite"]),
                odd_length=h * (y % 2),
                support=int(
                    not y
                    and any(state.get((r, p), empty)["H"] for p in range(sum(q) + 1))
                ),
            )
        )
    assert sum(v["blocks"] for v in rows.values()) + sum(omitted.values()) == 219464
    fields = "charges support blocks empty_cochains nonzero odd_length".split() + extra
    v = io.StringIO()
    put = csv.writer(v, lineterminator="\n").writerow
    put(["level", "omitted"] + fields)
    for level, z in sorted(rows.items()):
        put([level, omitted[level]] + [z[f] for f in fields])
    summary = {"level": LEVEL, "scope_sha256": sha(raw), "omitted": dict(omitted)}
    for key, select in [("complete", range(LEVEL + 1))]:
        values = {f: sum(rows[level][f] for level in select) for f in fields}
        summary[key] = values
        print(key, values)
    prior = ROOT.parent / (group + "_window_20261221") / "data" / (group + ".csv.gz")
    prior_rows = list(
        csv.reader(io.StringIO(gzip.decompress(prior.read_bytes()).decode()))
    )
    assert list(csv.reader(io.StringIO(s.getvalue())))[: len(prior_rows)] == prior_rows
    print("unchanged native rows through 27", len(prior_rows) - 1)
    data = json.dumps(table, sort_keys=True, separators=(",", ":")).encode()
    for key, fn, b in (
        ("native", group + ".csv.gz", s.getvalue().encode()),
        ("diagrams", group + ".json.gz", data),
        ("levels", group + "-levels.csv", v.getvalue().encode()),
    ):
        summary[key + "_sha256"] = save(fn, b, record)
    save(
        group + "-summary.json",
        (json.dumps(summary, sort_keys=True, indent=2) + "\n").encode(),
        record,
    )
