"""Complete adjacencies and compact highest weight tests for both defining traces."""

from collections import Counter, defaultdict
from pathlib import Path
from hashlib import sha256
import csv, gzip, importlib.util, sys
from pages import data, orders, code, shape, output, DATA, HERE

path = HERE.parent / "so7_sp3_29_20261221/physical.py"
spec = importlib.util.spec_from_file_location("compact", path)
compact = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compact)


def key(t, y):
    h = sum(t[3:])
    return (*[2 * a + h for a in (t + (0,) * 3)[:3]], t[3:].count(1), sum(t) - y)


def partners(record):
    d = data()
    H, S, T, B, U, R, G, outside, steps = orders(d)
    index = defaultdict(set)
    for t, v in d.items():
        for y in range(len(v["H"])):
            index[key(t, y)].add((t, y))
    rows = []
    bottom = {("CBBB", 7), ("CCCAA", 8), ("CBBBB", 8)}
    for (t, y), n in sorted((H - S).items()):
        *w, u = key(t, y)
        candidates = set()
        tag = (code(t), y)
        for r in range(-t[3:].count(2), t[2] - 1):
            a = tuple(i - r for i in t[:3]) + (2,) * max(r, 0) + t[3 - min(r, 0) :]
            k = y + 1 - r
            candidates.add((a, k))
            if tag in bottom:
                assert H[a, k] == 0
            rows.append([*tag, n, r, code(a), k, H[a, k], T[a, k], R[a, k]])
        assert candidates == index[(*w, u - 1)]
        if tag in bottom or tag == ("EEE", 10):
            print(
                "bottom", *tag, [(code(a), k, H[a, k]) for a, k in sorted(candidates)]
            )
    print(
        "sources",
        len(H - S),
        "shifts",
        len(rows),
        "nonempty",
        sum(a[-3] > 0 for a in rows),
    )
    output(
        "partners.csv",
        "source Y nonstable shift target length classical after diagonal",
        rows,
        record,
    )


def inspect(record):
    for f in (Path(__file__), path, HERE / "pages.py", DATA / "physical.csv.gz"):
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(HERE.parent))
    partners(record)
    with gzip.open(DATA / "physical.csv.gz", "rt") as f:
        raw = [
            dict(zip(a.keys(), map(int, a.values()), strict=True))
            for a in csv.DictReader(f)
        ]
    statistics = []
    for name in (
        "classical",
        "d1_out",
        "d1_in",
        "survivors",
        "reduced",
        "simple",
        "outside",
    ):
        print(name)
        m = {tuple(x.values())[:7]: x[name] for x in raw}
        k = compact.compact_counts(m)
        a = Counter()
        for (j, e, x, y, z, u, v), n in m.items():
            if n:
                a[j, x + u, y + u, z + u, v, u] += n
        statistics.append((a, k))
    for i, tag in enumerate(("magnetic", "compact")):
        a, o, h, z, b, g, x = (v[i] for v in statistics)
        assert a == z + o + h and z == b + g + x
        assert Counter({(*t[:-1], t[-1] - 1): n for t, n in o.items()}) == h
        rows = []
        for t in sorted(a):
            m, k = (*t[:-1], t[-1] - 1), (*t[:-1], t[-1] + 1)
            assert o[t] <= a[m] and h[t] <= a[k]
            rows.append(
                [
                    *t,
                    a[t],
                    a[k],
                    a[m],
                    h[t],
                    o[t],
                    a[t] - o[t],
                    a[m] - o[t],
                    z[t],
                    z[k],
                    z[m],
                    b[t],
                    g[t],
                    x[t],
                ]
            )
        output(
            "physical-" + tag + ".csv.gz",
            "j 2R1_plus_2JL 2R2_plus_2JL 2R3_plus_2JL 2JR 2JL classical incoming_space outgoing_space rank_in rank_out kernel_out cokernel_out survivors incoming_after outgoing_after reduced simple outside",
            rows,
            record,
        )
        if tag == "compact":
            print("nonzero ranks", sorted(o.items()))
            print(*[r for r in rows if r[9] or r[10]], sep="\n")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError()
    inspect(bool(sys.argv[1:]))
