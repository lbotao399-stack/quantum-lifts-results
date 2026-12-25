"""Complete magnetic and compact charges, both adjacent maps and Cartan tests."""

from collections import Counter, defaultdict
from pathlib import Path
from itertools import permutations
import csv
import gzip
import hashlib
import io
import json
import sys

from replay import BASE
from window import DATA, cartan, code, level, decompose

S = BASE.parent / "su_windows_20261220" / "data"


def routes(n, rows, c):
    paths = []
    for t, v in rows.items():
        for y, h in enumerate(v["H"]):
            if h == v["stable"][y]:
                continue
            assert h == v["stable"][y] + 1 and t[2] >= 2
            b = (y + (v["opposite"][y] if n == 3 else 0)) % 2
            p = t[3:].count(2)
            for r in range(-p, t[2] - 1):
                u = tuple(x - r for x in t[:3]) + (2,) * (p + r) + (1,) * t[3:].count(1)
                assert level(u) == level(t)
                length = y + 1 - r
                z = rows[u]
                assert 0 <= length <= sum(u)
                m = z["opposite"][length] if n == 3 else 0
                size = z["H"][length] - m if length % 2 == b else m
                if n == 3:
                    assert (
                        size
                        == z["C"][length][b]
                        - z["rank_by_sign"][length][b]
                        - z["rank_by_sign"][length - 1][b]
                    )
                lower = c[u, length] if length % 2 == b else 0
                assert size == lower, (n, t, y, b, r, u, length, size, lower)
                paths.append(
                    [
                        n,
                        level(t),
                        code(t),
                        y,
                        (-1) ** b,
                        r,
                        code(u),
                        length,
                        size,
                        lower,
                    ]
                )

    # Second enumeration without using the shift interval. For each
    # diagram and length match the compact top by physical charges.
    def charges(t):
        d = sum(t[3:])
        return tuple(2 * x + d for x in (t + (0, 0, 0))[:3]) + (t[3:].count(1),)

    full = defaultdict(list)
    for u, v in rows.items():
        for m in range(sum(u) + 1):
            full[charges(u), sum(u) - m].append((code(u), m))
    other = []
    for t, v in rows.items():
        for y, h in enumerate(v["H"]):
            if h > v["stable"][y]:
                for name, length in full[charges(t), sum(t) - y - 1]:
                    other.append((code(t), y, name, length))
    assert sorted(other) == sorted((a[2], a[3], a[6], a[7]) for a in paths)
    return sorted(paths)


PERM = [
    (p, (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :]))
    for p in permutations(range(3))
]


def expand(n, file):
    # key: level, doubled internal charges shifted by left spin,
    # doubled dotted magnetic weight, conjugation, doubled left spin.
    dims = Counter()
    parts = defaultdict(list)
    with gzip.open(file, "rt") as f:
        rd = csv.reader(f)
        cols = next(rd)
        ix = cols.index("classical")
        for row in rd:
            a = list(map(int, row))
            if n == 4:
                assert a[0] == 4
            j, u, v, i, k, flavour3, y, e = a[int(n == 4) : int(n == 4) + 8]
            h = a[ix]
            if not h:
                continue
            key = (
                j,
                2 * i + u + v,
                2 * k + u + v,
                2 * flavour3 + u + v,
                u - v,
                e,
                u + v + i + k + flavour3 - y,
            )
            assert j == 2 * sum((i, k, flavour3)) + 3 * (u + v) and key[-1] >= 0
            dims[key] += h
            parts[key].append([u, v, i, k, flavour3, y, h])
    # Multiply by the A2 and A1 Weyl denominators.
    compact = Counter()
    for key, val in dims.items():
        j, x, y, z, m, e, spin = key
        if m < 0 or min(x - y, y - z) < 0:
            continue
        h = 0
        for p, factor in PERM:
            a, b, c = (w + 2 * (p[i] - i) for i, w in enumerate((x, y, z)))
            h += factor * (
                dims[j, a, b, c, m, e, spin] - dims[j, a, b, c, m + 2, e, spin]
            )
        assert h >= 0
        if h:
            compact[key] = h
    # Invert by Gelfand-Tsetlin branching, including dotted weights.
    back = Counter()
    for (j, x, y, z, m, e, spin), h in compact.items():
        for a in range(y, x + 1, 2):
            for b in range(z, y + 1, 2):
                for c in range(b, a + 1, 2):
                    for k in range(-m, m + 1, 2):
                        back[j, c, a + b - c, x + y + z - a - b, k, e, spin] += h
    assert back == dims
    return dims, compact, parts


def adjacent(key, delta):
    return (*key[:-1], key[-1] + delta)


def matrices(n, f, wr, rows, cap):
    dims, compact, parts = expand(n, f)
    expected = Counter()
    for t, r in rows.items():
        if n == 4:
            for b in (0, 1):
                # The total absolute Euler lower bound equals the
                # full dimension. Thus every length has ordinary sign.
                assert sum((-1) ** (y + b) * w[b] for y, w in enumerate(r["C"])) == sum(
                    r["H"][b::2]
                )
        for q, count in decompose(t, cap).items():
            for y, h in enumerate(r["H"]):
                m = r["opposite"][y] if n == 3 else 0
                for e, value in ((1, h - m), (-1, m)):
                    if value:
                        expected[q, y, (-1) ** y * e] += count * value
    for key, v in parts.items():
        for a in v:
            assert expected.pop((tuple(a[:5]), a[5], key[-2])) == a[6]
    assert not expected
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        [
            "N",
            "j",
            "2R1+2JL",
            "2R2+2JL",
            "2R3+2JL",
            "2JR_magnetic",
            "C",
            "2JL",
            "dimension",
            "incoming_source",
            "outgoing_target",
            "rank_in",
            "rank_out",
            "kernel_out",
            "cokernel_in",
            "highest_multiplicity",
            "highest_incoming_source",
            "highest_outgoing_target",
            "native_summands",
        ]
    )
    for key, d in sorted(dims.items()):
        h = compact[key]
        inp, outp = adjacent(key, 1), adjacent(key, -1)
        w.writerow(
            [
                n,
                *key,
                d,
                dims[inp],
                dims[outp],
                0,
                0,
                d,
                d,
                h,
                compact[inp] if h else 0,
                compact[outp] if h else 0,
                json.dumps(sorted(parts[key]), separators=(",", ":")),
            ]
        )
    store(f"physical-su{n}.csv.gz", out.getvalue().encode(), wr)
    print(
        "SU",
        n,
        "harmonic dimensions",
        sum(dims.values()),
        "native summands",
        sum(map(len, parts.values())),
    )
    for label, tab in [("magnetic", dims), ("compact highest", compact)]:
        blocks = sum(bool(tab[adjacent(k, -1)]) for k in tab)
        entries = sum(d * tab[adjacent(k, -1)] for k, d in tab.items())
        print(
            label,
            "nonzero spaces",
            len(tab),
            "adjacent blocks",
            blocks,
            "rectangular entries",
            entries,
        )
    return sum(dims.values())


def store(s, raw, wr):
    path = DATA / s
    if wr:
        path.write_bytes(gzip.compress(raw, mtime=0) if s.endswith(".gz") else raw)
    test = path.read_bytes()
    assert (gzip.decompress(test) if s.endswith(".gz") else test) == raw
    print(s, hashlib.sha256(raw).hexdigest(), flush=True)


def main(work, cap, wr):
    f = work / "cart" / "routes"
    raw = f.read_bytes()
    store(f"su3-{cap}-cartan.jsonl.gz", raw, wr)
    four = (work / "four" / "check").read_bytes()
    assert four.splitlines()[-1] == b"ECCB Y11 Cartan 10 generated 10"
    store("four-columns.txt", four, wr)
    paths = []
    for n, p in [(3, DATA / f"su3-{cap}"), (4, S / "su4")]:
        rows = {
            tuple(v["t"]): v
            for v in json.loads(gzip.decompress(p.with_suffix(".json.gz").read_bytes()))
        }
        c = cartan(f, rows) if n == 3 else Counter({((5, 3, 3, 2), 11): 10})
        r = routes(n, rows, c)
        paths.extend(r)
        print(
            n,
            len(r),
            "candidates",
            sum(bool(x[-1]) for x in r),
            "with a nonempty destination",
        )
        assert matrices(
            n, p.with_suffix(".csv.gz"), wr, rows, cap if n == 3 else 28
        ) == sum(
            sum(v["H"]) * sum(decompose(t, cap if n == 3 else 28).values())
            for t, v in rows.items()
        )
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        [
            "N",
            "j",
            "t",
            "Y",
            "C",
            "dotted_shift",
            "target_t",
            "target_Y",
            "dimension",
            "Cartan_rank",
        ]
    )
    w.writerows(paths)
    store("partners.csv", out.getvalue().encode(), wr)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main(Path(sys.argv[1]), int(sys.argv[2]), "--write" in sys.argv)
