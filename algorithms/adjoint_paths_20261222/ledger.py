"""Multiplicity checks and direct expansion of the complete native universe."""

from pathlib import Path
from hashlib import sha256
from collections import Counter, defaultdict
import io, csv, gzip, json, sys
from engine import read, store
from hooks import c, level as depth
from native import decompose, native

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "frontier_20261220"))
from manifest import charges, level, weights

if not __debug__:
    raise RuntimeError("enable assertions")


def shapes(cap):
    for n in range(cap // 2 + 1):
        for t in c.partitions(n):
            if depth(t) <= cap and (len(t) <= 3 or t[3] <= 2):
                yield t


def load(folder, cap, signs, stem="rows"):
    A = {}
    for p in (251, 239):
        f = folder / f"{stem}-{p}.jsonl.gz"
        r = read(f)
        store(f, r, False)
        q = {(tuple(v["t"]), v["sign"], v["Y"]): v for v in r}
        assert len(q) == len(r)
        assert set(q) == {
            (t, b, y) for t in shapes(cap) for b in signs for y in range(sum(t) + 1)
        }
        for (t, b, y), v in q.items():
            d = sum(t)
            n, h, r, s, g = [v[k] for k in ("C", "H", "rank", "stable", "generated")]
            assert n == r + h + (q[t, b, y - 1]["rank"] if y else 0)
            assert min(r, h, s, g) >= 0 and (y < d or not r)
            val = (n, h, r, s, g)
            assert val == A.setdefault((t, b, y), val)
            if not t:
                assert val == (1, 1, 0, 1, 0) if b == 1 else val == (0, 0, 0, 0, 0)
                continue
            assert h >= g >= s
            if "basic" in v:
                assert len(t) == 1 and h == v["basic"] == g == s and y == d
                continue
            used = 0
            for parent, bit, m, k, l, cols in v.get("parents", []):
                u = tuple(parent)
                a = q[u, (-1) ** bit, m]
                assert k == d - sum(u) and u and k > 0 and (k == 1 or k % 2 == 0)
                assert len(t) in (len(u), len(u) + 1)
                assert all(i >= j for i, j in zip(t, u)) and all(
                    i >= j for i, j in zip(u, t[1:])
                )
                assert m == y - (0 if k == 1 else k)
                if k == 1:
                    assert l == 0 and b == a["sign"]
                else:
                    w = q[(k,), b * a["sign"], k]
                    assert 0 <= l < w["basic"]
                assert cols and len(cols) == len(set(cols))
                for col in cols:
                    assert 0 <= col < a["H"]
                    if used < s:
                        assert col < a["stable"]
                    elif k == 1:
                        assert col < a["generated"]
                    used += 1
            assert used == g
            if h > g:
                assert "complement" in v and "dual" in v
    return A


def record(path, data, write):
    if write:
        assert not path.exists()
        path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)
    check = path.read_bytes()
    assert data == (gzip.decompress(check) if path.suffix == ".gz" else check)
    print(sha256(data).hexdigest(), path.name, flush=True)


def expand(folder, group, cap, signs, table, write):
    raw = defaultdict(Counter)
    columns = (
        "cochains Q0_out H stable marked proper stable_proper d1_out d1_in".split()
    )
    for t in shapes(cap):
        a = {q: m for q, m in weights(t).items() if level(q) <= cap}
        assert a and a == decompose(t, cap)
        for b in signs:
            for y in range(sum(t) + 1):
                key = t, b, y
                v = table[key]
                assert len(v) == len(columns) and min(v) >= 0
                if not v[0]:
                    assert not any(v)
                    continue
                for q, m in a.items():
                    dest = raw[q, b, y]
                    for i, n in enumerate(v):
                        if n:
                            dest[columns[i]] += m * n
    print("Full weight check", len(raw), flush=True)
    output = io.StringIO()
    names = (
        "j n_plus n_minus theta_1 theta_2 theta_3 sign Y".split()
        + columns
        + " Q0_in outside_stable outside_marked outside_proper outside_stable_and_proper dotted dotted_proper primitive_mod_dotted survivors".split()
    )
    wr = csv.writer(output, lineterminator="\n")
    wr.writerow(names)
    totals = [Counter() for _ in range(cap + 1)]
    seen = set()
    for q in charges(cap):
        assert q not in seen
        seen.add(q)
        j = level(q)
        total = totals[j]
        total["charges"] += 1
        for b in signs:
            prev = 0
            for y in range(sum(q) + 1):
                v = raw.get((q, b, y), Counter())
                n, r, h, s, u, p, e, o, i = [v[k] for k in columns]
                assert n == native(group, y, q, b) == h + r + prev, (
                    q,
                    y,
                    b,
                    n,
                    native(group, y, q, b),
                )
                assert (
                    h >= o + i and s >= e and p >= e and s <= u <= h and h >= s + p - e
                )

                def dotted(k):
                    def at(l, r):
                        parent = (q[0] - l, q[1] - r) + q[2:]
                        return (
                            raw.get((parent, b, y), Counter())[k] if any(parent) else 0
                        )

                    return at(1, 0) + at(0, 1) - at(1, 1)

                dot = dotted("H")
                pd = dotted("proper")
                assert 0 <= pd <= dot <= h and pd <= p and h - p >= dot - pd
                row = [
                    j,
                    *q,
                    b,
                    y,
                    n,
                    r,
                    h,
                    s,
                    u,
                    p,
                    e,
                    o,
                    i,
                    prev,
                    h - s,
                    h - u,
                    h - p,
                    h - s - p + e,
                    dot,
                    pd,
                    h - p - dot + pd,
                    h - o - i,
                ]
                wr.writerow(row)
                total.update(dict(zip(names[8:], row[8:], strict=True)))
                total["blocks"] += 1
                total["nonzero"] += int(h > 0)
                total["nonzero_cochains"] += int(n > 0)
                prev = r
            assert not prev
    allrows = sum(totals, Counter())
    assert (
        allrows["d1_in"] == allrows["d1_out"] and allrows["Q0_in"] == allrows["Q0_out"]
    )
    assert len(raw) == allrows["nonzero_cochains"]
    for j, a in enumerate(totals):
        assert a["d1_in"] == a["d1_out"] and a["Q0_in"] == a["Q0_out"]
    print(dict(allrows))
    print(cap, dict(totals[-1]))
    record(folder / "native.csv.gz", output.getvalue().encode(), write)
    record(
        folder / "levels.json",
        (
            json.dumps(
                dict(
                    group="SO8" if group == "D4" else group,
                    cap=cap,
                    levels=totals,
                    totals=allrows,
                ),
                indent=2,
                sort_keys=True,
            )
            + "\n"
        ).encode(),
        write,
    )
    return allrows
