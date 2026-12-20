"""Certify the rational ranks and restore all ordered native charge blocks."""

from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

from replay import HERE, BASE, readrows

if not __debug__:
    raise RuntimeError("enable assertions")
sys.path.insert(0, str(BASE))
import unitary
from native_counts import decompose, decompositions
from verify_su import finite

DATA = HERE / "data"
unitary.DATA = DATA


def code(t):
    return "".join(chr(i + 64) for i in t)


def shape(s):
    return tuple(ord(i) - 64 for i in s)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def vertical(u, t):
    return len(u) <= len(t) and all(
        x - y in (0, 1) for x, y in zip(t, u + (0,) * len(t))
    )


def loadbase():
    a = json.loads(gzip.decompress((BASE / "data/su3-32.json.gz").read_bytes()))
    rows = {tuple(r["t"]): r for r in a}
    assert len(rows) == 542
    return rows


def signed(file, rows):
    v = {}
    for line in file.read_text().splitlines():
        w = line.split()
        if not w:
            continue
        assert w[0] != "over", line
        if w[0] != "row":
            continue
        t = shape(w[1])
        i = int(w[2])
        assert i in (0, 1) and (t, i) not in v
        a = list(map(int, w[3 : w.index("elapsed")]))
        r, h = a[::2], a[1::2]
        assert len(h) == len(r) == sum(t) + 1 and min(a) >= 0 and r[-1] == 0
        assert [x + y + z for x, y, z in zip(h, r, [0] + r)] == [
            m[i] for m in rows[t]["C"]
        ]
        v[t, i] = r
    return v


def counts(path, cartan_only=False):
    p = path.read_text().splitlines()
    _, prime, fold, n, k = map(int, p[0].split())
    assert n == 3 and fold == int(not cartan_only) and prime in (239, 251)
    assert prime == (251 if cartan_only else int(path.parent.name))
    out = {}
    for u in readrows(path):
        t = tuple(u[1 : 1 + u[0]])
        assert t not in out
        a = u[2 + u[0] + k :]
        assert len(a) == 2 * (1 + sum(t))
        out[t] = [list(w) for w in zip(a[::2], a[1::2])]
    return out


def compare(work, cap):
    rows = loadbase()
    v = counts(work / "251" / "table")
    assert v == counts(work / "239" / "table")
    assert set(v) == {
        t for d in range(cap // 2 + 1) for t in decompositions(d) if decompose(t, cap)
    }
    new = set(v) - set(rows)
    for t, n in v.items():
        if t not in new:
            assert n == rows[t]["C"]
        else:
            assert level(t) == cap
            rows[t] = dict(t=list(t), C=n)
    assert len(new) == 58 and cap == 33
    bounds = []
    for k in ("251", "239"):
        d = work / k
        ref = signed(d / "controls", rows)
        assert set(ref) == {
            (shape(s), b) for s in ["DDD", "GDD", "FDCA"] for b in (0, 1)
        }
        for (t, b), r in ref.items():
            assert r == [q[b] for q in rows[t]["rank_by_sign"]]
        a = signed(d / "ranks", rows)
        assert set(a) == {(t, b) for t in new for b in (0, 1)}
        bounds.append(a)
    assert bounds[0] == bounds[1]
    print("Matching signed lengths at 251 and 239", sum(map(len, bounds[0].values())))
    for t in new:
        r = rows[t]
        k = [list(x) for x in zip(bounds[0][t, 0], bounds[0][t, 1])]
        r["rank_by_sign"] = k
        r["ranks"] = list(map(sum, k))
        r["opposite"] = []
        r["H"] = []
        for y, n in enumerate(r["C"]):
            h = [n[i] - k[y - 1][i] - k[y][i] for i in (0, 1)]
            r["opposite"].append(h[1 - y % 2])
            r["H"].append(sum(h))
    return rows, new


def cartan(file, rows):
    tab = counts(file.with_name("table"), True)
    assert set(rows) <= set(tab)
    expected = {}
    for t in rows:
        for y, (h, z) in enumerate(tab[t]):
            assert z == 0
            if y and h:
                expected[t, y] = h
    for s, y in (("DDD", 9), ("EEE", 10)):
        assert tab[shape(s)][y] == [0, 0]
    c = Counter()
    for line in file.read_text().splitlines():
        r = json.loads(line)
        t = tuple(r["t"])
        if t not in rows:
            continue
        y = r["Y"]
        n = r["cartan"]
        assert expected.pop((t, y)) == r["C"]
        assert (t, y) not in c and 0 <= n <= min(r["C"], rows[t]["H"][y])
        if "basic" in r:
            assert t == (y,) and n == 1 and y in (2, 3)
        else:
            assert n == len(r["parents"])
            for u, b, m, k, h, cols in r["parents"]:
                u = tuple(u)
                assert k in (1, 2, 3) and b == h == 0 and sum(u) + k == sum(t)
                assert y == m + (k if k > 1 else 0)
                assert len(cols) == 1 and 0 <= cols[0] < c[u, m]
                assert len(u) <= len(t) and all(
                    x >= z >= a for x, z, a in zip(t, u + (0,) * len(t), t[1:] + (0,))
                )
        c[t, y] = n
    assert not expected
    return c


def saturate(rows, new, c):
    # The two old stable seeds have no Cartan cochain, and the lower
    # Cartan maps are injective. Their vertical strips stay in the kernel.
    for s, y in [("DDD", 9), ("EEE", 10)]:
        u = shape(s)
        assert rows[u]["stable"][y] == rows[u]["H"][y] == 1 and (u, y) not in c
        for i, m in enumerate(u):
            if i + 1 < len(u) and m == u[i + 1]:
                continue
            v = u[:i] + (m - 1,) + u[i + 1 :]
            assert rows[v]["H"][y] == c[v, y]
    for t in sorted(new):
        r = rows[t]
        d = sum(t)
        r["stable"] = []
        r["products"] = []
        r["proper_by_sign"] = []
        for y, h in enumerate(r["H"]):
            wrong = r["opposite"][y]
            assert wrong == int(code(t) == "GDDA" and y in (10, 11))
            # Ordinary parity is saturated by these disjoint lower bounds.
            kernel = int(y == 9 and vertical(shape("DDD"), t)) + int(
                y == 10 and vertical(shape("EEE"), t)
            )
            seven = int(y == 7 and vertical(shape("BBBBB"), t))
            stable = c[t, y] + kernel
            assert stable + seven == h - wrong, (t, y, h, stable, seven, wrong)
            # There is no proper product at length seven modulo the stable
            # image, nor at either first opposite-sign length.
            proper = stable - int(y in (2, 3) and t == (y,) + (1,) * (d - y))
            assert 0 <= proper <= stable
            r["stable"].append(stable)
            r["products"].append(proper)
            p = [0, 0]
            p[y % 2] = proper
            r["proper_by_sign"].append(p)
        for i in (0, 1):
            e = sum((-1) ** y * n[i] for y, n in enumerate(r["C"]))
            lower = sum(
                h - r["opposite"][y] for y, h in enumerate(r["H"]) if y % 2 == i
            )
            assert lower - (-1) ** i * e == int(code(t) == "GDDA")
    return rows


def targets(rows, new, c):
    n = 0
    for t in sorted(new):
        r = rows[t]
        for y, h in enumerate(r["H"]):
            if h == r["stable"][y]:
                continue
            assert h - r["stable"][y] == 1
            b = (y + r["opposite"][y]) % 2
            print("outside stable", code(t), y, (-1) ** b, h)
            n += 1
            for m in range(1, t[2] - 1):
                u = tuple(i - m for i in t[:3]) + (2,) * m + t[3:]
                length = y + 1 - m
                assert level(t) == level(u)
                z = rows[u]
                k = (
                    z["C"][length][b]
                    - z["rank_by_sign"][length - 1][b]
                    - z["rank_by_sign"][length][b]
                )
                assert not k or (
                    k == c[u, length] == z["H"][length] and b == length % 2
                )
                print(
                    " order",
                    m,
                    code(u),
                    length,
                    k,
                    "Cartan",
                    c[u, length] if b == length % 2 else 0,
                )
    assert n == 4


def audit(cap):
    import csv
    from collections import defaultdict

    stem = "su3-" + str(cap)
    rows = json.loads(gzip.decompress((DATA / (stem + ".json.gz")).read_bytes()))
    summary = json.loads((DATA / (stem + "-summary.json")).read_text())
    expected = defaultdict(lambda: [0, 0, 0, 0])
    for r in rows:
        t = tuple(r["t"])
        mult = decompose(t, cap)
        assert mult
        for y, n in enumerate(r["C"]):
            for i in (0, 1):
                if not n[i]:
                    continue
                h = n[i] - r["rank_by_sign"][y - 1][i] - r["rank_by_sign"][y][i]
                s = r["stable"][y] if y % 2 == i else 0
                p = r["proper_by_sign"][y][i]
                assert h >= max(s, p)
                for q, m in mult.items():
                    w = expected[q, y, (-1) ** i]
                    for j, x in enumerate((n[i], h, s, p)):
                        w[j] += m * x
    raw = gzip.decompress((DATA / (stem + ".csv.gz")).read_bytes())
    lines = csv.reader(raw.decode().splitlines())
    head = next(lines)
    levels = defaultdict(Counter)
    last = {}
    old = [0, 0, 0, 0]
    keys = set()
    for row in lines:
        a = list(map(int, row))
        (
            j,
            u,
            v,
            x,
            y,
            z,
            length,
            e,
            n,
            rin,
            rout,
            h,
            s,
            p,
            dt,
            ds,
            dp,
            ex,
            un,
            quot,
            us,
            inf,
            rel,
        ) = a
        q = u, v, x, y, z
        key = q, length, e
        assert key not in keys and e in (-1, 1) and j == 2 * sum(q) + u + v <= cap
        assert min(a[:7] + a[8:]) >= 0 and length <= sum(q)
        keys.add(key)
        assert n == inf - rel == finite(length, tuple(sorted(q[:2]) + sorted(q[2:])), e)
        assert h == n - rin - rout and last.get((q, e), 0) == rin
        last[q, e] = rout
        assert [n, h, s, p] == expected.get(key, old)
        der = []
        for i in (1, 2, 3):
            b = 0
            for r, k, sign in [(1, 0, 1), (0, 1, 1), (1, 1, -1)]:
                t = (u - r, v - k, x, y, z)
                if any(t):
                    b += sign * expected.get((t, length, e), old)[i]
            der.append(b)
        assert [dt, ds, dp] == der
        assert [ex, un, quot, us] == [h - s, h - p, h - p - dt + dp, h - s - dt + ds]
        levels[j].update(dict(zip(head[8:], a[8:], strict=True)))
        levels[j].update(
            blocks=1, nonzero_blocks=int(h > 0), nonzero_cochain_blocks=int(n > 0)
        )
    assert not any(last.values())
    count = 0
    for u in range(cap // 3 + 1):
        for v in range(cap // 3 + 1 - u):
            m = (cap - 3 * (u + v)) // 2
            for x in range(m + 1):
                for y in range(m - x + 1):
                    for z in range(m - x - y + 1):
                        q = u, v, x, y, z
                        j = 2 * sum(q) + u + v
                        a = 0
                        for length in range(sum(q) + 1):
                            for e in (-1, 1):
                                assert (q, length, e) in keys
                                a += expected.get((q, length, e), old)[1]
                                count += 1
                        levels[j].update(charges=1, nonzero_charges=int(a > 0))
    assert count == len(keys)
    for j, r in enumerate(summary["levels"]):
        assert levels[j] == Counter(r)
    assert sum(levels.values(), Counter()) == Counter(summary["totals"])
    print(
        "Power-sum expansion and Weyl audit",
        count,
        "native rows",
        hashlib.sha256(raw).hexdigest(),
        flush=True,
    )


def run(work, cap, write):
    rows, new = compare(work, cap)
    c = cartan(work / "cart" / "routes", rows)
    saturate(rows, new, c)
    targets(rows, new, c)
    data = [rows[t] for t in sorted(rows, key=lambda t: (sum(t), t))]
    unitary.write("SU3", cap, data, write)
    audit(cap)


if __name__ == "__main__":
    run(Path(sys.argv[1]), int(sys.argv[2]), "--write" in sys.argv)
