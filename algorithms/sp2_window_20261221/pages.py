"""Length induction, the unique first pair, and marked product ranks at rank two."""

from collections import Counter, defaultdict
from functools import cache
from itertools import zip_longest
from pathlib import Path
from hashlib import sha256
import csv, gzip, io, json, sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path[:0] = [
    str(HERE.parent / s) for s in ("so7_sp3_29_20261221", "so11_window_20261220")
]
from compare import charges, code, shape, shifted, moved, strip
import spectrum


@cache
def free(t, y):
    n = sum(
        spectrum.c.character(t, q) * m
        for q, m in spectrum.stable(y, sum(t) - y).items()
    )
    assert n >= 0 and int(n) == n
    return int(n)


def data():
    return {tuple(v["t"]): v for v in json.load(gzip.open(DATA / "sp2-31.json.gz"))}


@cache
def contents(t):
    return {
        q[3:] + q[:3]: v
        for q, v in strip.weights(t).items()
        if 2 * sum(t) + sum(q[3:]) <= 31
    }


def vertical(s, t):
    return all(j - i in (0, 1) for i, j in zip_longest(s, t, fillvalue=0))


def rank_proof(d):
    assert len(d) == 466
    h = Counter()
    low = {7: ("CBBB",), 8: ("CBBBB", "CCCAA")}
    for t, v in d.items():
        assert contents(t)
        for y, n in enumerate(v["H"]):
            b = v["stable"][y]
            p = v["products"][y]
            assert 0 <= b <= n and 0 <= p <= n
            assert n == v["C"][y] - v["ranks"][y - 1] - v["ranks"][y]
            if y in low:
                assert n - b == sum(vertical(shape(s), t) for s in low[y])
                if code(t) in low[y]:
                    assert (y == 7 or not v["H"][y - 1]) and not v["H"][y + 1]
            elif y == 9:
                assert n == p
            elif y == 10 and code(t) in ("EEE", "ECCBA"):
                assert n - b == 1
                if code(t) == "EEE":
                    assert n == 4 and p == 3 and not v["H"][9] and not v["H"][11]
                else:
                    assert n == p == 53
                    assert v["routes"]["1,10"]["parents"][-1] == [
                        [3, 3, 3, 2, 1],
                        0,
                        8,
                        2,
                        0,
                        [8],
                    ]
            else:
                assert n == b
            assert y % 2 == 0 or b == 0
            if y != 9 and (code(t), y) != ("ECCBA", 10):
                assert p == b - int(
                    not t or y in (2, 4) and t == (y,) + (1,) * (sum(t) - y)
                )
            if not n or not y:
                continue
            r = v["routes"]["1," + str(y)]
            count = r.get("basic", 0)
            if count:
                assert count == b == n and t == (y,) and y in (2, 4)
            for a, e, m, g, k, J in r.get("parents", []):
                a = tuple(a)
                parent = d[a]
                assert not e and g in (1, 2, 4) and 0 <= k < 1 + (g == 4)
                assert len(a) <= len(t) and sum(t) == sum(a) + g
                assert all(
                    x >= z >= w for x, z, w in zip(t, a + (0,) * len(t), t[1:] + (0,))
                )
                assert m == y - (g if g > 1 else 0)
                for i in J:
                    assert 0 <= i < parent["H"][m]
                    assert (i < parent["stable"][m]) == (count < b)
                    if count >= b:
                        assert y in (9, 10)
                        assert (g, m) in ((2, 7), (1, 9), (2, 8))
                        if g == 1:
                            assert parent["products"][m] == parent["H"][m]
                    count += 1
            assert count == (p if y == 9 or (code(t), y) == ("ECCBA", 10) else b)
            h[t, y] = n
    for s, y in (("CBBB", 7), ("CBBBB", 8), ("CCCAA", 8), ("EEE", 10)):
        t = shape(s)
        arr = []
        for r in range(1, t[2] - 1):
            u = shifted(t, r)
            assert u in d
            if h[u, y + 1 - r]:
                arr.append((r, code(u), y + 1 - r, h[u, y + 1 - r]))
        assert arr == (
            []
            if s != "EEE"
            else [(1, "DDDB", 10, 5), (2, "CCCBB", 9, 2), (3, "BBBBBB", 8, 1)]
        )
        print("allowed state destinations", s, y, arr)
    assert sum(v["H"][7] for v in d.values() if len(v["H"]) > 7) > 0


def orders(d):
    R = Counter({((), 0): 1})
    for line in (DATA / "cartan.txt").read_text().splitlines():
        t, y, n, k = line.split()
        a = shape(t), int(y)
        assert a[0] in d and a not in R and 0 <= int(k) <= int(n)
        R[a] = int(k)
    H, S, T, B, U, G = [Counter() for _ in range(6)]
    for t, v in d.items():
        for i, h in enumerate(v["H"]):
            src = int((code(t), i) == ("EEE", 10))
            dst = int((code(t), i) == ("DDDB", 10))
            H[t, i] = h
            S[t, i] = v["stable"][i]
            T[t, i] = h - src - dst
            B[t, i] = S[t, i] - dst
            U[t, i] = free(t, i)
            assert T[t, i] >= B[t, i] >= R[t, i]
            assert U[t, i] >= B[t, i]
    steps = []
    for (t, y), n in U.items():
        if n <= R[t, y] or len(t) < 3:
            continue
        for r in range(1, t[2] - 1):
            u = shifted(t, r)
            a = T[u, y - r]
            if not a:
                continue
            steps.append(
                (code(t), y, n, R[t, y], B[t, y], r, code(u), y - r, a, B[u, y - r])
            )
            if r == 1:
                assert (y, y - r) in ((8, 7), (10, 9))
                G[t, y] = a
                assert n >= B[t, y] + a
                assert {moved(w): m for w, m in contents(t).items()} == contents(u)
                assert all(
                    charges(moved(w), y - 1) == charges(w, y) for w in contents(t)
                )
    dst = Counter({(shifted(t), y - 1): v for (t, y), v in G.items()})
    assert dst == Counter({k: n for k, n in T.items() if k[1] % 2 and n})
    assert all((code(t), y) in {(a, i) for a, i, *_ in steps} for t, y in B - R)
    outside = T - B - dst
    assert all(y == 8 or (code(t), y) == ("ECCBA", 10) for t, y in outside)
    return H, S, T, B, U, R, G, outside, sorted(steps)


def output(name, header, rows, write):
    a = io.StringIO()
    w = csv.writer(a, lineterminator="\n")
    w.writerow(header.split())
    w.writerows(rows)
    val = a.getvalue().encode()
    f = DATA / name
    z = name.endswith(".gz")
    if write:
        f.write_bytes(gzip.compress(val, mtime=0) if z else val)
    assert val == (gzip.decompress(f.read_bytes()) if z else f.read_bytes())
    print(name, len(val), sha256(val).hexdigest())


def expand(A):
    z = Counter()
    for (t, i), n in A.items():
        if n:
            for q, m in contents(t).items():
                z[charges(q, i)] += m * n
    return z


def main(write):
    d = data()
    rank_proof(d)
    H, S, T, B, U, R, G, outside, steps = orders(d)
    print(
        "potential shifts", len(steps), "on", len(set(v[:2] for v in steps)), "inputs"
    )
    output(
        "orders.csv",
        "source length free diagonal leading order target target_length target_H target_leading",
        steps,
        write,
    )
    h, s, t, b, u, r, g, x = map(expand, (H, S, T, B, U, R, G, outside))
    assert t == b + g + x
    take = expand({(shape("EEE"), 10): 1})
    give = expand({(shape("DDDB"), 10): 1})
    assert take.total() == give.total() == 7
    assert {
        (j, e + 1, i + 1, k + 1, l + 1, a - 1, m): n
        for (j, e, i, k, l, a, m), n in take.items()
    } == give
    assert t + take + give == h and s == b + give
    rows = []
    totals = defaultdict(Counter)
    names = "classical stable d1_out d1_in survivors inputs diagonal reduced simple Laurent_image Laurent_kernel outside"
    for q in sorted(set(h) | set(u)):
        v = [
            h[q],
            s[q],
            take[q],
            give[q],
            t[q],
            u[q],
            r[q],
            b[q],
            g[q],
            t[q] - x[q],
            u[q] - b[q] - g[q],
            x[q],
        ]
        assert min(v) >= 0
        rows.append([*q, *v])
        totals[q[0]].update(dict(zip(names.split(), v, strict=True)))
    output("physical.csv.gz", "j 2E 2R1 2R2 2R3 2JL 2JR " + names, rows, write)
    output(
        "levels.csv",
        "j " + names,
        ([j] + [m[k] for k in names.split()] for j, m in sorted(totals.items())),
        write,
    )
    for j in (26, 29, 30, 31):
        v = sum((a for k, a in totals.items() if k <= j), Counter())
        print("through", j, dict(v))
    assert v["survivors"] == 16103626 and v["outside"] == 2769
    assert v["simple"] == 20139 and v["Laurent_image"] == 16100857
    assert v["inputs"] == 44566382
    print("multiplicity outside", [(code(t), y, n) for (t, y), n in outside.items()])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    main(bool(sys.argv[1:]))
