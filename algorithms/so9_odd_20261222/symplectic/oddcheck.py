"""Independent rank bounds for the three diagrams at the odd target."""

from dimensions import code, read, hooks, terminal
from prepare import ROOT
from collections import Counter
import json, gzip


def differential(dims, h):
    r = 0
    out = []
    for n, z in zip(dims, h, strict=True):
        r = n - r - z
        assert r >= 0
        out.append(r)
    assert r == 0
    return out


def verify(p, D, a, b, seq, checks, process):
    one = hooks(a)
    H = one.copy()
    H.update(hooks({(t, i + 2): n for (t, i), n in b.items()}))
    ideal = Counter()
    for (t, i, q), h in H.items():
        ideal[t, sum(t) - i - q] += h
    assert sorted((code(t), y, h) for (t, y), h in ideal.items() if y % 2 and h) == [
        (s, 13, 1) for s in ("GCCAA", "GDCAA", "HCCAA")
    ]
    for t, row in D.items():
        assert row["stable"][-1] - ideal[t, sum(t)] == terminal(t)
    for x in process(
        ["./project", "scalar.tab", "part1", *map(code, seq)]
    ).splitlines():
        tag, s, i, h, k, u, r, n = x.split()
        assert tag == "op"
        t = read(s)
        i, h, k, u, r, n = map(int, (i, h, k, u, r, n))
        assert h >= a[t, i] >= k and u >= one[t, i - 1, 1] >= r
        checks[t]["operation"][i] = [a[t, i], k, r, n]
    expected = {
        "EDBBB": (1, 7, 5, 9, 17),
        "FECB": (2, 34, 33, 67, 309),
        "GFD": (1, 47, 47, 55, 136),
    }
    for s, (i, *op) in expected.items():
        t = read(s)
        d = sum(t)
        y = d - i
        assert checks[t]["operation"][i] == op and H[t, i - 1, 1] == op[2]
        h = [ideal[t, l] for l in range(d + 1)]
        rank = differential(D[t]["relations"], h)
        print(p, s, "stable", D[t]["stable"], "ideal", h, "outgoing", rank)
        print(p, s, "degree of operation", i, "open, attained, hook, columns", op)
        if s == "FECB":
            assert (rank[14], h[14], D[t]["stable"][14], H[t, 0, 2], b[t, 0]) == (
                37560,
                134,
                322,
                31,
                2,
            )
        elif s == "EDBBB":
            assert (rank[13], h[14], D[t]["stable"][14]) == (6248, 16, 14)
        else:
            assert h[15:] == [0, 102, 0] and D[t]["stable"][16] == 144
        assert h[y] == op[0] + op[2] + (33 if s == "FECB" else 0)
    old = {code(t["t"]): t for t in json.load(gzip.open(ROOT / "data/sp4.json.gz"))}
    assert old["FEBB"]["H"][13] == old["EBBBB"]["H"][11] == 1
    t = read("EDBBB")
    parents = []
    for s, row in old.items():
        r = read(s)
        if (
            sum(r) + 2 == sum(t)
            and row["H"][11]
            and len(t) - 1 <= len(r) <= len(t)
            and all(x >= y for x, y in zip(t, r))
            and all(x >= y for x, y in zip(r, t[1:]))
        ):
            parents.append(s)
    assert parents == ["EBBBB"]
    # Every input to the second operation lifts. Its hook projection
    # has full row rank and the residual open rank is independently exact.
    m = 0
    selection = process(["./select", "FECB"])
    for line in selection.splitlines():
        tag, s, *v = line.split()
        if tag == "circle":
            w, z, h = v
            assert s == "FECB" and w != "EDCB"
            t = read(z)
            assert int(h) == checks[t]["one"][1][-1]
            m += a[t, 1]
        elif tag == "op":
            i, h, k, _, c, n = map(int, v)
            t = read(s)
            assert i == 1 and checks[t]["operation"][i] == [a[t, i], k, c, n]
            assert H[t, 0, 1] == c
            assert k + c == old[s]["stable"][14] - old[s]["stable_image"][14]
        else:
            assert tag == "select" and s == "FECB"
            data = list(map(int, v))
            assert data == [275, 79, 79, 34, 33, 163, 24]
            print(p, line)
    assert m == data[2]
    transfer = process(["./transfer", "FECB"]).strip()
    print(p, transfer)
    assert transfer == "transfer FECB 163 0 2 0 5 785"
    # Only the common 79-row kernel is lifted here. The last two ranks
    # contribute to a single minor of the total restriction.
    assert 31 + 67 + data[4] + int(transfer.split()[4]) == 322 - 189
    test = process(["./quadratic", "EDBBB"]).strip().splitlines()[-1]
    print(p, test)
    assert test == "quadratic EDBBB 7 7 5 1"
    return checks, H, selection, transfer, test
