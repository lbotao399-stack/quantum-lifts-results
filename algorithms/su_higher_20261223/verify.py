"""Signed Euler screen and complete finite-colour test at SU(3), j = 38."""

import argparse
import gzip
import json
import sys
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
WINDOW = HERE.parent / "su3_window_20261221"
sys.path[:0] = [str(WINDOW), str(HERE.parent / "su_windows_20261220")]
import characters as c
from level36 import run as r
from replay import BASE, PY, call

if not __debug__:
    raise RuntimeError("assertions required")

shapes = ["KDD", "JCCB", "IBBBB"]


def serial(t):
    return "".join(chr(64 + i) for i in t)


def shift(t, k):
    return tuple(x - k for x in t[:3]) + (2,) * k + t[3:]


def screen():
    test = {}
    for n, low, high, count in [(4, 31, 36, 42), (5, 27, 36, 52), (3, 36, 39, 44)]:
        c.LIMIT[n] = high
        rows = []
        for t in c.diagrams(n):
            j = 2 * sum(t) + sum(t[3:])
            if len(t) < 3 or t[2] < 4 or j <= low:
                continue
            entries = []
            for k in range(3):
                u = shift(t, k)
                a = c.cochains(n, u)
                e = [
                    sum((-1) ** (i + b) * v[b] for i, v in enumerate(a)) for b in (0, 1)
                ]
                assert min(e) >= 0
                entries.append((a, e))
                if n == 3 and t == (11, 4, 4):
                    test[serial(u)] = a
                    assert e == [[30, 29], [398, 389], [285, 278]][k]
            rows.append(dict(t=t, j=j, v=entries))
        assert len(rows) == count
        buf = "".join(json.dumps(row) + "\n" for row in rows).encode()
        print("screen", n, low + 1, high, count, sha256(buf).hexdigest(), flush=True)
        c.trace.cache_clear()
    assert list(test) == shapes
    return test


def parent():
    data = WINDOW / "level36/data/su3-36.json.gz"
    a = {serial(u["t"]): u for u in json.load(gzip.open(data))}
    assert [a[t]["opposite"][13] for t in ("IDD", "JDC", "JDD")] == [0, 0, 1]
    assert a["JDD"]["proper_by_sign"][13][0] == 1
    assert a["JDD"]["H"][13] == a["JDD"]["stable"][13] + 1
    print(
        "JDD + 13 lowering 0 0, class 1, proper 1, lowering after translation", 18 - 10
    )
    print("parent", sha256(data.read_bytes()).hexdigest())


def matrices(work):
    with redirect_stdout(sys.stderr):
        r.build(work)
        cart = work / "ct"
        cart.mkdir()
        call(cart, [*PY, BASE / "cartan.py", "table", *shapes])
        call(cart, [work / "cartan", "table"], "log")
        for p in (251, 239):
            d = work / str(p)
            d.mkdir()
            table = d / "table"
            call(d, [*PY, BASE / "tables.py", "SU3", 38, p, 1, table])
            r.previous.signed(work, d, table, shapes)


def check(work, test):
    cart = {}
    for line in (work / "ct/log").read_text().splitlines():
        a = line.split()
        if a and a[0] in shapes:
            for pair in a[1:]:
                y, rank = pair.split(":")
                cart[a[0], int(y)] = int(rank.split("/")[0])
    assert [
        cart[s, y] for s, y in [("KDD", 12), ("KDD", 14), ("JCCB", 12), ("IBBBB", 12)]
    ] == [19, 12, 300, 158]
    out = {}
    for p in (251, 239):
        rows = {}
        for line in (work / str(p) / "ranks").read_text().splitlines():
            a = line.split(" elapsed")[0].split()
            assert a[0] == "row"
            t, b = a[1], int(a[2])
            assert t in test and b in (0, 1) and (t, b) not in rows
            m = list(map(int, a[3:]))
            assert min(m) >= 0 and len(m) == 2 * len(test[t])
            for y, v in enumerate(test[t]):
                assert v[b] == (m[2 * y - 2] if y else 0) + m[2 * y] + m[2 * y + 1]
                assert m[2 * y + 1] >= (cart.get((t, y), 0) if y % 2 == b else 0)
            rows[t, b] = m
        assert len(rows) == 6
        print(
            "minor profiles",
            p,
            sha256(json.dumps(sorted(rows.items())).encode()).hexdigest(),
        )
        out[p] = rows
    assert out[251] == out[239]
    for t in shapes:
        m = out[251][t, 0]
        for y in range(1, len(test[t])):
            upper = m[2 * y + 1]
            marked = cart.get((t, y), 0) if y % 2 == 0 else 0
            extra = int((t, y) == ("KDD", 13))
            assert upper == marked + extra
            if upper or y in (11, 12, 13, 14):
                print(t, "+", y, test[t][y][0], m[2 * y - 2], m[2 * y], upper, marked)
    assert sum((-1) ** y * v[0] for y, v in enumerate(test["KDD"])) == 30
    assert cart["KDD", 12] + cart["KDD", 14] - 30 == 1
    print("Euler check 19+12-30=1")
    print(
        "positive-sign multiplicities after d1, source 1 target 158, induced rank 0 (see proof)"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--matrices",
        action="store_true",
        help="rebuild the finite-colour and diagonal ranks",
    )
    args = parser.parse_args()
    test = screen()
    parent()
    if args.matrices:
        with TemporaryDirectory() as tmp:
            work = Path(tmp).resolve()
            matrices(work)
            check(work, test)


if __name__ == "__main__":
    main()
