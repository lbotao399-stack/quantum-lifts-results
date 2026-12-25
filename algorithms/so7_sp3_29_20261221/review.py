"""Reconstruct both state tables, products and quotient by interlacing."""

from collections import Counter
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
review = runpy.run_path(str(HERE.parent / "so9_sp4_marked_20261221/review.py"))
rows = review["rows"]


def weights(t, y):
    return Counter({q: n for q, n in review["character"](t, y).items() if q[0] <= 29})


def add(m, q, r=1):
    if r:
        m.update({w: n * r for w, n in q.items()})


def check():
    outside = Counter()
    for s, t, n in [
        ("DCCB", "CBBBB", 126),
        ("ECCB", "DBBBB", 42),
        ("DDCB", "CCBBB", 21),
        ("DCCBA", "CBBBBA", 6),
        ("ECCAA", "ECCAA", 126),
    ]:
        z = weights(s, 10)
        assert z == weights(t, 10 if t == s else 9) and z.total() == n
        outside.update(z)
        print(s, t, len(z), n)
    assert outside.total() == 321 and len(outside) == 137
    gains = {"SO7": Counter(), "Sp3": Counter()}
    for v in rows(DATA / "orders.csv"):
        t, y = v["input"], int(v["Y"])
        if int(v["order"]) == 1:
            z = weights(t, y)
            assert z == weights(v["target"], y - 1)
            if y == 12 and t != "GCCA":
                gains["SO7"].update(z)
            if y == 12 or t in "FCC GCC FDC FCCA GDC GCCA FDCA FDD".split():
                gains["Sp3"].update(z)
    assert [g.total() for g in gains.values()] == [345, 2975]

    so, sp = [json.load(gzip.open(DATA / (s + ".json.gz"))) for s in ("so7", "sp3")]
    total, first, last, inputs = Counter(), Counter(), Counter(), Counter()
    for a, b in zip(so, sp, strict=True):
        assert a["t"] == b["t"] and a["stable"] == b["stable"]
        s = "".join(chr(64 + i) for i in a["t"])
        for y, (r, l, n) in enumerate(zip(a["H"], b["H"], a["stable"], strict=True)):
            if r + l + n:
                z = weights(s, y)
                add(total, z, r)
                add(last, z, l)
                add(inputs, z, n)
    # The entire difference must consist of adjacent pairs. Decreasing
    # twice-left-spin order uniquely fixes each outgoing rank by subtraction.
    incoming = Counter()
    allkeys = set(total) | set(last)
    for q in sorted(allkeys, key=lambda w: -w[5]):
        j, e, *f, l, r = q
        n = total[q] - last[q] - incoming[q]
        assert n >= 0
        if n:
            first[q] = n
            incoming[j, e + 1, *(i + 1 for i in f), l - 1, r] += n
    assert set(incoming) <= allkeys
    seen = set()
    for a, b in zip(
        rows(DATA / "physical.csv.gz"), rows(DATA / "marked.csv.gz"), strict=True
    ):
        q = tuple(map(int, list(a.values())[:7]))
        assert q == tuple(map(int, list(b.values())[:7])) and q not in seen
        seen.add(q)
        assert total[q] == int(a["SO7_classical"])
        assert first[q] == int(a["SO7_d1_out"]) and incoming[q] == int(a["SO7_d1_in"])
        assert last[q] == int(a["Sp3_classical"]) == int(b["survivors"])
        assert inputs[q] == int(b["inputs"])
        assert outside[q] == int(b["outside"])
        m = last[q] - outside[q]
        assert m == int(b["Laurent_image"]) == inputs[q] - int(b["Laurent_kernel"])
        for t, g in gains.items():
            assert g[q] == int(b[t + "_simple"]) == m - int(b[t + "_leading"])
            assert g[q] + outside[q] == int(a[t + "_outside_stable_after"])
    assert (
        len(seen) == 44348
        and allkeys | set(inputs) | set(outside) | set(first) | set(incoming) <= seen
    )
    print(
        "positions",
        len(seen),
        "classical",
        total.total(),
        last.total(),
        "first",
        first.total(),
        incoming.total(),
    )
    print(
        "inputs",
        inputs.total(),
        "simple",
        *[v.total() for v in gains.values()],
        "outside",
        outside.total(),
        "support",
        len(outside),
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    check()
