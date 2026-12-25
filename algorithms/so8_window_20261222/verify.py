"""SO8 ranks, intersections and perturbative fates, including every reflection sign."""

from collections import Counter
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "adjoint_paths_20261222"))
from hooks import bound, code, vert
from ledger import load, expand
from engine import digest
from marked import marked


def shape(s):
    return tuple(ord(i) - 64 for i in s)


def main(write=False):
    digest(Path(__file__))
    digest(here / "marked.py")
    signs = (1, -1)
    a = load(here / "data", 24, signs)
    marked(a)
    t = load(here / "data", 24, (1,), "trace")
    assert len(a) == 3712 and len(t) == 1856
    assert all(not v[1] for (s, b, y), v in a.items() if y % 2)
    expected = {("CC", -1, 6), ("CCC", 1, 8), ("CCC", -1, 8), ("CCCB", 1, 10)}
    independent = {(shape(s), b, y) for s, b, y in expected}
    losses = Counter()
    relations = {shape(s) for s in ("HB", "FD", "FBB", "DDB", "DBBB")}
    table = {}
    for (s, b, y), (n, h, r, u, g) in a.items():
        if b == 1:
            m, H, k, v, _ = t[s, b, y]
            assert (m, H, k) == (n, h, r)
            free = bound(s, y, "trace")
            assert v <= min(free, u)
            if v < min(h, free):
                assert y == 10 and free == v + 1
                assert any(vert(x, s) for x in relations)
                losses[code(s)] += 1
        else:
            v = 0
        if not s:
            table[s, b, y] = n, r, h, v, u, 0, 0, 0, 0
            continue
        unmatched = sum(vert(q, s) for q, i, j in independent if (i, j) == (b, y))
        assert h - g == unmatched, (s, b, y, h, g, unmatched)
        if (s, b, y) in independent:
            print("lowest", code(s), b, y, n, h, u, g)
        basic = y in ((2, 4, 6) if b == 1 else (4,)) and s == (y,) + (1,) * (sum(s) - y)
        p = g - int(basic)
        e = v - int(basic and b == 1)
        assert min(p, e) >= 0
        o = int((code(s), b, y) == ("CCCB", 1, 10))
        i = int((code(s), b, y) == ("BBBBB", 1, 10))
        assert not (o + i) or h == 1
        table[s, b, y] = n, r, h, v, u, p, e, o, i
    assert set(losses) == set("HBA FDA FCB IBA HCA GDA GCB FEA FCC EEB EDC".split())
    for s in sorted(relations):
        assert bound(s, 10, "trace") == t[s, 1, 10][1] + 1 == t[s, 1, 10][3] + 1
    print("Scalar relations propagate to", sorted(losses))
    assert [a[shape("CCC"), b, 6][1] for b in signs] == [2, 0]
    assert [a[shape("CCC"), b, 8][1] for b in signs] == [1, 1]
    assert [a[shape("CCCB"), b, 10][1] for b in signs] == [1, 0]
    assert [a[shape("BBBBB"), b, 10][1] for b in signs] == [1, 0]
    return expand(here / "data", "D4", 24, signs, table, write)


if __name__ == "__main__":
    main(sys.argv[1:] == ["--record"])
