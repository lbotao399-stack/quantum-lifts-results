"""First images on translated quadratic products of the rank-three determinant."""

from collections import Counter
from pathlib import Path
import sys

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "so9_sp4_window_20261221")
)
import products as P


def fresh(t):
    a = P.shp("BBBB")
    out = []
    for p in P.paths(a, t):
        v = {(a, p, 0): P.Q(1)}
        y = P.inc(v.copy(), P.swap(v, 0))
        if not y:
            continue
        z = P.inc(P.inc(y.copy(), P.swap(y, 1)), P.swap(P.swap(y, 1), 0))
        w = P.inc(y.copy(), z, P.Q(-1, 3))
        w.update({(s, p, 1): -k for (s, p, i), k in w.items()})
        out.append(w)
    return P.comp(out)


def compute(tabs, dual):
    P.dual = dual
    try:
        z = Counter()
        a = P.shp("CCC")
        for t in tabs:
            if len(t) >= 3 and all(
                x - y in (0, 1) for x, y in zip(t, a + (0,) * (len(t) - 3))
            ):
                z[t, 8] = 1
        X = {P.shp(s): fresh(P.shp(s)) for s in ("DBBBA", "CBBBAA")}
        assert all(len(v) == 1 for v in X.values())
        for j in range(3):
            for t, cols in X.items():
                assert t in tabs and sum(t) == 11 + j
                for v in cols:
                    assert P.swap(v, 0) == v
                    for h in range(sum(t) - 9):
                        part = P.prefix(v, h)
                        if part:
                            for i in range(2, sum(t) - 9):
                                if i != h + 1:
                                    assert not P.inc(part.copy(), P.swap(part, i))
                z[t, 10] += len(cols)
            if j < 2:
                X = {t: x for t, x in P.step(X).items() if P.J(t) <= 29}
        return +z
    finally:
        P.dual = False


def bounds(tabs):
    z = compute(tabs, False)
    assert z == compute(tabs, True)
    return z
