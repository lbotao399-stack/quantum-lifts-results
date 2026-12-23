"""Full flavour-first weight, endpoint character and deletion tests."""

from collections import defaultdict
from functools import cache
from itertools import product
from pathlib import Path
import json
import gzip
import sys

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
sys.path[:0] = [
    str(ALG / "sp_product_family_20261221"),
    str(ALG / "so9_window_20261221"),
]
import skew  # noqa: E402
from audit import weights  # noqa: E402

START = {"B": 5, "C": 4}
BASE = {
    "B": ALG / "so11_window_20261220/data/so11.json.gz",
    "C": ALG / "sp4_33_20261221/data/sp4.json.gz",
}


def code(t):
    return "".join(chr(64 + i) for i in t)


def physical(r, s):
    return (2 * r - 1 - s, 4 - s, 3 - s, s, s)


@cache
def multiplicity(t, w):
    if not w:
        return int(not t)
    lower = tuple(x - 1 for x in t) if len(w) > 3 else t[1:] + (0,)
    return sum(
        multiplicity(tuple(i for i in u if i), w[:-1])
        for u in product(*(range(x, y + 1) for x, y in zip(lower, t)))
        if sum(u) == sum(t) - w[-1] and all(i >= j for i, j in zip(u, u[1:]))
    )


@cache
def census(r, s):
    out = {}
    w = physical(r, s)
    for i in range(8):
        for v in skew.parts(i):
            t = (sum(w) - i,) + v
            if v and t[0] < v[0] or len(v) > 2 and v[2] > 2:
                continue
            m = multiplicity(t, w)
            if r == 6:
                assert m == weights(t).get(w, 0)
            if m:
                out[t] = m
    return out


# Same averaging as in skew.trace, now including seven transverse letters.
@cache
def trace(g, r, c, cyc):
    assert sum(cyc) <= 7
    v = sum(
        x * n * skew.skew(t, u, k)
        for k, x in skew.expand(g, cyc).items()
        for (t, u), n in skew.loss(g, r, c, sum(cyc)).items()
    )
    assert v % 2 ** len(cyc) == 0
    return v // 2 ** len(cyc)


skew.trace = trace


def dimension(g, r, c, t):
    v = skew.dimension(g, r, c, t, False)
    assert v >= 0
    return v


@cache
def base(g):
    return {tuple(a["t"]): a for a in json.load(gzip.open(BASE[g]))}


@cache
def dims(g, r, s, t):
    return tuple(dimension(g, r, c, t) for c in range(2, 7 - s))


def previous(t):
    return (t[0] - 2,) + t[1:]


def changes():
    out = defaultdict(list)
    for g, start in START.items():
        for r in range(start, 9):
            for s in range(4):
                for t in census(r, s):
                    d = dims(g, r, s, t)
                    if r == start:
                        assert d == tuple(base(g)[t]["relations"][2 * r + 2 :])
                        continue
                    u = previous(t)
                    if u not in census(r - 1, s):
                        assert (g, r, s, t) == ("C", 5, 1, (8, 7))
                    elif dims(g, r - 1, s, u) == d:
                        continue
                    out[g, r, s].append(t)
    return out


def tail():
    n = 0
    for g in "BC":
        for r in range(8, 37):
            for c, b in product(range(2, 7), range(8)):
                assert skew.loss(g, r, c, b) == skew.loss(g, r + 1, c, b)
                n += 1
    print("skew multiplicity tables through rank 37", n)
    m = []
    for s in range(4):
        q = census(6, s)
        assert q == {previous(t): k for t, k in census(7, s).items()}
        m.append((len(q), sum(q.values())))
    print("rank six diagrams and weight copies", m)
    assert m == [(20, 40), (37, 228), (39, 210), (21, 46)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    tail()
    for key, seq in sorted(changes().items()):
        print(*key, len(seq), *map(code, seq))
