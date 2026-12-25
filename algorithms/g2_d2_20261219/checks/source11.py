"""The separate length-eleven source at the same charge."""

import hashlib
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from verify import build


def run():
    from blocks import S, pack, parse, total
    from field import Kernel, mul8, rr, zeros
    from linear import comp
    from young import layout

    def blocks(y):
        table = total(S, y)
        for w, a in table.items():
            assert layout(S, parse(w))[0] == a
        d = {w.count("3"): (w, a) for w, a in table.items()}
        assert len(d) == len(table)
        print("dimensions", y, sum(table.values()), table, flush=True)
        return d

    def extract(w, u, cols, m):
        matrix = Kernel(pack(S, w, u))
        assert matrix.m == m
        return matrix.at(np.arange(m), cols)

    old = {}
    ranks = []
    dom = blocks(9)
    for y in (9, 10, 11):
        dst = blocks(y + 1)
        piv = {}
        previous = np.empty(0, dtype="i")
        carry = np.empty((0, 0), "b")
        for g in range(max(dom.keys() | dst.keys()), -1, -1):
            w, n = dom.get(g, ("", 0))
            u, m = dst.get(g, ("", 0))
            cols = comp(n, old.get(g, []))
            h = carry.shape[1]
            a = zeros(m, h + len(cols))
            if m and h and carry.any():
                a[:, :h] = mul8(extract(dom[g + 1][0], u, previous, m), carry)
            if m and len(cols):
                a[:, h:] = extract(w, u, cols, m)
            e, rows, indices = rr(a, free=True)
            piv[g] = rows
            free = comp(a.shape[1], indices)
            k = np.zeros((a.shape[1], len(free)), "b")
            k[free, np.arange(len(free))] = 1
            k[indices] = -e[:, free]
            previous, carry = cols, k[h:]
            del a, e
        bound = sum(map(len, piv.values()))
        ranks.append(bound)
        print("split", y, {i: len(r) for i, r in piv.items()}, bound, flush=True)
        old, dom = piv, dst
    assert ranks == [1162, 4919, 12630]
    assert sum(ranks[1:]) == sum(total(S, 11).values()) == 17549
    print("LENGTH ELEVEN CLASSICAL COHOMOLOGY ZERO")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    print(hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), "checks/source11.py")
    with tempfile.TemporaryDirectory(suffix=".nosync") as tmp:
        os.environ["G2_WORK"] = tmp
        build(Path(tmp))
        run()
