"""No choice of the ten representatives changes the marked mixed line."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE / "finite"), str(BASE / "level34")]
from mixed import basis, column, rank  # noqa: E402
from fan import gram  # noqa: E402
from data34 import C, PLANE, horizontal, diagram, name, rows  # noqa: E402


def check():
    u, v = basis(3), basis(2)
    piv = {}
    k = []

    def mul(x, y):
        return column({x: 1}, {y: 1})

    for x in u:
        for y in v:
            vec = mul(x, y)
            expr = Counter({(x, y): Fraction(1)})
            while vec:
                i = min(vec)
                p = Fraction(vec[i])
                if i not in piv:
                    piv[i] = [
                        {j: Fraction(b) / p for j, b in q.items()} for q in (vec, expr)
                    ]
                    break
                for s, t in zip((vec, expr), piv[i]):
                    for j, b in t.items():
                        s[j] -= p * b
                        if not s[j]:
                            del s[j]
            if not vec:
                k.append(expr)
    assert (len(piv), len(k), rank(k)) == (45, 15, 15)
    # Require (T tensor 1) K to lie in K. Unknowns are all 100 entries.
    cols = []
    unit = Counter()
    for x in u:
        for z in u:
            w = Counter()
            for i, p in enumerate(k):
                for (r, y), a in p.items():
                    if x == r:
                        for j, b in mul(z, y).items():
                            w[i, j] += a * b
            cols.append(w)
            if x == z:
                unit.update(w)
    assert not any(unit.values()) and rank(cols) == 99
    print(
        "multiplication, kernel, endomorphisms, equations",
        len(piv),
        len(k),
        len(cols),
        rank(cols),
    )
    # Evaluate the scalar factor at a square in the dual.
    for i in range(3):
        c = rank([{x: b for (x, y), b in q.items() if y == (i, i)} for q in k])
        assert c == 7
        print("axis", i, "cubic rank", c)
    gram(3)


def parents():
    gains = Counter()
    for v in rows(BASE / "level34/data/gains.csv"):
        if v["group"] == "Sp4":
            gains[diagram(v["input"]), int(v["Y"])] += int(v["multiplicity"])
    dest = diagram("FECB")
    assert (
        PLANE[dest, 14] == 189 and C[dest]["stable_image"][14] + gains[dest, 14] == 191
    )
    tests = []
    for t, d in sorted(C.items()):
        if sum(t) != 14 or not horizontal(t, dest):
            continue
        q = d["stable_image"][12] + gains[t, 12]
        assert PLANE[t, 12] == q
        tests.append(name(t))
        print("parent", name(t), d["stable"][12], q, PLANE[t, 12])
    assert len(tests) == 8
    print("target FECB", C[dest]["stable"][14], 191, 189)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
    parents()
