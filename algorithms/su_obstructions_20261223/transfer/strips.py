"""Check the nine exterior strips and the Cartan spaces by characters."""

import gzip
import json
from math import factorial, prod

from dotted import HERE, PREVIOUS, code, shape, vertical
from rectangles import c

if not __debug__:
    raise RuntimeError("enable assertions")


def character(t, y, z):
    # One fixed Weyl permutation. Include all nonconstant letters.
    total = 0
    for q in c.partitions(y):
        weight = prod(sum(i for i in z if j % i == 0) - 1 for j in q)
        slots = sum(c.trace(t, r) * m for r, m in c.subsets(q))
        total += (-1) ** (y - len(q)) * factorial(y) // c.cen(q) * weight * slots
    assert total % factorial(y) == 0
    return total // factorial(y)


def exterior_four():
    # Four antisymmetrized pairs, each pair itself antisymmetric.
    def multiplicity(t):
        a = 0
        for q in c.partitions(4):
            # A block cycle of length i has an even or odd internal flip.
            # Equal numbers of both occur among the 2**i choices.
            for r, sign in c.subsets(q):
                keep = list(q)
                for k in r:
                    keep.remove(k)
                cycles = r + r + tuple(2 * k for k in keep)
                a += (
                    24
                    // c.cen(q)
                    * (-1) ** (4 - len(q))
                    * (2 ** (4 - len(q)))
                    * sign
                    * c.character(t, cycles)
                )
        assert a % 384 == 0
        return a // 384

    result = {code(t): n for t in c.partitions(8) if (n := multiplicity(t))}
    assert result == {"DAAAA": 1, "CBBA": 1}
    print("exterior four", result)


def check():
    prior = {code(x["t"]): x for x in json.load(gzip.open(PREVIOUS))}
    for s, y in [("BBBBA", 7), ("BBBBBBA", 9)]:
        assert prior[s]["H"][y] == 0
    for n, y, expected in (
        (5, 7, [4, 0, 1]),
        (8, 9, [30, 0, -3]),
        (9, 11, [0, 0, 0]),
    ):
        tr = [character((2,) * n, y, z) for z in ((1, 1, 1), (2, 1), (3,))]
        assert tr == expected
        print(n, y, tr, (tr[0] + 3 * tr[1] + 2 * tr[2]) // 6)
    exterior_four()
    rows = [line.split() for line in (HERE / "dotted.txt").read_text().splitlines()[1:]]
    assert len(rows) == 946 and sum(int(v[6]) > 0 for v in rows) == 171
    for b, expected in [("+", (3849, 3843, 3843)), ("-", (3045, 3001, 3041))]:
        signed = [v for v in rows if v[1] == b]
        counts = tuple(sum(int(row[j]) for row in signed) for j in (6, 7, 8))
        assert counts == expected
        print(b, counts)
        start = "BBBBBBB" if b == "+" else "BBBBBBBB"
        t = shape(start)
        for v in signed:
            if v[6] == v[8] or v[2] != "9":
                continue
            s = v[0]
            vertical(start, s)
            u = shape(s)
            boxes = [i for i in range(len(u)) if i >= len(t) or u[i] > t[i]]
            k = len(boxes)
            e = k * (sum(u) - 1) - sum(u[i] - i - 1 for i in boxes) - k * (k - 1) // 2
            assert (0 < e < 251) if k else start == s
            print(start, s, e)
    print("strip and character checks passed")


if __name__ == "__main__":
    check()
