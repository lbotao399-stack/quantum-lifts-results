"""Independent magnetic character and rational product tests."""

from blocks import ALG, physical
from collections import Counter
from math import comb
from itertools import product
from fractions import Fraction
from functools import cache
import sys
import csv
import gzip


@cache
def functions(k, elementary):
    # Super exterior powers have at most one of each even label.
    if not k:
        return [(0,) * 5]
    result = []
    for x in product(
        *(
            range(min(k, 1) + 1) if (i < 3) == elementary else range(k + 1)
            for i in range(4)
        )
    ):
        last = k - sum(x)
        if last >= 0 and (elementary or last <= 1):
            result.append(x + (last,))
    return result


def direct(r):
    # Jacobi-Trudi expansion of a hook followed by direct multiplication.
    targets = [
        physical(r, s) + (e,)
        for s, e in [(1, 3), (3, 3), (0, 2), (2, 2), (1, 1), (3, 1)]
    ]

    def fits(x):
        return any(all(i <= j for i, j in zip(x, t)) for t in targets)

    h = Counter()
    for y in range(2, 2 * r + 7, 2):
        for e in range(4):
            for i in range(e + 1):
                for a in functions(y + i, False):
                    for b in functions(e - i, True):
                        t = tuple(m + n for m, n in zip(a, b)) + (e,)
                        if fits(t):
                            h[t] += (-1) ** i
    assert min(h.values()) >= 0
    # Snapshot before each factor. Its whole multiplicity is used in one update.
    d = Counter({(0,) * 6: 1})
    for t, k in sorted(h.items(), key=lambda kv: -sum(kv[0])):
        if not k:
            continue
        odd = sum(t[:3]) % 2
        for w, c in list(d.items()):
            for j in range(1, (k if odd else 2 * r + 6) + 1):
                u = tuple(x + j * y for x, y in zip(w, t))
                if not fits(u):
                    break
                d[u] += c * (comb(k, j) if odd else comb(k + j - 1, j))
    return [d[t] for t in targets]


def products():
    sys.path.insert(0, str(ALG / "so9_sp4_window_20261221"))
    import products as step

    saved = (step.J, step.dual)
    try:
        step.J = lambda _: 0
        for r in range(4, 13):
            a = 2 * r - 4
            base = (a, 2, 2, 2)
            output = (a + 2, 3, 2, 2)
            v = (a + 2, 2, 2, 2)
            u = (a + 1, 3, 2, 2)
            for step.dual in (False, True):
                x = {v: step.pairseed({base: 1}, v)}
                assert len(step.step(x)[output]) == 2
                if r >= 5:
                    x[u] = step.pairseed({base: 1}, u)
                    assert len(step.step(x)[output]) == 3
    finally:
        step.J, step.dual = saved
    print("both seminormal actions, rank 4 gives 2, ranks 5 to 12 give 3")


def old(r, vals):
    d = (
        ALG
        / ("so7_sp3_window_20261221" if r == 3 else "so9_sp4_window_20261221")
        / "data"
    )

    def select(name, key):
        with gzip.open(d / (name + ".csv.gz"), "rt") as f:
            next(f)
            matches = [
                row[len(key) :]
                for b in csv.reader(f)
                if (row := tuple(map(int, b)))[: len(key)] == key
            ]
            assert len(matches) == 1
            return matches[0]

    j = 4 * r + 12
    a = select("physical-magnetic", (j, 4 * r - 2, 8, 6, 0, 2))
    b = select("marked", (j, 4 * r + 10, 4 * r - 4, 6, 4, 2, 0))
    assert a[8] == b[0] and b[1] == sum(vals[2:4])
    assert b[3] == a[8] == b[4] + 1 and b[5:] == (1, 0)
    assert (a[3], a[4]) == (5, 5 if r == 3 else 9)
    assert a[0] - a[3] - a[4] == a[7] == a[8]
    print("earlier magnetic and marked rows", r, a[0], a[3], a[4], a[7], b[4], b[5])
    return a[7]


def controls():
    # Inputs to the simple and double tests, before reading any product order.
    u = v = Fraction(143, 60)
    w = Fraction(17, 20)
    assert 6 * u - 3 * v + w == 8 and -14 * (6 * u - 3 * v + w) == -112
    nine = ALG / "so9_sp4_marked_20261221"
    raw = (nine / "ideal/receipt.txt").read_text()
    for p, b in [(251, 61), (239, 44)]:
        part = raw.split(f"B {p} second EEEA DDDBA CCCBBA\n", 1)[1]
        line = next(x for x in part.splitlines() if x.startswith("second EEEA"))
        assert (
            line
            == f"second EEEA CCCBBA rank 1 on 66 by 5501 rows 10 cols 1057 minor {b}"
        )
    with gzip.open(ALG / "so9_window_20261221/data/so9.json.gz") as f:
        import json

        a = {tuple(t["t"]): t for t in json.load(f)}
    t = a[(4, 4, 4, 2, 1)]
    assert t["H"][13] == 0 and t["ideal_H"][14] == 3519 - 2729 - 783 == 7
    t = a[(3, 3, 3, 2, 2, 1)]
    assert t["H"][12] - t["stable_image"][12] == 2
    with (ALG / "so9_sp4_33_20261221/data/first.csv").open() as f:
        ranks = {
            (u, v, int(y)): int(rank) for u, v, y, _, rank, _ in list(csv.reader(f))[1:]
        }
    assert ranks["DDDBA", "CCCBBA", 12] == 2
    assert ranks["CCCBBA", "BBBBBBA", 12] == 1
    print(
        "controls from earlier certificates, Sp3 coefficient -112, SO9 secondary minors 61 and 44"
    )


def run():
    from magnetic import rows

    expected = dict(rows(6))
    for r in (3, 4):
        assert old(r, expected[r]) == {3: 2734, 4: 10526}[r]
    got = direct(6)
    assert got == expected[6]
    print("rank six direct hook product", got)
    products()
    controls()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
