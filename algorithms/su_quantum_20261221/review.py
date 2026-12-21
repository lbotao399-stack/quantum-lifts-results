"""Standard-library cross-check using signed characters only."""

import csv, gzip, json
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent / "su3_window_20261221/level36/data"


def pred(t):
    for take in product([0, 1], repeat=len(t)):
        v = tuple(x - y for x, y in zip(t, take))
        if all(i >= j for i, j in zip(v, v[1:])):
            yield sum(take), tuple(x for x in v if x)


@cache
def weights(t):
    terms = Counter()
    for minus, u in pred(t):
        for plus, v in pred(u):
            if len(v) > 3:
                continue
            j = 2 * sum(t) + plus + minus
            if j > 36:
                continue
            i, k, l = v + (0,) * (3 - len(v))
            for m in range(k, i + 1):
                for n in range(l, k + 1):
                    for h in range(n, m + 1):
                        terms[j, plus, minus, h, m + n - h, i + k + l - m - n] += 1
    return terms


def check():
    table = json.loads(gzip.decompress((BASE / "su3-36.json.gz").read_bytes()))
    tests = {
        ("CCCBB", 8): (4238, 2051, 2172, 15, 15),
        ("CCCBBB", 9): (37060, 19214, 17846, 0, 0),
        ("CCCBBB", 10): (27710, 17846, 9858, 6, 6),
        ("BBBBBB", 7): (428, 201, 227, 0, 0),
        ("BBBBBBB", 9): (1481, 958, 522, 0, 0),
    }
    excess = Counter()
    for v in table:
        t = tuple(v["t"])
        code = "".join(chr(64 + i) for i in t)
        for y, (a, s, b) in enumerate(
            zip(v["H"], v["stable"], v["opposite"], strict=True)
        ):
            if (code, y) in tests:
                z = (
                    v["C"][y][0],
                    v["rank_by_sign"][y - 1][0],
                    v["rank_by_sign"][y][0],
                    s if y % 2 == 0 else 0,
                    v["proper_by_sign"][y][0],
                )
                assert z == tests.pop((code, y))
                print(code, y, *z, z[0] - z[1] - z[2])
            if a == s:
                assert not b
                continue
            for sign, n in (((-1) ** y, a - s - b), (-((-1) ** y), b)):
                if not n:
                    continue
                assert n > 0
                for w, h in weights(t).items():
                    excess[(*w, y, sign)] += n * h
    assert not tests and sum(excess.values()) == 13741
    for w in [(36, 0, 0, 6, 6, 6, 11, -1), (36, 4, 4, 2, 2, 2, 9, 1)]:
        print("removed from excess", w, excess[w])
        assert excess.pop(w) == 1
    assert sum(excess.values()) == 13739 and len(excess) == 2495
    with gzip.open(ROOT / "su3-quotient.csv.gz", "rt") as f:
        for r in list(csv.reader(f))[1:]:
            *key, a, b, n = map(int, r)
            assert excess.pop(tuple(key)) == a - b == n and a >= b >= 0
    assert not excess
    print("verified all 2495 rows by two vertical strips and three-flavour branching")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
