"""A terminal first-current product in five ordinary polarized labels."""

import gzip
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, prod
from pathlib import Path

ALG = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ALG / "sp_product_family_20261221"))
from marked import INV, G, area, evaluate, factor, power, series, t, vol2  # noqa: E402


def functional():
    """[12345] [2345] (v_1^1)^3 on symmetric traces in profile (4,2^4)."""
    out = Counter()
    for p in permutations(range(5)):
        for q in permutations(range(4)):
            rows = (t.add(t.sing(5, p[0]), t.sing(5, 0, 3)),) + tuple(
                t.add(t.sing(5, i), t.sing(5, j)) for i, j in zip(p[1:], q)
            )
            stabilizer = prod(factorial(n) for n in Counter(rows).values())
            out[t.trmul(rows, ())] += Q(
                t.sign(p) * t.sign(q) * stabilizer, 24 * prod(map(t.multi, rows))
            )
    return out


def traces():
    """Read the complete marked trace logarithm, retaining every term in profile."""
    test = functional()
    answer = Counter()
    by_word = {}
    m = (4, 2, 2)
    for w, u in t.labels(m).items():
        if sum(w) > 2:
            continue
        for h, p in t.expand(tuple(i - j for i, j in zip(m, w))).items():
            if len(h) != 3:
                continue
            full = t.trmul(tuple(a + (0,) for a in h), (w + (2, 0), (1, 0, 0, 0, 1)))
            if not test[full]:
                continue
            assert not any(w) and full not in by_word
            # Two ordered odd polarizations. Four factors of 1/2 from B^2.
            by_word[full] = (
                test[full],
                Q(2, 16) * evaluate(t.times(G[0, 0], vol2), t.times(u, p)),
            )
            for key, n in t.times(u, p).items():
                answer[key] += test[full] * n * Q(2, 16)
    assert len(by_word) == 6
    for h, (c, n) in sorted(by_word.items()):
        words = ["".join(a * k for a, k in zip("XYZWV", w)) for w in h]
        print(*words, "functional", c, "current", n, "product", c * n)
    return answer


def terminal():
    path = ALG / "so9_window_20261221/data/so9.json.gz"
    with gzip.open(path) as source:
        (v,) = [a for a in json.load(source) if a["t"] == [5, 2, 2, 2, 1]]
    assert v["relations"][10:] == [4, 8, 4]
    assert v["ideal_out"][10:] == [4, 4, 0]
    assert v["ideal_H"][10:] == [0, 0, 0]
    assert v["stable"][12] == v["stable_image"][12] == v["H"][12] == 1
    print("rank four EBBBA ideal dimensions 4 8 4, split ranks 4 4 0, terminal 1")


def main():
    terminal()
    h = traces()
    # Test every coefficient in the original nine marker variables.
    expected = Counter({k: -Q(n, 128) for k, n in t.times(G[0, 0], vol2).items()})
    assert h == expected
    print(
        "coefficient identity -G11(det U)^2/128, support",
        sum(bool(x) for x in h.values()),
    )
    x = evaluate(t.times(INV[0, 0], vol2), h)
    y = evaluate(t.times(power(INV[0, 0], 2), area), h)
    assert (x, y) == (Q(-135, 8), Q(-45, 2))
    print("inverse metric and radial readings", x, y)
    for r in range(4, 13):
        q = r - 3
        a, b = series(q)
        z = t.times(vol2, power(G[0, 0], q))
        direct = evaluate(z, t.times(h, power(G[0, 0], q - 1)))
        assert direct == -Q(evaluate(z, z), 128) == factor(q) * (a * x + b * y) < 0
        print(
            "rank",
            r,
            "after deletion before current multiplier",
            Q(-1, 4) ** (q - 1) * direct,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
