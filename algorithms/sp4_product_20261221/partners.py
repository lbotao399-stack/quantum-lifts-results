"""Read the compact rows two ways and apply the frozen separator to the original parent."""

from conventions import ALG, W
from collections import defaultdict
from fractions import Fraction
import gzip
import json
import sys
from detector import detector
from ranks import orthogonal, sp, weyl
from sp3_verify import q_word_literal

sys.path.insert(0, str(ALG / "so9_window_20261221"))
from audit import weights  # noqa: E402


def character():
    with gzip.open(ALG / "so9_window_20261221/data/so9.json.gz", "rt") as f:
        t = {tuple(r["t"]): r for r in json.load(f)}
    assert (t[6, 2, 2, 2]["stable"][12], t[6, 2, 2, 2]["stable_image"][12]) == (5, 3)
    print("terminal multiplicity and relation rank", 5, 2)
    check = orthogonal()
    names = [
        ("stable", "stable_H"),
        ("H", "classical"),
        ("stable_image", "stable_image"),
        ("cover", "stable_cochains"),
        ("relations", "finite_identities"),
        ("cover_out", "stable_Q0_out"),
    ]
    rows = defaultdict(int)
    for s, w in enumerate(W):
        mult = {}
        for a in t:
            if sum(a) != sum(w):
                continue
            m = sum(n * weights(a).get(q[2:] + q[:2], 0) for q, n in weyl(w).items())
            assert m >= 0
            if m:
                mult[a] = m
        extra = []
        for y in range(sum(w) + 1):
            z = check[w, y]
            for key, label in names:
                assert sum(t[a][key][y] * m for a, m in mult.items()) == z[label]
            if z["classical"] > z["stable_image"]:
                extra.extend(
                    (a, y, m * (t[a]["H"][y] - t[a]["stable_image"][y]))
                    for a, m in mult.items()
                    if t[a]["H"][y] > t[a]["stable_image"][y]
                )
        print("compact", w, "extra", extra)
        assert extra == [[((8, 3, 3), 12, 1)], [], [((6, 3, 3), 10, 1)], []][s]
        for spin in (3, 2, 1):
            y = 14 - s - spin
            z = check[w, y]
            rows["SO", spin] += z["classical"]
            rows["SO stable", spin] += z["stable_image"]
            # Exact ranks by adjacent saturation, including the last scalar tests.
            dim, out, _ = sp.get((s, y), (0, 0, None))
            inc = sp.get((s, y - 1), (0, 0, None))[1]
            ker = int((s, y) == (1, 12))
            following = int((s, y + 1) == (1, 12))
            ab = z["stable_H"] - dim + out + inc + ker
            assert ab >= 0
            rows["Sp stable", spin] += ab
            rows["Sp", spin] += ab + following
    for k, v in [
        ("SO", [573, 528, 206]),
        ("SO stable", [573, 526, 206]),
        ("Sp", [573, 526, 204]),
        ("Sp stable", [573, 525, 204]),
    ]:
        h = [rows[k, j] for j in (3, 2, 1)]
        assert h == v
        print(k, h)
    assert rows["SO", 2] - 2 == rows["Sp", 2] == 526 == 84 + 1 + 441
    assert rows["SO", 1] - 2 == rows["Sp", 1] == 178 + 26


def parent():
    src = ALG / "sp4_discovery_20261204/parent_certificates/step_04_parent.jsonl.gz"
    D = detector()
    h = Fraction()
    count = 0
    with gzip.open(src, "rt") as f:
        for line in f:
            c, w = json.loads(line)
            t = tuple(tuple((p, q, tuple(s)) for p, q, s in tr) for tr in w)
            h += Fraction(c) * sum(n * D.get(v, 0) for v, n in q_word_literal(t))
            count += 1
    assert (count, h) == (47330, 72)
    print("parent terms and pairing", count, h)
    assert -1728 * 40 / h == -960


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    character()
    parent()
