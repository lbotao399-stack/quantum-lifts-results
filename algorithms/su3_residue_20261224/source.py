"""The surviving source obstruction and the multiplication cone in three colours."""

import csv
from collections import Counter
from itertools import product
from pathlib import Path
import gzip
import json
import subprocess
from math import comb

BASE = Path(__file__).resolve().parents[2]
CENSUS = BASE / "algorithms/su3_window_20261221/level36/data"


def known():
    block = "nonperturbative-lift/contributions/dot-r007-exact-input/block-witness-receipt.json"
    path = BASE / block
    buf = (
        path.read_bytes()
        if path.exists()
        else subprocess.check_output(
            [
                "git",
                "-C",
                BASE,
                "show",
                "31802c2f2f003b73c3e9cfd83e89886f9a6eb210:" + block,
            ]
        )
    )
    a = json.loads(buf)
    assert a["real_imag_pairing"] == ["0", "31104"]
    assert a["literal_multiple_of_saved_O0"] == ["0", "-5184/5"]
    print(
        "Existing level-30 block pairing and nonzero multiple:",
        a["real_imag_pairing"],
        a["literal_multiple_of_saved_O0"],
    )
    with gzip.open(CENSUS / "su3-36.csv.gz", "rt") as f:
        for row in csv.reader(f):
            if row[:8] == ["32", "0", "0", "8", "4", "4", "11", "1"]:
                co, inc, out, dim = map(int, row[8:12])
                assert co - inc - out == dim == 1
                print("C=+1 at (8,4,4), length 11:", co, inc, out, dim)
                break
        else:
            raise AssertionError("missing level-32 input")
    total = 0
    checked = []
    with gzip.open(CENSUS / "su3-36-cartan.jsonl.gz", "rt") as f:
        for row in map(json.loads, f):
            t = row["t"]
            if len(t) > 3 or sum(t) != 16 or row["Y"] != 10:
                continue
            # Interlacing middle row (i,12-i) and bottom row (8).
            x, y, z = (t + [0, 0])[:3]
            count = sum(z <= 12 - i <= y and 12 - i <= 8 <= i for i in range(y, x + 1))
            if count * row["cartan"]:
                checked.append(((x, y, z), count, row["cartan"]))
                total += count * row["cartan"]
    print("Cartan triples, weight multiplicities and ranks:", checked)
    assert total == 64


def gap():
    # Trace on diagonal polynomials at weight 8,4,4 with ten letters.
    target = (8, 4, 4, 10)
    chars = []
    for g in range(3):
        u = Counter({(0, 0, 0, 0): 1})
        for step in list(product((0, 1), repeat=3))[1:]:
            v = Counter()
            odd = sum(step) % 2 == 0
            for key, a in u.items():
                cap = min(
                    (n - t) // i
                    for n, t, i in zip(target, key, step + (1,), strict=True)
                    if i
                )
                for k in range(min(2, cap) + 1 if odd else cap + 1):
                    chi = (
                        (comb(2, k), (1, 0, -1)[k], (1, -1, 1)[k])[g]
                        if odd
                        else (k + 1, int(k % 2 == 0), (1, -1, 0)[k % 3])[g]
                    )
                    v[
                        tuple(t + k * i for t, i in zip(key, step + (1,), strict=True))
                    ] += a * chi
            u = v
        chars.append(u[target])
    x, y, z = chars
    weyl = (x + 3 * y + 2 * z) // 6
    wall = (x + y) // 2
    # Enumerate the leading diagonal monomials in the published even block chart.
    raw = Counter()
    chart = Counter()
    for a, b, c, r, s, t, f in product(
        range(9), range(5), range(5), range(2), range(2), range(2), range(5)
    ):
        key = (a + s + t + f, b + r + t + f, c + r + s + f, a + b + c + r + s + t + f)
        if min(n - i for n, i in zip(target, key, strict=True)) < 0:
            continue
        raw[key] += 1
        if key[-1] % 2 or a + b + c < f + r + s + t:
            continue
        if (a, b, c, r, s, t, f) == (1, 0, 0, 1, 0, 0, 0):
            continue
        chart[key] += 1

    def pair(values):
        return sum(
            m * raw[tuple(n - j for n, j in zip(target, k, strict=True))]
            for k, m in values.items()
        )

    assert pair({k: v for k, v in raw.items() if k[-1] % 2 == 0}) == wall
    levi = pair(chart)
    defect = wall - weyl - levi + 64
    print(
        "Traces, invariant, wall, Levi, lower bound on diagonal quotient:",
        chars,
        weyl,
        wall,
        levi,
        defect,
    )
    assert (weyl, wall, levi, defect) == (160, 488, 391, 1)


def top(b, nofactor=False):
    # Linear split followed by the graded vector space of Lie cochains.
    classes = Counter()
    for left, right in product(((0, 0), (0, 1), (1, 0), (1, 1)), repeat=2):
        for x, y, z, dual1, dual2 in product(
            range(3), range(3), range(3), range(2), range(2)
        ):
            h = x + y + z + dual1 + dual2
            if h > 2:
                continue
            f = b - sum(left) - x - z
            if f < 0 or f != b - sum(right) - y - z:
                continue
            for weak in range(f + 1):
                strong = f - weak
                if nofactor and strong >= b - 4:
                    continue
                d = 2 * (left[0] + right[0] + weak) + 3 * (left[1] + right[1] + strong)
                d -= x + y + z + dual1 + 2 * dual2
                classes[h, d] += 1
    # Only the largest possible weight for each slot lacking index one is used.
    return [
        (q, classes[t, q])
        for t in range(3)
        for q in [max(d for (j, d) in classes if j == t)]
    ]


def run():
    known()
    gap()
    for b in range(4, 21):
        t = top(b)
        assert t[2] == (3 * b + 1, 1)
        if b == 4:
            continue
        q = top(b, True)
        assert q[1][0] == 3 * b
        if b <= 8:
            print(
                "Residual charge, full column-two maximum, quotient column-one maximum:",
                b,
                t[2],
                q[1][0],
            )
    print(
        "Leading undressed multiplier on the centre, dressed pair:",
        2 * 4 - 3,
        9 * 9 * 1981808640,
    )
    print("Source checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
