"""Zero-dotted projection in three colours. No rank-one spectrum scan."""

from collections import Counter
import csv
import gzip
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE.parent / "su3_window_20261221/level36/data"
sys.path.insert(0, str(HERE.parent / "su3_lower_20261224"))
from walls import missing  # noqa: E402


def words(h, i=2, b=4, c=4, w=()):
    if b == c == h == 0:
        yield w
        return
    for x in range(i, 8):
        slot = (x & 1, x >> 1 & 1, x >> 2 & 1, 0, 0)
        if min(h + slot[0] - 1, b - slot[1], c - slot[2]) < 0:
            continue
        if sum(slot) == 2 and w[-2:] == (slot, slot):
            continue
        yield from words(h + slot[0] - 1, x, b - slot[1], c - slot[2], w + (slot,))


def diagonal():
    for h, deg in ((2, 9), (2, 10), (3, 6), (3, 7)):
        lists = list(words(h))
        ranks = [missing(w, h + deg, recheck=True) for w in lists]
        assert not any(row[0] for row in ranks)
        assert (len(lists), sum(x[1] for x in ranks)) == {2: (12, 103), 3: (13, 92)}[h]
        print(
            "h",
            h,
            "theta1",
            deg,
            "lists",
            len(lists),
            "rows",
            sum(x[1] for x in ranks),
            "cyclic columns",
            sum(x[2] for x in ranks),
            "rational rank full",
        )
    # Count omitted monomials of the published block chart with the first
    # scalar on the centre suppressed. This also proves the cutoff in degree.
    missing_by_degree = Counter()
    character = Counter()
    for w in words(3):
        m = Counter(w)
        n = len(w)
        assert n <= 7
        omitted = 0
        for choice in product(*(range(t + 1) for t in m.values())):
            simple = Counter(dict(zip(m, choice, strict=True)))
            if any(
                sum(x) == 2 and (simple[x] > 1 or t - simple[x] > 1)
                for x, t in m.items()
            ):
                continue
            odd = sum(t for x, t in simple.items() if sum(x) == 2)
            fields = simple[1, 1, 1, 0, 0]
            scalars = sum(t for x, t in simple.items() if sum(x) == 1)
            assert odd + fields <= 4
            for r in range((odd + fields + scalars) % 2, odd + fields + 2, 2):
                absent = r + scalars < odd + fields
                absent |= (
                    r == 1 and simple[0, 1, 1, 0, 0] == 1 and sum(simple.values()) == 1
                )
                if absent:
                    omitted += 1
                    missing_by_degree[n - 3 + r] += 1
        assert omitted >= 0
        # The first scalar contributes Sym^(d+3-n) of the plane.
        for d in range(6, 15):
            chi = [1] * 3
            for x, r in {**m, (1, 0, 0, 0, 0): d + 3 - n}.items():
                vals = (
                    ((1, 2, 1)[r], (1, 0, -1)[r], (1, -1, 1)[r])
                    if sum(x) == 2
                    else (r + 1, int(r % 2 == 0), (1, -1, 0)[r % 3])
                )
                chi = [z * t for z, t in zip(chi, vals, strict=True)]
            for i, c in enumerate(chi):
                character[d, i] += c
    assert sum(missing_by_degree.values()) == 78 and max(missing_by_degree) <= 6
    print("omitted chart rows by minimum degree", sorted(missing_by_degree.items()))
    for d in range(6, 15):
        ch = tuple(character[d, i] for i in range(3))
        assert ch == (264 * d - 544, 0, (5, -4, -1)[d % 3])
        a, b, c = ch
        assert (a + 3 * b + 2 * c) // 6 - 78 == compatible(d)
    print("compatible diagonal dimensions", *[compatible(d) for d in range(6, 15)])
    for d in range(11, 200):
        assert compatible(d) == compatible(d - 2) + compatible(d - 3) - compatible(
            d - 5
        )


def compatible(d):
    return (264 * d - 544 + 2 * (5, -4, -1)[d % 3]) // 6 - 78


def seeds():
    # Sum interlacing multiplicities of the saved Cartan minors.
    lower = Counter()
    with gzip.open(DATA / "su3-36-cartan.jsonl.gz", "rt") as f:
        for rec in map(json.loads, f):
            t = rec["t"]
            d = sum(t) - 8
            if len(t) > 3 or rec["Y"] != d + 3 or not 4 <= d <= 10:
                continue
            x, y, z = (t + [0, 0])[:3]
            mult = sum(
                z <= d + 4 - i <= y and d + 4 - i <= d <= i for i in range(y, x + 1)
            )
            lower[d] += mult * rec["cartan"]
    checked = set()
    with gzip.open(DATA / "su3-36.csv.gz", "rt") as f:
        for r in csv.reader(f):
            if not r[0].isdigit():
                continue
            j, u, v, d, b, c, Y, sign = map(int, r[:8])
            if u or v or b != 4 or c != 4 or Y != d + 3 or d < 4:
                continue
            columns, inc, out, dim, stable = map(int, r[8:13])
            assert j == 2 * d + 16 and columns - inc - out == dim
            same = sign == (-1) ** Y
            assert stable == (lower[d] if same else 0)
            assert dim - stable == int(not same and d >= 7)
            checked.add((d, sign))
    assert checked == set(product(range(4, 11), (1, -1)))
    print(
        "both signs theta1 4..10, stable Cartan minors",
        *[lower[d] for d in range(4, 11)],
    )
    assert all(lower[d] == compatible(d) for d in range(6, 11))
    name = "nonperturbative-lift/contributions/dot-r007-exact-input/block-witness-receipt.json"
    path = ROOT / name
    buf = (
        path.read_bytes()
        if path.exists()
        else subprocess.check_output(["git", "-C", ROOT, "show", "HEAD:" + name])
    )
    w = json.loads(buf)
    assert w["real_imag_pairing"] == ["0", "31104"]
    assert w["literal_multiple_of_saved_O0"] == ["0", "-5184/5"]
    print(
        "R-007 pairing",
        *w["real_imag_pairing"],
        "next variation coefficient",
        2 * 4 - 3,
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    diagonal()
    seeds()
