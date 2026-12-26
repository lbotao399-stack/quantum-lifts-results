"""Independent endpoint, hook and charge counts used in the argument."""

import csv
from pathlib import Path
import sys
import os

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
ALG = D.parent
sys.path.insert(0, str(D / "mixed"))
from sizes import trace, skew, contents  # noqa: E402

os.environ["CHARACTERS"] = str(ALG / "su_windows_20261220")
sys.path.insert(0, str(ALG / "so11_window_20261220"))
from spectrum import stable, c  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def verify():
    skew.trace = trace
    for word, rows in [
        ("GBBB", (77, 69, 14)),
        ("EBBBB", (87, 76, 16)),
        ("IBBBB", (49634, 22238, 3835)),
    ]:
        t = tuple(ord(x) - 64 for x in word)
        z = []
        for y in range(sum(t) - 2, sum(t) + 1):
            z.append(
                sum(
                    n * skew.multiplicity("C", 4, y - 8, h)
                    for h, n in contents(t, y).items()
                )
            )
        print("ideal", word, *z)
        assert tuple(z) == rows
    for word, n in (("HBBBB", 11), ("IBBBA", 8), ("IBBBB", 35)):
        t = tuple(ord(x) - 64 for x in word)
        r = sum(h * c.character(t, w) for w, h in stable(16, sum(t) - 16).items())
        assert r == n
        print("universal", word, 16, n)
    with (D / "level34/data/compact.csv").open() as f:
        top = {
            tuple(int(x) // 2 for x in a[1:4]): int(a[19])
            for a in list(csv.reader(f))[1:]
            if a[0] == "34" and a[4:6] == ["0", "2"] and int(a[19])
        }
    assert set(top) == {(9, 4, 4), (8, 5, 4), (7, 6, 4), (6, 6, 5)}
    print("compact", sorted(top.items()))


if __name__ == "__main__":
    verify()
