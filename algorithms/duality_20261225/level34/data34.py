"""Shared published inputs. Taylor diagrams are transposed, Y counts letters."""

import csv
import gzip
import json
from collections import Counter
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
ODD = ALG / "so9_odd_20261222"
PREVIOUS = ALG / "so9_sp4_33_20261221/data"
MARKED = ALG / "so9_sp4_marked_20261221"


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def read(path):
    with gzip.open(path) as f:
        a = json.load(f)
    b = {tuple(v["t"]): v for v in a}
    assert len(b) == len(a)
    return b


def name(t):
    return "".join(chr(i + 64) for i in t)


def diagram(s):
    return tuple(ord(x) - 64 for x in s)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def source(t):
    if len(t) > 3 and t[3] == 2:
        return tuple(x + 1 for x in t[:3]) + t[4:]
    return None


def target(t, r=1):
    if len(t) >= 3 and t[2] >= 2 + r:
        return tuple(x - r for x in t[:3]) + (2,) * r + t[3:]
    return None


def vertical(s, t):
    return len(s) <= len(t) and all(
        x - y in (0, 1) for x, y in zip(t, s + (0,) * len(t))
    )


def horizontal(s, t):
    return len(s) <= len(t) and all(
        a >= b >= c for a, b, c in zip(t, s + (0,) * len(t), t[1:] + (0,))
    )


def value(a, t, y, key="H"):
    if t is None or y < 0 or y > sum(t):
        return 0
    return a[t][key][y]


B = read(ALG / "so9_window_20261221/data/so9.json.gz")
C = read(ODD / "symplectic/data/sp4.json.gz")
NEW = sorted(t for t in C if level(t) == 34)
OPEN = sorted((t for t in NEW if sum(t) == 17), reverse=True)
assert len(OPEN) == 33
assert set(C) - set(B) == set(OPEN)
assert all(B[t]["stable"] == C[t]["stable"] for t in C if t in B)
PLANE = Counter({((), 0): 1})
for line in (ODD / "symplectic/cartan.txt").read_text().splitlines():
    tag, y, h, m = line.split()
    t = diagram(tag)
    y = int(y)
    assert (t, y) not in PLANE and int(m) <= value(C, t, y, "stable_image")
    PLANE[t, y] = int(m)


def old_first():
    out = Counter()
    for v in rows(PREVIOUS / "first.csv"):
        t = diagram(v["source"])
        y = int(v["length"])
        assert (
            level(t) <= 33 and target(t) == diagram(v["target"]) and (t, y) not in out
        )
        out[t, y] = int(v["rank"])
    return out
