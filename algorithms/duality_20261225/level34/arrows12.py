"""Rational first-image lower bounds at lengths ten and twelve, all new targets."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys

from data34 import (
    B,
    C,
    NEW,
    ODD,
    PLANE,
    PREVIOUS,
    name,
    old_first,
    source,
    target,
    value,
    vertical,
)

sys.path.insert(0, str(ODD))
import arrows


def paths():
    # Retain every branch ending at a checked multiplicity, including those
    # whose intermediate level is larger than its endpoint.
    seq = defaultdict(set)
    for u in NEW:
        if source(u) and sum(u) >= 12:
            seq[sum(u)].add(u)
    for d in range(16, 12, -1):
        seq[d - 1].update(t for u in seq[d] for t in arrows.parents(u))
    return seq


def first12():
    old = Counter({target(t): v for (t, y), v in old_first().items() if y == 12})
    before = arrows.allowed
    try:
        arrows.allowed = paths
        with redirect_stdout(StringIO()):
            a = arrows.lower_bounds(False, old)
            b = arrows.lower_bounds(True, old)
        assert a == b
    finally:
        arrows.allowed = before
    return a


def check(t, y, lower):
    u = target(t)
    ceiling = value(B, u, y, "stable_image") - PLANE[u, y]
    if t in B:
        ceiling = min(ceiling, value(B, t, y) - value(B, t, y, "stable_image"))
    assert lower == ceiling, (name(t), name(u), y, lower, ceiling)
    if lower:
        print(name(t), name(u), y, lower)
    return lower


def main():
    for p in (Path(arrows.__file__), Path(arrows.p.__file__), PREVIOUS / "first.csv"):
        print(p.name, sha256(p.read_bytes()).hexdigest())
    seeds = [u for u in map(arrows.p.shp, ["DBBB", "BBBBB"])]
    assert all(
        sum(vertical(s, target(t)) for s in seeds) == h
        for (t, y), h in old_first().items()
        if y == 10
    )
    a = first12()
    hits = Counter()
    for t in NEW:
        u = target(t)
        if u is None:
            continue
        assert u in C and u in B
        hits[10] += check(t, 10, sum(vertical(s, u) for s in seeds))
        hits[12] += check(t, 12, a.get(u, 0))
    print("first ranks by length", sorted(hits.items()))


if __name__ == "__main__":
    main()
