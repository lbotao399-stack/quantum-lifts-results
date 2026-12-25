import sys
from pathlib import Path

s = Path(__file__).resolve().parents[1] / "so_sp_magnetic_20261223"
sys.path.insert(0, str(s))
import prefix

g = sys.argv[1]
prefix.setup(3, g)
seq = [(t, int(y)) for t, y in [x.split(":") for x in sys.argv[2:]]]
ends = prefix.ends
from functools import cache

uni = {10, 11, 12, 8, 9} if g == "B" else set()


@cache
def allshapes(y):
    return (
        [tuple(a for b in t for a in (b, b)) for t in prefix.partitions(y)]
        if y in uni
        else ends(y)
    )


prefix.ends = allshapes
prefix.ids.ends = allshapes


def extend(a, steps):
    if not steps:
        return {a}
    return set().union(
        *(
            extend(a[:i] + ((a[i] if i < len(a) else 0) + 1,) + a[i + 1 :], steps - 1)
            for i in range(len(a) + 1)
            if not i or a[i - 1] > (a[i] if i < len(a) else 0)
        )
    )


all_terms = set()
for tag in ("EDCB", "FCCB", "DCCB"):
    for w in [(3,), (2, 2)]:
        for base in prefix.paths(prefix.ids.code(tag), w):
            all_terms.update(extend(base, len(w)))
seq.extend((prefix.ids.name(t), sum(t)) for t in sorted(all_terms))
prefix.make(g, seq)
