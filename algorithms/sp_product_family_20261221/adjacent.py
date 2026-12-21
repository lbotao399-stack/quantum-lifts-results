"""All rank-five compact characters, Pfaffian minors and restrictions to five planes."""

from shared import ALG, FOUR, compile_source, W5
from ranks import weyl, images
from skew import EXPECTED
from products import scan
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import sys

# Values from a fresh expansion at eleven colours, in the order of the columns below.
FIELDS = (
    "ideal_Q0_out",
    "ideal_H",
    "stable_H",
    "stable_image",
    "classical",
    "proper_products",
)
ORTHO = (
    (
        (16, 0, 97, 97, 97, 97),
        (114, 0, 0, 0, 0, 0),
        (185, 10, 241, 231, 232, 232),
        (60, 1, 0, 0, 0, 0),
        (0, 1, 9, 8, 8, 8),
    ),
    (
        (167, 1, 1389, 1388, 1388, 1388),
        (350, 0, 0, 0, 0, 0),
        (189, 44, 581, 537, 537, 537),
        (0, 0, 0, 0, 0, 0),
    ),
    ((93, 7, 1190, 1183, 1184, 1183), (56, 1, 0, 0, 0, 0), (0, 5, 56, 51, 51, 51)),
    ((1, 2, 75, 73, 73, 73), (0, 0, 0, 0, 0, 0)),
)
# (ideal dimension, outgoing rank, rank after adding stable commuting rows).
MINORS = {
    (0, 15): (248, 60, None),
    (0, 14): (315, 188, 199),
    (1, 12): (172, 171, 172),
    (1, 13): (529, 358, None),
    (1, 14): (597, 193, 238),
}


def ortho():
    roots = defaultdict(list)
    for s, w in enumerate(W5):
        for u, m in weyl(w).items():
            roots[u].append((s, m))
    count = defaultdict(Counter)
    with gzip.open(ALG / "so11_window_20261220/data/so11.csv.gz", "rt") as f:
        for z in csv.DictReader(f):
            u = tuple(
                int(z[k])
                for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3")
            )
            for s, m in roots.get(u, []):
                count[s, int(z["length"])].update(
                    {k: m * int(z[k]) for k in ("finite_identities", *FIELDS)}
                )

    def total(field, spin):
        return sum(count[s, 16 - spin - s][field] for s in range(4))

    for s, z in enumerate(ORTHO):
        for i, t in enumerate(z):
            v = count[s, i + 12]
            assert (
                v["finite_identities"] == EXPECTED["B"][s][i]
                and tuple(v[k] for k in FIELDS) == t
            )
        for y in range(12):
            assert count[s, y]["finite_identities"] == 0
            assert count[s, y]["stable_H"] == count[s, y]["classical"]
    for key, expected in [
        ("stable_H", [1566, 1431, 656]),
        ("stable_image", [1565, 1414, 610]),
        ("classical", [1565, 1416, 610]),
    ]:
        z = [total(key, j) for j in [3, 2, 1]]
        print("SO11", key, z)
        assert z == expected
    for s, (universal, planes) in enumerate(
        ((241, 230), (581, 536), (1190, 1183), (75, 72))
    ):
        y = 14 - (s // 2) * 2
        assert universal == count[s, y]["stable_H"]
        scan(W5[s], 2 - s % 2, (universal, planes), rank=5)
    print("middle", 1416 - 2, 230 + 1 + 1183, "all components", 1414 * 36)


def pfaffian():
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        compile_source(FOUR / "tape.cpp", d / "tape")
        for s, y in MINORS:
            assert MINORS[s, y][0] == EXPECTED["C"][s][y - 12]
            images(d, s, y, 17, rank=5, weights=W5, table=MINORS)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    ortho()
    if "--characters" not in sys.argv:
        pfaffian()
