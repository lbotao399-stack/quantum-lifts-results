"""Independent checks of the exceptional invariant tensor and the orders."""

from collections import Counter
from csv import DictReader
from itertools import product
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from mixed import GROUPS, rows, column, line, rank, invariant, tag  # noqa: E402


def kernel():
    # z is flavour three. Monomials use labels starting at zero.
    relation = [
        (1, (0, 0, 2), (1, 1)),
        (-2, (0, 1, 2), (0, 1)),
        (1, (1, 1, 2), (0, 0)),
    ]
    a = list(invariant(("C", 2), 3))
    b = list(invariant(("C", 2), 2))
    coeff = []
    check = Counter()
    support = []
    for value, w, u in relation:
        assert tuple(3 + (w + u).count(k) for k in range(3)) == (5, 5, 4)
        left, right = line((1, w)), line((1, u))
        assert left in a and right in b
        support.append(left)
        coeff.append(right)
        check.update(column(line((value, w)), right))
    assert not any(check.values())
    assert rank(support) == rank(coeff) == 3
    h = rank([column(x, y) for x, y in product(support, b)])
    assert h == 11
    print("involution weight 5 5 4 support 3 ranks", h, rows(("C", 2))[5])
    with (HERE.parent / "data/overview.csv").open() as f:
        entries = {r["group"]: r for r in DictReader(f)}
    assert len(GROUPS) == len(entries) == 49
    for g in GROUPS:
        p, q, k, s, t, u, v = rows(g)
        x = entries[tag(g)]
        assert (p, q, s + t, u, v) == tuple(
            int(x[j])
            for j in ("primitive", "quadratic", "mixed_parent", "mixed_local", "extra")
        )
        defect = p * q - u
        assert defect == {"C_1": 15, "C_2": 1}.get(tag(g), 0)
        assert defect <= k
    print("local kernels: 15 1 and 47 zeros")
    for name, primitive, image, expected in [
        ("C_1", 10, 45, 14423),
        ("C_2", 3, 11, 7184),
    ]:
        r = entries[name]
        loss = int(r["B_double"])
        gain = int(r["C_simple"]) - int(r["B_simple"])
        common = int(r["marked"]) - loss - gain
        value = gain - 2 * loss + primitive + image
        assert value == expected
        print(
            name,
            "marked",
            loss,
            common,
            gain,
            "forced",
            primitive,
            image,
            "order",
            value,
        )


def orders():
    receipt = HERE.parents[1] / "mixed/line/residues.txt"
    data = receipt.read_text().splitlines()
    for p in (251, 239, 233, 229, 227, 223, 211):
        assert f"B {p} split rank 33045" in data
        assert f"C {p} split rank 37560" in data

        def read(group):
            (r,) = [v for v in data if v.startswith(f"{group} {p} chart ")]
            return [tuple(map(int, z)) for z in re.findall(r"\((\d+),(\d+)\)", r)]

        def det(a, b):
            return (a[0] * b[1] - a[1] * b[0]) % p

        m = (940, -609)
        b, cycle = read("B")
        c, u, v = read("C")
        assert b[0] and c[0] and not det(m, b) and not det(m, c)
        assert det(m, cycle) and det(u, v)
        print(
            p,
            "mixed against orthogonal cycle",
            det(m, cycle),
            "symplectic cycles",
            det(u, v),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    kernel()
    orders()
