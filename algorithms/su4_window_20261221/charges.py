"""Signed compact and magnetic multiplicities, partners and the Laurent quotient."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import io
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "su3_window_20261221"))
import physical
from window import code, shape, decompose


def check(root, cap, write):
    path = root / "data"
    physical.DATA = path
    tag = "su4-" + str(cap)
    rows = {
        tuple(v["t"]): v
        for v in json.load(gzip.open(path / (tag + ".json.gz")))
    }
    assert len(rows) == {29: 358, 30: 424}[cap]
    assert all(not any(v["opposite"]) for v in rows.values())
    if cap == 29:
        # The earlier four-colour calculation tests the only nonempty target.
        tested = HERE.parent / "su3_window_20261221/data/four-columns.txt"
        row = tested.read_text().splitlines()[-1].split()
        assert row == "ECCB Y11 Cartan 10 generated 10".split()
        diag = Counter({(shape(row[0]), int(row[1][1:])): int(row[3])})
    else:
        diag = Counter()
        for line in (path / "cartan.txt").read_text().splitlines():
            t, y, _, h = line.split()
            diag[shape(t), int(y)] = int(h)
    matches = physical.routes(4, rows, diag)
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("N j source Y C shift target target_Y target_H restricted".split())
    writer.writerows(matches)
    for m in matches:
        print(*m)
        assert m[5] <= 0
    physical.store("partners.csv", out.getvalue().encode(), write)

    # Compare the entire older table without imposing a derivative quotient.
    old = HERE.parent / "su3_window_20261221/data/physical-su4.csv.gz"
    base = path / (tag + ".csv.gz")
    with TemporaryDirectory() as d:
        native = Path(d) / "signed.gz"
        with gzip.open(base, "rb") as f, gzip.open(native, "wb") as g:
            g.write(b"N," + next(f))
            for row in f:
                g.write(b"4," + row)
        total = physical.matrices(4, native, write, rows, cap)
    current = path / "physical-su4.csv.gz"
    with gzip.open(current, "rb") as f, gzip.open(old, "rb") as g:
        assert next(f) == next(g)
        assert [r for r in f if int(r.split(b",", 2)[1]) <= 28] == list(g)
    print("through 28 all original physical rows agree")
    extra = Counter()
    for t, item in rows.items():
        for y, h in enumerate(item["H"]):
            k = h - item["stable"][y]
            if k:
                assert k == 1 and h - item["products"][y] == 1
                for q, n in decompose(t, cap).items():
                    j = 2 * sum(q) + sum(q[:2])
                    extra[j, code(t), y] += k * n
    print("outside marked products", sorted(extra.items()))
    summary = json.loads((path / (tag + "-summary.json")).read_text())
    assert total == summary["totals"]["classical"]
    assert sum(extra.values()) == total - summary["totals"]["stable"]
    assert extra[28, "DBBBB", 9] == 6 and extra[29, "DBBBB", 9] == 36
    print("SU4 partner tests passed through", cap)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise RuntimeError("use assertions and optionally --record")
    check(HERE, 29, bool(sys.argv[1:]))
