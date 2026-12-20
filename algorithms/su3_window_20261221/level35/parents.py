"""Build a list of closed columns from verified products at earlier levels."""

from contextlib import redirect_stdout
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from window import code, shape  # noqa: E402

# Each pair after the length specifies a proper product using a class
# outside the stable image. One parent is itself a quadratic product.
CASES = [
    ("CBBBBAAA", 9, [("BBBBBAA", 2)]),
    ("FEEA", 11, []),
    ("HDDA", 12, [("GDD", 2)]),
    ("DCCBBA", 9, [("DCCBB", 1), ("CCCBB", 2), ("CCBBBA", 2)]),
    ("EDDAAA", 11, []),
]


def horizontal(t, u):
    return len(t) <= len(u) and all(
        x >= y >= z for x, y, z in zip(u, t + (0,) * len(u), u[1:] + (0,))
    )


def previous():
    with gzip.open(HERE.parent / "level34/data/su3-34.json.gz", "rt") as f:
        rows = {tuple(r["t"]): r for r in json.load(f)}
    for s, v in json.loads((HERE / "choices.json").read_text()).items():
        r = rows[shape(s)]
        assert "routes" not in r
        r["routes"] = {f"-1,{v['Y']}": v}
    return rows


def make(dest):
    rows = previous()
    needed = {(shape("CCBBB"), 1, 7)}
    todo = set()
    cases = []
    for s, y, extra in CASES:
        t = shape(s)
        routes = []
        for op in (1, 2, 3):
            m = y - (op if op > 1 else 0)
            b = int(op != 3)
            for u, r in sorted(rows.items(), key=lambda x: (sum(x[0]), x[0])):
                if sum(u) + op != sum(t) or m > sum(u) or not horizontal(u, t):
                    continue
                # It suffices to exhibit a spanning minor. No enumeration
                # of the 29 further EDCAAA columns is needed here.
                if s == "EDDAAA" and code(u) == "EDCAAA":
                    assert r["stable"][m] == 29
                    continue
                h = r["stable"][m] if m % 2 == b else 0
                if h:
                    todo.add((u, b, m))
                    routes.append([code(u), b, m, op, 0, h])
        for a, op in extra:
            u = shape(a)
            m = y - (op if op > 1 else 0)
            assert horizontal(u, t) and sum(u) + op == sum(t)
            r = rows[u]
            h = r["stable"][m] if m % 2 else 0
            assert r["H"][m] == r["stable"][m] + 1
            assert r["opposite"][m] == int(m % 2 == 0)
            if op == 1:
                assert r["proper_by_sign"][m][1] == h + 1
            todo.add((u, 1, m))
            needed.add((u, 1, m))
            routes.append([a, 1, m, op, h, 1])
        cases.append((s, y, len(extra), routes))
    layers = {}
    while todo:
        key = todo.pop()
        if key in layers:
            continue
        t, b, y = key
        r = rows[t]
        u = r["routes"][f"{(-1) ** b},{y}"]
        h = r["stable"][y] if b == y % 2 else 0
        routes = []
        taken = 0
        top = int(y == sum(t))
        via_product = int(key == (shape("DCCBB"), 1, 9))
        if top:
            assert u["basic"] == h and key not in needed
        else:
            for q, i, m, k, f, cols in u.get("parents", []):
                cols = cols[: h + via_product - taken]
                if not cols:
                    continue
                q = tuple(q)
                assert f == 0 and i == m % 2 and min(cols) >= 0
                if taken == h:
                    assert via_product and code(q) == "CCBBB" and cols == [8]
                    assert (q, i, m) in needed and k == 2
                else:
                    assert max(cols) < rows[q]["stable"][m] and taken + len(cols) <= h
                assert k in (1, 2, 3) and sum(q) + k == sum(t) and horizontal(q, t)
                assert m + (k if k > 1 else 0) == y and b == (i ^ int(k == 3))
                todo.add((q, i, m))
                routes.append([code(q), i, m, k, len(cols), *cols])
                taken += len(cols)
            assert taken == h + via_product
        column = u["complement"] if key in needed and not via_product else []
        if column:
            assert sum(len(c) for _, c in column) == r["C"][y][b]
        layers[key] = (h, via_product, top, routes, column)
    assert needed <= set(layers)
    with Path(dest).open("w") as f, redirect_stdout(f):
        print(len(layers))
        for (t, b, y), (h, via, top, routes, column) in sorted(
            layers.items(), key=lambda v: (sum(v[0][0]), v[0])
        ):
            print(code(t), b, y, h, via, top, len(routes), len(column))
            for route in routes:
                print(*route)
            for packet, values in column:
                print(code(packet), len(values), *values)
        print(len(cases))
        for s, y, extra, routes in cases:
            print(s, y, extra, len(routes))
            for route in routes:
                print(*route)


if __name__ == "__main__":
    make(sys.argv[1])
