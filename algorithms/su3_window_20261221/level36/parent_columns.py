"""Build a list of closed columns from verified products at earlier levels."""

from contextlib import redirect_stdout
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from window import code, shape  # noqa: E402

# Additional columns use an earlier class outside the stable image.
# Entries are the diagram, length, sign bit and nonstable operations.
CASES = [
    ("GDDB", 12, 1, [("EDDB", 2), ("GDD", 2)]),
    ("HEE", 12, 1, [("GED", 2)]),
    ("IED", 12, 1, [("GED", 2), ("HDD", 2)]),
    ("JDD", 13, 0, [("GDD", 3), ("HDD", 2)]),
    ("EEEB", 11, 1, []),
    ("EEEAA", 11, 1, []),
    ("CCCBBAA", 9, 1, [("CCBBBA", 2)]),
    ("DCBBBAA", 9, 1, [("DBBBBAA", 1), ("CCBBBA", 2), ("CBBBBAA", 2)]),
    ("FEDAA", 11, 1, []),
]


def horizontal(t, u):
    return len(t) <= len(u) and all(
        x >= y >= z for x, y, z in zip(u, t + (0,) * len(u), u[1:] + (0,))
    )


def previous():
    with gzip.open(HERE.parent / "level35/data/su3-35.json.gz", "rt") as f:
        rows = {tuple(r["t"]): r for r in json.load(f)}
    for s, v in json.loads((HERE / "choices.json").read_text()).items():
        r = rows[shape(s)]
        assert "routes" not in r
        r["routes"] = {f"-1,{v['Y']}": v}
    return rows


def make(dest, rows=None, cases_to_check=CASES):
    if rows is None:
        rows = previous()
    needed = (
        {(shape("BBBBBAA"), 1, 7)}
        if any(s == "DCBBBAA" for s, *_ in cases_to_check)
        else set()
    )
    todo = set()
    cases = []
    for s, y, sign, extra in cases_to_check:
        t = shape(s)
        routes = []
        for op in (1, 2, 3):
            m = y - (op if op > 1 else 0)
            b = sign ^ int(op == 3)
            for u, r in sorted(rows.items(), key=lambda x: (sum(x[0]), x[0])):
                if sum(u) + op != sum(t) or m > sum(u) or not horizontal(u, t):
                    continue
                # Omitted last-step columns are not needed to witness full rank.
                if op == 1 and (
                    s in ("EEEB", "EEEAA")
                    or (s == "FEDAA" and code(u) != "FEDA")
                    or (s == "DCBBBAA" and code(u) == "DCBBAAA")
                ):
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
            b = sign ^ int(op == 3)
            h = r["stable"][m] if m % 2 == b else 0
            assert r["H"][m] == r["stable"][m] + 1
            assert r["opposite"][m] == int(m % 2 != b)
            if op == 1:
                assert r["proper_by_sign"][m][b] == h + 1
            todo.add((u, b, m))
            needed.add((u, b, m))
            routes.append([a, b, m, op, h, 1])
        cases.append((s, y, sign, len(extra), routes))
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
        via_product = int(key in needed and key == (shape("DBBBBAA"), 1, 9))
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
                    assert via_product and code(q) == "BBBBBAA" and cols == [0]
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
        for s, y, sign, extra, routes in cases:
            print(s, y, sign, extra, len(routes))
            for route in routes:
                print(*route)


if __name__ == "__main__":
    make(sys.argv[1])
