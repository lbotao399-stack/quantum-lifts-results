"""Reconstruct the necessary earlier basis columns in the original signed frames."""

from pathlib import Path
from contextlib import redirect_stdout
from collections import defaultdict
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from window import code, shape, loadbase  # noqa: E402

# Target diagram, length and the one additional seven- or ten-letter
# parent used for a proper product beyond the stable image, if present.
CASES = [
    ("DBBBBAA", 9, "BBBBBAA"),
    ("CCBBBB", 9, "CBBBBA"),
    ("IDD", 12, "GDD"),
    ("EEDB", 11, None),
    ("FDDAA", 11, None),
]


def horizontal(t, u):
    return len(t) <= len(u) and all(
        x >= y >= z for x, y, z in zip(u, t + (0,) * len(u), u[1:] + (0,))
    )


def make(dest):
    rows = loadbase()
    needed = defaultdict(int)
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
                h = r["stable"][m] if m % 2 == b else 0
                if h:
                    todo.add((u, b, m))
                    routes.append([code(u), b, m, op, 0, h])
        if extra:
            u = shape(extra)
            assert horizontal(u, t) and sum(u) + 2 == sum(t)
            h = rows[u]["stable"][y - 2] if y % 2 else 0
            assert rows[u]["H"][y - 2] == rows[u]["stable"][y - 2] + 1
            assert rows[u]["opposite"][y - 2] == int(y % 2 == 0)
            todo.add((u, 1, y - 2))
            needed[u, 1, y - 2] = 1
            routes.append([extra, 1, y - 2, 2, h, 1])
        cases.append((s, y, int(bool(extra)), routes))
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
        if top:
            assert u["basic"] == h and not needed[key]
        else:
            for q, i, m, k, f, cols in u.get("parents", []):
                cols = cols[: h - taken]
                if not cols:
                    continue
                q = tuple(q)
                assert f == 0 and max(cols) < rows[q]["stable"][m] and i == m % 2
                assert k in (1, 2, 3) and sum(q) + k == sum(t) and horizontal(q, t)
                assert m + (k if k > 1 else 0) == y and b == (i ^ int(k == 3))
                todo.add((q, i, m))
                routes.append([code(q), i, m, k, len(cols), *cols])
                taken += len(cols)
            assert taken == h
        column = u["complement"] if needed[key] else []
        if column:
            assert sum(len(c) for _, c in column) == r["C"][y][b]
        layers[key] = (h, top, routes, column)

    with Path(dest).open("w") as f, redirect_stdout(f):
        print(len(layers))
        for (t, b, y), (h, top, routes, column) in sorted(
            layers.items(), key=lambda v: (sum(v[0][0]), v[0])
        ):
            print(code(t), b, y, h, 0, top, len(routes), len(column))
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
