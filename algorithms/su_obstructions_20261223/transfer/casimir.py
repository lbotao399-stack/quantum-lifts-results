"""Quadratic Casimir labels in signed path order."""

import os
import sys
from pathlib import Path


def label(w, n):
    h = sum(
        (a + 2) * b * min(i, j) * (n - max(i, j))
        for i, a in enumerate(w, 1)
        for j, b in enumerate(w, 1)
    )
    assert h % 2 == 0
    return h // 2


def cas(d, n):
    os.environ["WINDOW_COLOURS"] = str(n)
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "su_windows_20261220"))
    import colour as b

    data = (d / "table").read_text()
    degree, p, fold, N, nodes = map(int, data.splitlines()[0].split())
    assert N == n and p == 251 and fold
    dist = {b.I: 0}
    for k in range(degree // 2):
        for x, h in list(dist.items()):
            if h == k:
                for y, r in b.moves(x, 1):
                    dist.setdefault(y, h + 1)
    labels = [
        label(x, n)
        for x in sorted(dist, key=lambda z: (dist[z], z))
        if x >= x[::-1]
        for i in range(1 + (x == x[::-1]))
    ]
    assert len(labels) == nodes and labels[2:4] == [n * n, n * n], (
        labels[:5],
        len(labels),
        nodes,
    )
    (d / "casimir").write_text("".join(str(k) + "\n" for k in labels))
    print("Casimir", n, len(labels), labels[2])


if __name__ == "__main__":
    cas(Path(sys.argv[1]), int(sys.argv[2]))
