"""Rebuild the negative-sign singlet first map, including the two incoming ranks."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
WIN = HERE.parent / "su3_window_20261221"
sys.path.insert(0, str(WIN))
from replay import BASE, CXX, LIB, PY, call  # noqa: E402
from window import shape, vertical  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def seeds():
    with gzip.open(WIN / "data/su3-33.json.gz", "rt") as f:
        rows = {tuple(row["t"]): row for row in json.load(f)}
    for start, end, y in (("FEE", "FFF", 11), ("EDDB", "EEEB", 10)):
        t = shape(start)
        assert vertical(t, shape(end))
        x = rows[t]
        assert (x["H"][y], x["opposite"][y], x["stable"][y]) == (
            (1, 0, 1) if y == 11 else (26, 1, 25)
        )
        for i, u in enumerate(t):
            if i + 1 < len(t) and u == t[i + 1]:
                continue
            v = rows[t[:i] + (u - 1,) + t[i + 1 :]]
            assert v["H"][y] == (v["stable"][y] if y == 10 else 0)
        print("Vertical strip", start, end, "length", y)


def casimir():
    sys.path.insert(0, str(BASE))
    import tables

    tables.setup("SU3", 36, 251)
    b = tables.b
    dist = {b.I: 0}
    for i in range(9):
        for u, d in list(dist.items()):
            if d == i:
                for v, _ in b.step(u):
                    dist.setdefault(v, i + 1)
    values = []
    for x, y in sorted(dist, key=lambda t: (dist[t], t)):
        if x >= y:
            q = x * x + x * y + y * y + 3 * (x + y)
            values.extend([q] * (1 + (x == y)))
    assert len(values) == 40
    return "".join(f"{v}\n" for v in values)


def arrays(d, p):
    def read(label, rows, cols):
        raw = (d / (label + ".bin")).read_bytes()
        print(p, label, rows, cols, sha256(raw).hexdigest())
        a = np.frombuffer(raw, dtype=np.int8).astype(np.int64).reshape(rows, cols)
        assert abs(a).max() <= p // 2
        return a

    X = read("source", 4785, 2)
    assert not X[4532:].any() and not X[2747:, 0].any() and X[2747:, 1].any()
    V = read("image", 63895, 2)
    parts = [read("terms" + str(i), 63895, 5) for i in (0, 1)]
    for i, a in enumerate(parts):
        assert not ((a.sum(axis=1) - V[:, i]) % p).any()
    if p == 251:
        D = read("dual", 63895, 25)
        seen = D.T @ V % p
        assert tuple(seen[2]) == (1, 198)
        assert not ((seen[:, 1] + 53 * seen[:, 0]) % p).any()
        for i, a in enumerate(parts):
            row = (D[:, 2] @ a % p).tolist()
            assert sum(row) % p == seen[2, i]
            print("Dual 6992 pieces", i, row, "total", seen[2, i])


def run(d):
    seeds()
    call(d, [*PY, HERE / "components.py"])
    call(
        d,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            "-I",
            BASE,
            HERE / "check.cpp",
            WIN / "solve.cpp",
            BASE / "prefix.cpp",
            BASE / "tail.cpp",
            BASE / "rank.cpp",
            *LIB,
            "-o",
            "check",
        ],
    )
    (d / "cas").write_text(casimir())
    for p in (251, 239):
        w = d / str(p)
        w.mkdir()
        call(w, [*PY, BASE / "tables.py", "SU3", 36, p, 1, "table"])
        print("Table", p, sha256((w / "table").read_bytes()).hexdigest())
        call(w, [d / "check", "table", d / "cas"])
        arrays(w, p)


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        run(Path(temp))
