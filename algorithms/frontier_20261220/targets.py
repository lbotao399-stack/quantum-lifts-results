"""Check all nonstable sources, all legal orders and every positive target."""

from pathlib import Path
from tempfile import TemporaryDirectory
from run import call, compile_all, ROOT, UNITS, CXX, LIBS
import gzip
import hashlib
import json
import sys


def shapes(t):
    return "".join(chr(64 + i) for i in t)


def targets():
    rows = {
        tuple(r["t"]): r
        for r in json.loads(gzip.decompress((ROOT / "data/su3-32.json.gz").read_bytes()))
    }
    assert len(rows) == 542
    seen = 0
    todo = {}
    for t, a in rows.items():
        for y, h in enumerate(a["H"]):
            if h == a["stable"][y]:
                continue
            assert h == a["stable"][y] + 1
            seen += 1
            b = (y + a["opposite"][y]) % 2
            for r in range(1, t[2] - 1):
                v = tuple(m - r for m in t[:3]) + t[3:] + (2,) * r
                k = y + 1 - r
                z = rows[v]
                n = z["C"][k][b]
                lo = z["rank_by_sign"][k - 1][b] if k else 0
                hi = z["rank_by_sign"][k][b]
                q = n - lo - hi
                print(shapes(t), y, (-1) ** b, r, shapes(v), k, n, lo, hi, q)
                if q:
                    assert q == z["H"][k] == z["stable"][k]
                    todo[v, k] = q
    assert seen == 15 and sorted(todo.values()) == [18, 28, 58, 96]
    return todo


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for name in ("targets.py", "data/su3-32.json.gz"):
        print(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), name)
    todo = targets()
    with TemporaryDirectory(suffix=".nosync") as folder:
        d = Path(folder).resolve()
        compile_all(d)
        call(
            [CXX, "-std=c++17", "-O3", "-Wall", ROOT / "cartan.cpp",
             *(u + ".o" for u in UNITS if u != "census"), *LIBS, "-o", "cartan"],
            d,
        )
        call(
            [sys.executable, "-B", "-u", ROOT / "cartan.py", "tables",
             *sorted({shapes(t) for t, k in todo})],
            d,
        )
        call([d / "cartan", "tables"], d)
        raw = (d / "routes").read_bytes()
        print("SHA256 of Cartan parents", hashlib.sha256(raw).hexdigest())
        for a in map(json.loads, raw.splitlines()):
            key = tuple(a["t"]), a["Y"]
            if key in todo:
                n = todo.pop(key)
                assert n == len(a["parents"]) == a["cartan"]
                print(key, "Cartan rank", n)
        assert not todo
    print("ALL POSSIBLE PAGES PASSED")


if __name__ == "__main__":
    main()
