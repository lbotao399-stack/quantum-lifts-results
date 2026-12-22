"""Relative positions of the two saturated lattices after state pairing."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import csv, gzip, json, sys

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
from rebuild import HERE, run, prepare
import first


def verify(work):
    prepare(work)
    first.casimirs(work)
    for f in (
        Path(__file__),
        D / "count.py",
        D / "columns.cpp",
        HERE / "first32.cpp",
        run.HERE / "boundary/pair.hpp",
        run.HERE / "first.py",
        HERE / "data/orders.csv",
        HERE / "data/sp2-32.json.gz",
    ):
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(run.HERE.parent))
    rows = {
        "".join(chr(64 + j) for j in v["t"]): v
        for v in json.load(gzip.open(HERE / "data/sp2-32.json.gz"))
    }
    order = []
    for v in csv.DictReader((HERE / "data/orders.csv").open()):
        if v["order"] != "1":
            continue
        s = v["source"]
        y = int(v["length"])
        n = int(v["target_H"])
        # A difference of two defining-trace kernels vanishes on the Cartan.
        bound = min(n, int(v["leading"]) - int(v["diagonal"]))
        assert bound >= 0
        order.append((s, y, rows[s]["ranks"][y - 1], n, bound))
    order.sort(key=lambda a: (sum(rows[a[0]]["t"]), a[1], a[0]))
    assert len(order) == 69 and sum(v[-2] for v in order) == 152
    assert [(s, y, n, b) for s, y, _, n, b in order if b < n] == [
        ("FFD", 12, 1, 0),
        ("HDD", 12, 2, 0),
    ]
    assert sum(v[-1] for v in order) == 149
    with (work / "cases").open("w") as f:
        for v in order:
            print(*v, file=f)
    run.call(work, *run.PY, D / "count.py", work / "cases")
    h = (HERE / "first32.cpp").read_text()
    (work / "maps.hpp").write_text(h[: h.index("void inspect(")])
    f = work / "rank.cpp"
    s = f.read_text()
    start = "  for (int j = 0; j < k; j++)\n    out.at(labels[j].first)[labels[j].second][j] = 1;"
    assert s.count(start) == 1
    s = s.replace(
        start,
        """  if(k && labels.front().second < 0){
    // Deterministic free entries. No probability is used in accepting a minor.
    uint32_t z=5489;
    for(auto &[w,m]:out)
      for(auto &a:m.buf){
         z=z*1664525u+1013904223u;
         a=centre(int(z>>8));
      }
  }else{
"""
        + start
        + "\n  }",
    )
    f.write_text(s)
    print("rank.cpp with dense seeds", sha256(f.read_bytes()).hexdigest())
    run.call(
        work,
        run.CXX,
        "-std=c++17",
        "-Wall",
        "-O3",
        "-I",
        work,
        "-I",
        HERE,
        "-I",
        run.F,
        D / "columns.cpp",
        "prefix.cpp",
        "rank.cpp",
        *[f for f in run.LINK if f.name != "slots.cpp"],
        *run.LIB,
        "-o",
        "columns",
    )
    for p in ("251", "239"):
        tab = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", tab)
        print(p, sha256(tab.read_bytes()).hexdigest())
        with TemporaryDirectory(dir=work) as tmp:
            run.call(tmp, work / "columns", tab, work / "cas", work / "cases")
    print("LATTICE PROJECTIONS THROUGH 32 PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as td:
        verify(Path(td).resolve())
