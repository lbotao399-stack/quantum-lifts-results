"""Cartan test by scalar projections of the full cycle space."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json
from rebuild import HERE, run, prepare


def check(work):
    prepare(work)
    run.programs(work)
    for path in (HERE / "restriction.py", HERE / "restriction.cpp"):
        print(sha256(path.read_bytes()).hexdigest(), path.relative_to(run.HERE.parent))
    run.call(
        work,
        run.CXX,
        "-std=c++17",
        "-Wall",
        "-O3",
        "-I",
        work,
        "-I",
        run.F,
        HERE / "restriction.cpp",
        "prefix.o",
        "rank.o",
        *[f.stem + ".o" for f in run.LINK],
        *run.LIB,
        "-o",
        "restriction",
    )
    from results import diagrams

    allrows = {
        tuple(v["t"]): v for v in json.load(gzip.open(work / "data/sp2-32.json.gz"))
    }
    cartan = {
        (s, int(y)): int(k)
        for s, y, n, k in (
            l.split() for l in (HERE / "data/cartan.txt").read_text().splitlines()
        )
    }
    for t, row in allrows.items():
        if t and len(t) <= 2 and sum(t) in (8, 10):
            name = "".join(chr(i + 64) for i in t)
            assert row["H"][-1] == cartan.get((name, sum(t)), 0)
    tags = ["ECBBB", "DCCBB", "CCCAA", "CBBBB", "DCC"]
    for p in ("251", "239"):
        tab = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", tab)
        print(p, sha256(tab.read_bytes()).hexdigest())
        with TemporaryDirectory(dir=work) as tmp:
            log = work / ("rows" + p)
            with (work / "progress").open("w") as f:
                run.call(tmp, work / "census", tab, "filtered", log, *tags, stdout=f)
            rows = diagrams(log, "Sp2", 32, False, False)
            for t, row in rows.items():
                for key, v in row.items():
                    if key != "routes":
                        assert allrows[t][key] == v
            print(
                (work / "progress").read_text().splitlines()[-1],
                sha256(log.read_bytes()).hexdigest(),
            )
            run.call(tmp, work / "restriction", tab)
    print("CARTAN PROJECTIONS OF COMPLETE BASES PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as tmp:
        check(Path(tmp).resolve())
