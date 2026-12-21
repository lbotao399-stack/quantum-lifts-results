"""Classical Sp(2) through 32, with disk-backed Schur complements."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json, shutil, sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import run


def prepare(work):
    run.ENV["MAX_J"] = "32"
    run.stage(work)
    for name in ["stripes.patch", "rebuild.py"]:
        f = HERE / name
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(run.HERE.parent))
    run.call(work, "patch", "-s", "-p0", "-i", HERE / "stripes.patch")
    for name in ("rank.cpp", "native_counts.py"):
        print(name, sha256((work / name).read_bytes()).hexdigest())
    for name in ("sp2-32-summary.json", "sp2-32.json.gz", "sp2-32.csv.gz"):
        shutil.copy(HERE / "data" / name, work / "data" / name)


def check(a, b):
    assert len(a) == len(b) == 542 and a.keys() == b.keys()
    for t, row in a.items():
        assert row.keys() == b[t].keys()
        for key, value in row.items():
            if key != "routes":
                assert value == b[t][key], (t, key)
    print("542 diagrams agree in every length, including incoming and outgoing ranks")


def verify(work, audit):
    prepare(work)
    run.call(work, *run.PY, "-S", "native_counts.py", "32")
    if audit:
        return
    from results import diagrams
    from manifest import save

    run.programs(work)
    saved = {
        tuple(v["t"]): v for v in json.load(gzip.open(work / "data/sp2-32.json.gz"))
    }
    for p in ("251", "239"):
        table = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", table)
        print(table.name, sha256(table.read_bytes()).hexdigest())
        log = work / ("rows" + p)
        with TemporaryDirectory(dir=work) as d:
            run.call(d, work / "census", table, "filtered", log)
        print(log.name, sha256(log.read_bytes()).hexdigest())
        result = diagrams(log, "Sp2", 32, False, False)
        check(result, saved)
        if p == "251":
            save("Sp2", 32, list(result.values()), False)
    print("TWO FULL SP(2) LEVEL 32 REBUILDS PASSED")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--audit"]):
        raise ValueError()
    with TemporaryDirectory() as temp:
        verify(Path(temp).resolve(), bool(sys.argv[1:]))
