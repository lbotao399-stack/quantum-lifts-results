"""Two full finite-colour passes, a dense check and an independent weight expansion."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import json, os, shutil, subprocess, sys, resource

HERE = Path(__file__).resolve().parent
F = HERE.parent / "frontier_20261220"
G = HERE.parent / "g2_d2_20261219"
A = HERE.parent / "su_windows_20261220"
SOURCES = "census prefix generated rank".split()
LINK = [F / (s + ".cpp") for s in "field slots tail differential products".split()]
PARTS = (
    [F / (s + ".cpp") for s in SOURCES]
    + [
        F / k
        for k in (
            "tables.py",
            "rank.hpp",
            "census.hpp",
            "manifest.py",
            "results.py",
            "native_counts.py",
        )
    ]
    + [G / "colour.py", G / "characters.py"]
)
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
ENV = dict(
    os.environ,
    MAX_J="31",
    FRONT=str(F),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="2",
)
for k in ("PYTHONOPTIMIZE", "PYTHONPATH", "TIMINGS"):
    ENV.pop(k, None)
PY = [sys.executable, "-Bu"]
FOCUS = "DCC CBBB CCCAA CBBBB DCCAA DCCB EDD ECBB FDC".split()
CXX = os.environ.get("CXX", "c++")


def call(work, *args, **kw):
    return subprocess.run(args, check=True, cwd=work, env=ENV, text=True, **kw)


def stage(work):
    for f in [
        HERE / "run.py",
        HERE / "frames.patch",
        HERE / "harmonic.cpp",
        *PARTS,
        *LINK,
        A / "review.py",
        A / "characters.py",
        F / "paths.hpp",
        F / "field.hpp",
        F / "tail.hpp",
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(HERE.parent))
    for f in PARTS:
        shutil.copy(f, work / f.name)
    call(work, "patch", "-s", "-p0", "-i", HERE / "frames.patch")
    if (HERE / "data").is_dir():
        shutil.copytree(HERE / "data", work / "data")
    sys.path.insert(0, str(work))


def programs(work):
    common = [CXX, "-std=c++17", "-Wall", "-O3", "-I", work, "-I", F]
    for f in [*SOURCES, *LINK]:
        src = f if isinstance(f, Path) else f + ".cpp"
        call(work, *common, "-c", src)
    files = [i + ".o" for i in SOURCES] + [f.stem + ".o" for f in LINK]
    call(work, CXX, *files, *LIB, "-o", "census")
    call(
        work,
        *common,
        HERE / "harmonic.cpp",
        *[f for f in files if f not in ("census.o", "generated.o")],
        *LIB,
        "-o",
        "harmonic",
    )


def solve(work, p, focus=False):
    table = work / ("s" + p)
    call(work, *PY, "tables.py", "Sp2", "36", p, "0", table)
    print(table.name, sha256(table.read_bytes()).hexdigest())
    with TemporaryDirectory(dir=work) as tmp:
        result = call(tmp, work / "harmonic", table, stdout=subprocess.PIPE)
    tests = []
    for row in result.stdout.splitlines():
        print(row)
        if row.startswith("DCC "):
            v = row.split()
            assert v[6:10] == ["incoming", "103", "projected", "1"]
            tests.append((int(v[1]), int(v[-1])))
    assert tests == ([(0, -104), (1, -70)] if p == "251" else [(0, 62), (1, 110)])
    paths = []
    modes = ["dense"] if focus else ["filtered", "dense"]
    for m in modes:
        rows = work / (m + p)
        with TemporaryDirectory(dir=work) as tmp, (work / "out").open("w") as f:
            call(
                tmp,
                work / "census",
                table,
                m,
                rows,
                *(FOCUS if m == "dense" else ()),
                stdout=f,
            )
        print((work / "out").read_text().splitlines()[-1])
        print(m, p, sha256(rows.read_bytes()).hexdigest())
        paths.append(rows)
    return paths


def compare_dense(path, primary):
    count = 0
    for line in path.read_bytes().splitlines():
        r = json.loads(line)
        t, y = tuple(r["t"]), r["Y"]
        x = primary[t]
        assert (r["C"], r["H"], r["rank"], r["stable"]) == (
            x["C"][y],
            x["H"][y],
            x["ranks"][y],
            x["stable"][y],
        )
        count += 1
    assert count == sum(
        sum(t) + 1
        for t in primary
        if any(
            len(t) <= len(s) and all(i <= ord(c) - 64 for i, c in zip(t, s))
            for s in FOCUS
        )
    )
    print("dense comparison", count, "lengths")


def check(tables):
    assert len(tables) == 2
    a, b = tables
    assert len(a) == len(b) == 466 and a.keys() == b.keys()
    for t, q in a.items():
        for k, v in q.items():
            if k != "routes":
                assert b[t][k] == v, (t, k, v, b[t][k])
    print(
        "cochain, split, cohomology, stable and product ranks agree on",
        len(a),
        "diagrams",
    )


def main(work, mode):
    stage(work)
    if mode != "--audit":
        programs(work)
        from results import diagrams
        from manifest import save

        tables = []
        for p in ("251", "239"):
            paths = solve(work, p, mode == "--dense")
            if mode == "--dense":
                import gzip

                a = {
                    tuple(x["t"]): x
                    for x in json.load(gzip.open(work / "data/sp2-31.json.gz"))
                }
            else:
                a = diagrams(paths[0], "Sp2", 31, False, False)
                tables.append(a)
            compare_dense(paths[-1], a)
        if mode != "--dense":
            check(tables)
            save("Sp2", 31, list(tables[0].values()), mode == "--record")
    call(work, *PY, "-S", "native_counts.py", "31")
    if mode == "--record":
        shutil.copytree(work / "data", HERE / "data", dirs_exist_ok=True)
    print("maximum child RSS", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--dense"],
        ["--audit"],
    ):
        raise ValueError()
    with TemporaryDirectory() as temp:
        main(Path(temp).resolve(), sys.argv[1] if len(sys.argv) > 1 else "")
