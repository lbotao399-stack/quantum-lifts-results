"""Verify the full folding and level-29 ranks, or check the committed ledgers only."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json, os, subprocess, sys, shutil, resource

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "frontier_20261220"
OLD = HERE.parent / "su_windows_20261220"
FILES = "tables.py results.py unitary.py audit.py native_counts.py census.cpp prefix.cpp generated.cpp manifest.py".split()
SOURCES = "field slots tail differential products rank".split()
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
PY = [sys.executable, "-Bu"]
CXX = os.environ.get("CXX", "c++")


def stage(temp):
    sys.path.insert(0, str(temp))
    for s in FILES:
        shutil.copyfile(BASE / s, temp / s)
    shutil.copyfile(OLD / "review.py", temp / "review.py")
    shutil.copyfile(HERE / "four.py", temp / "four.py")
    shutil.copyfile(OLD / "data/su4.csv.gz", temp / "old.csv.gz")
    if (HERE / "data").is_dir():
        shutil.copytree(HERE / "data", temp / "data")
    else:
        (temp / "data").mkdir()
    subprocess.run(
        ["patch", "-s", "-p0", "-i", HERE / "level.patch"], check=True, cwd=temp
    )


def report():
    for f in [
        HERE / "run.py",
        HERE / "four.py",
        HERE / "level.patch",
        *(BASE / s for s in FILES),
        *(BASE / (s + ".cpp") for s in SOURCES),
        *(
            BASE / s
            for s in ("rank.hpp", "paths.hpp", "tail.hpp", "field.hpp", "census.hpp")
        ),
        *(
            OLD / s
            for s in (
                "characters.py",
                "review.py",
                "colour.py",
                "data/su4.csv.gz",
                "data/su4.json.gz",
            )
        ),
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(HERE.parent))


def rebuild(temp):
    flags = [CXX, "-std=c++17", "-Wall", "-O3", "-I", BASE]
    env = dict(
        os.environ,
        FRONT=str(BASE),
        LEVEL="29",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="2",
    )
    for s in ("PYTHONPATH", "PYTHONOPTIMIZE", "TIMINGS"):
        env.pop(s, None)
    subprocess.run(
        [
            *flags,
            "census.cpp",
            "prefix.cpp",
            "generated.cpp",
            *(BASE / (s + ".cpp") for s in SOURCES),
            *LIB,
            "-o",
            "census",
        ],
        check=True,
        cwd=temp,
        env=env,
    )
    paths = []
    for p in ("251", "239"):
        table = temp / ("a" + p)
        # The shared colour reachability bound is degree fifteen.
        subprocess.run(
            [*PY, temp / "tables.py", "SU4", "30", p, "1", table],
            cwd=temp,
            env=env,
            check=True,
        )
        print(table.name, sha256(table.read_bytes()).hexdigest())
        rows = temp / ("rows" + p)
        with TemporaryDirectory(dir=temp) as d, (temp / "log").open("w") as f:
            subprocess.run(
                [temp / "census", table, "filtered", rows],
                cwd=d,
                env=env,
                check=True,
                stdout=f,
            )
        print((temp / "log").read_text().splitlines()[-1])
        paths.append(rows)
    return paths


def produce(temp, paths, record):
    from results import diagrams, pack
    from unitary import write

    a, b = [diagrams(f, "SU4", 29, True, i == 1) for i, f in enumerate(paths)]
    assert a.keys() == b.keys() and len(a) == 358
    for t, r in a.items():
        assert all(r[k] == b[t][k] for k in r if k != "routes")
    old = json.load(gzip.open(OLD / "data/su4.json.gz"))
    for v in old:
        r = a[tuple(v["t"])]
        assert all(v[k] == r[k] for k in ("C", "H", "ranks", "stable", "products"))
    assert len(old) == 325
    print("earlier diagrams", len(old), "new diagrams", len(a) - len(old))
    for path in paths:
        body = path.read_bytes()
        print(len(body.splitlines()), sha256(body).hexdigest())
    f = temp / "data" / "su4-29-239.json"
    raw = (json.dumps(pack(b), separators=(",", ":"), sort_keys=True) + "\n").encode()
    if record:
        f.write_bytes(raw)
    assert f.read_bytes() == raw
    write("SU4", 29, list(a.values()), record)


def audit(temp):
    subprocess.run([sys.executable, "-BS", "audit.py", "SU4", "29"], cwd=temp, check=True)


def main():
    options = sys.argv[1:]
    assert options in ([], ["--record"], ["--audit"])
    with TemporaryDirectory() as folder:
        temp = Path(folder).resolve()
        stage(temp)
        if options != ["--audit"]:
            report()
            produce(temp, rebuild(temp), "--record" in options)
        audit(temp)
        if "--record" in options:
            shutil.copytree(temp / "data", HERE / "data", dirs_exist_ok=True)
    print("maximum child RSS", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
