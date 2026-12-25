"""Recompute signed SU(5) maps and the diagonal image in fresh directories."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import os, sys, subprocess, shutil, resource

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
BASE = ALG / "frontier_20261220"
RAW = ALG / "su_windows_20261220"
FOUR = ALG / "su4_window_20261221/level30"
THREE = ALG / "su3_window_20261221"
DATA = HERE / "data"
sys.path.insert(0, str(FOUR))
import replay as prev

env = dict(prev.ENV, FRONT=str(BASE), FRAME_MIB="1050")
for k in ("FASTDIR", "SPILL", "VERIFY"):
    env.pop(k, None)
PY = [sys.executable, "-Bu"]


def call(d, cmd, path=None):
    with open(path or os.devnull, "wb") as f:
        subprocess.run(
            list(map(str, cmd)), cwd=d, env=env, check=True, stdout=f if path else None
        )


def digest(path):
    print(sha256(path.read_bytes()).hexdigest(), path.name, flush=True)


def diagonal(d, cap):
    for f in [
        HERE / "permutations.py",
        HERE / "cart.cpp",
        BASE / "prefix.cpp",
        *prev.sources(),
    ]:
        digest(f)
    prev.build(d, "cart", [HERE / "cart.cpp", BASE / "prefix.cpp", *prev.sources()])
    for p in (251, 239):
        table = d / ("diag" + str(p))
        call(d, [*PY, HERE / "permutations.py", p, cap], table)
        digest(table)
        with TemporaryDirectory(dir=d) as wd:
            f = Path(wd) / "result"
            call(wd, [d / "cart", table], f)
            assert f.read_bytes() == (DATA / "cartan.txt").read_bytes()
            digest(f)
            print("all diagonal rows matched", p)


def signed(d, mode, selected):
    for f in [
        BASE / "tables.py",
        RAW / "colour.py",
        THREE / "level34/endpoints.cpp",
        THREE / "level34/bounds.cpp",
        BASE / "field.cpp",
        THREE / "solve.cpp",
    ]:
        shutil.copyfile(f, d / f.name)
    shutil.copyfile(BASE / "prefix.cpp", d / "bounded.cpp")
    prev.apply(d, HERE / "fold.patch")
    prev.apply(d, FOUR / "bounded.patch")
    prev.apply(d, THREE / "level35/panels.patch")
    (d / "field.cpp").rename(d / "signed.cpp")
    prev.apply(d, THREE / "level36/reduce.patch")
    prev.edit(d / "bounds.cpp", "fold && unitary == 3", "fold && unitary == 5")
    if mode == "signed":
        prev.apply(d, HERE / "terminal.patch")
    for k in (
        "bounds.cpp",
        "signed.cpp",
        "solve.cpp",
        "endpoints.cpp",
        "bounded.cpp",
        "colour.py",
        "tables.py",
    ):
        digest(d / k)
    call(
        d,
        [
            prev.old.CXX,
            "-O3",
            "-std=c++17",
            "-I",
            THREE / "level35",
            "-I",
            THREE / "level34",
            "-I",
            BASE,
            "bounds.cpp",
            "endpoints.cpp",
            "bounded.cpp",
            BASE / "slots.cpp",
            *prev.old.LIB,
            "-o",
            "signed",
        ],
    )
    for p in (251, 239):
        table = d / ("m28-" + str(p))
        call(d, [*PY, "tables.py", "SU5", 28, p, 1, table])
        digest(table)
        records = {}
        for line in (DATA / f"ranks-{p}.txt").read_text().splitlines():
            _, s, b, *_ = line.split()
            records[s, b] = line
        tags = sorted({s for s, b in records})
        if mode == "smoke":
            tags = ["C", "E", "DAA", "CCB", "DCA", "EBA", "FBB"]
        if selected:
            assert mode == "signed" and set(selected) <= set(tags)
            tags = selected
        with TemporaryDirectory(dir=d) as wd:
            f = Path(wd) / "run"
            for s in tags:
                call(wd, [d / "signed", table, s], f)
                rows = [
                    u.split(" elapsed ")[0]
                    for u in f.read_text().splitlines()
                    if u.startswith("row ")
                ]
                assert rows == [records[s, b] for b in ("0", "1")], s
        print("matched", p, len(tags), "diagrams, both signs", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    mode, *selected = sys.argv[1:]
    assert mode in ("cartan", "smoke", "signed")
    assert not selected or mode == "signed"
    import json

    cap = json.loads((DATA / "levels.json").read_text())["cap"]
    for f in [
        Path(__file__),
        RAW / "characters.py",
        HERE / "fold.patch",
        HERE / "terminal.patch",
        FOUR / "replay.py",
    ]:
        digest(f)
    with TemporaryDirectory(suffix=".nosync") as tmp:
        if mode == "cartan":
            diagonal(Path(tmp), cap)
        else:
            signed(Path(tmp), mode, selected)
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    print("passed", mode, "CPU", r.ru_utime + r.ru_stime, "RSS", r.ru_maxrss)
