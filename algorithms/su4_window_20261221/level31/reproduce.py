"""Recompute $SU(4)$ signed ranks, the DBBBBA class and the FDDA test."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import os, sys, subprocess, shutil, time, resource

HERE = Path(__file__).resolve().parent
ALG = HERE.parent.parent
SU3 = ALG / "su3_window_20261221"
THREE = ALG / "so7_sp3_window_20261221"
DATA = HERE / "data"
OLDER = HERE.parent / "level30"
sys.path.insert(0, str(HERE.parent))
import run as old

BASE = old.BASE
ENV = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="2",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    CACHE_MIB="12700",
    STREAM="15500",
    KEEP="800",
)
for key in "PYTHONPATH PYTHONOPTIMIZE LEVEL TIMINGS CHECK DETAIL PROFILE SIGN_ONLY POS NEG LAST_Y".split():
    ENV.pop(key, None)
PY = [sys.executable, "-Bu"]


def call(d, cmd, path=None):
    with open(path or os.devnull, "wb") as f:
        subprocess.run(
            list(map(str, cmd)), cwd=d, env=ENV, check=True, stdout=f if path else None
        )


def digest(f):
    print(sha256(f.read_bytes()).hexdigest(), f.name)


def edit(f, a, b):
    s = f.read_text()
    assert s.count(a) == 1
    f.write_text(s.replace(a, b))


def apply(d, f):
    call(d, ["patch", "-s", "-p0", "-i", f])


def build(d, name, files):
    call(d, [old.CXX, "-O3", "-std=c++20", "-I", BASE, *files, *old.LIB, "-o", name])


def sources():
    return [
        BASE / (n + ".cpp")
        for n in ("field", "slots", "tail", "differential", "products", "rank")
    ]


def products(d):
    w = (THREE / "weyl.py").read_text()
    w = w[: w.index("    from compare import")]
    w = w.replace("Path(__file__).resolve().parent.parent", "Path(sys.argv[2])")
    w += '    c.LIMIT["A"] = 32\n    make(list(c.diagrams("A")),int(sys.argv[1]))\n'
    (d / "weights.py").write_text(w)
    shutil.copyfile(THREE / "diagonal.cpp", d / "cart.cpp")
    apply(d, OLDER / "cart.patch")
    for name in ["primary.py", "images.cpp", "relations.py", "operators.cpp"]:
        shutil.copyfile(OLDER / name, d / name)
    apply(d, HERE / "extra.patch")
    shutil.copyfile(OLDER / "data/cartan.txt", d / "cartan.txt")
    # Reuse the seminormal exchange and commutator actions alone.
    s = (SU3 / "level35/relations.py").read_text()
    body = s[s.index("def wt(") : s.index("def run()")].replace(
        "j in (2, 3) for j in key[n:]", "j in (2, 3, 4) for j in key[n:]"
    )
    assert "j in (2, 3, 4) for j in key[n:]" in body
    (d / "op.py").write_text(
        "from collections import defaultdict\nfrom functools import cache\nimport numpy as np\nfrom flint import nmod_mat\n"
        + body
    )
    for f in [
        "cart.cpp",
        "op.py",
        "operators.cpp",
        "weights.py",
        "relations.py",
        "primary.py",
        "cartan.txt",
    ]:
        digest(d / f)
    for n, f in [("cart", "cart.cpp"), ("operators", "operators.cpp")]:
        build(d, n, [f, BASE / "prefix.cpp", *sources()])
    call(d, [*PY, "primary.py"], d / "subset")
    digest(d / "subset")
    for p in (251, 239):
        folder = d / str(p)
        folder.mkdir()
        table = folder / "table"
        call(d, [*PY, "weights.py", p, ALG], table)
        digest(table)
        call(folder, [d / "cart", table], folder / "cartan")
        assert (folder / "cartan").read_bytes() == (d / "cartan.txt").read_bytes()
        target = d / ("op" + str(p))
        call(folder, [d / "operators", table, d / "subset", target])
        digest(target)
        call(d, [*PY, "relations.py", p])


def signed(d, mode):
    old.stage(d)
    shutil.copyfile(BASE / "prefix.cpp", d / "bounded.cpp")
    apply(d, OLDER / "bounded.patch")
    digest(d / "bounded.cpp")
    if mode == "generators":
        for name in ("images.cpp", "primary.py"):
            shutil.copyfile(OLDER / name, d / name)
        apply(d, HERE / "extra.patch")
        digest(d / "images.cpp")
        build(d, "images", ["images.cpp", "bounded.cpp", *sources()])
    elif mode in ("columns", "parents"):
        for f in ("rank.cpp", "rank.hpp", "census.hpp"):
            shutil.copyfile(BASE / f, d / f)
        for source, stop in [
            ("sp2_window_20261221/frames.patch", "results.py"),
            ("sp2_window_20261221/level32/stripes.patch", "native_counts.py"),
        ]:
            s = (ALG / source).read_text()
            piece = d / "step.patch"
            piece.write_text(s[s.index("--- rank.cpp") : s.index("--- " + stop)])
            apply(d, piece)
        digest(d / "rank.cpp")
        digest(d / "generated.cpp")
        shutil.copyfile(HERE / "columns.cpp", d / "columns.cpp")
        build(d, "images", ["columns.cpp", "bounded.cpp", "rank.cpp", *sources()[:-1]])
    else:
        for f in (
            SU3 / "level34/endpoints.cpp",
            SU3 / "level34/bounds.cpp",
            BASE / "field.cpp",
            SU3 / "solve.cpp",
        ):
            shutil.copyfile(f, d / f.name)
        apply(d, SU3 / "level35/panels.patch")
        (d / "field.cpp").rename(d / "signed.cpp")
        apply(d, SU3 / "level36/reduce.patch")
        edit(d / "bounds.cpp", "fold && unitary == 3", "fold && unitary == 4")
        for k in ["bounds.cpp", "endpoints.cpp", "signed.cpp", "solve.cpp"]:
            digest(d / k)
        call(
            d,
            [
                old.CXX,
                "-O3",
                "-std=c++17",
                "-I",
                SU3 / "level35",
                "-I",
                SU3 / "level34",
                "-I",
                BASE,
                "bounds.cpp",
                "endpoints.cpp",
                "bounded.cpp",
                BASE / "slots.cpp",
                *old.LIB,
                "-o",
                "signed",
            ],
        )
    for p in (251, 239):
        table = d / ("table" + str(p))
        call(d, [*PY, "tables.py", "SU4", 32, p, 1, table])
        digest(table)
        if mode in ("columns", "parents", "generators"):
            with TemporaryDirectory(dir=d) as wd:
                paths = ["factors", "witness"] if mode == "generators" else ["fdda"]
                inputs = [DATA / f"{a}-{p}.txt" for a in paths]
                for f in inputs:
                    digest(f)
                call(
                    wd,
                    [
                        d / "images",
                        table,
                        *inputs,
                        *(["skip"] if mode == "parents" else []),
                    ],
                )
                if mode == "columns":
                    result = Path(wd) / "certificate"
                    assert (
                        result.read_bytes() == (DATA / f"routes-{p}.txt").read_bytes()
                    )
                    digest(result)
        else:
            records = {}
            for line in (DATA / f"ranks-{p}.txt").read_text().splitlines():
                _, s, b, *_ = line.split()
                records[s, b] = line
            assert len(records) == 84
            tags = sorted({s for s, b in records})
            if mode == "smoke":
                tags = ["DBBBBA"]
            for s in tags:
                with TemporaryDirectory(dir=d) as wd:
                    f = Path(wd) / "run"
                    call(wd, [d / "signed", table, s], f)
                    lines = [
                        line.split(" elapsed ")[0]
                        for line in f.read_text().splitlines()
                        if line.startswith("row ")
                    ]
                    assert lines == [records[s, b] for b in ("0", "1")]
                    print("matched", p, s, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    (mode,) = sys.argv[1:]
    assert mode in ("products", "columns", "smoke", "signed", "generators", "parents")
    for f in (
        Path(__file__),
        OLDER / "cart.patch",
        OLDER / "bounded.patch",
        HERE / "columns.cpp",
        HERE / "extra.patch",
        *sources(),
    ):
        digest(f)
    with TemporaryDirectory(suffix=".nosync") as td:
        d = Path(td).resolve()
        if mode == "products":
            products(d)
        else:
            signed(d, mode)
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    print("passed", mode, "CPU", r.ru_utime + r.ru_stime, "RSS", r.ru_maxrss)
