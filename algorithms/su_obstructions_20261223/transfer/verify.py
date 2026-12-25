"""Signed rank, transfer and integration tests on the four negative triplets."""

import argparse
import gzip
import re
import shutil
import subprocess
import sys
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from primaries.verify import BASE, CXX, LIB, PY, WINDOW, shape, tables  # noqa: E402
from replay import ENV  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def run(d, cmd, log=None, **overrides):
    settings = ENV.copy()
    for k in "SIZES SU_RUNS TEMP COLD SIGN_ONLY THRESH AUGMENT FRAME_MIB LAST_Y RANK_ONLY EXTRA COLUMNS IMAGES CHECK ALLROWS SKIP_CONTROL DETAIL PROFILE CHUNK SLAB STREAM KEEP".split():
        settings.pop(k, None)
    settings.update({k: str(v) for k, v in overrides.items()})
    print(*cmd, flush=True)
    if log is None:
        subprocess.run(cmd, cwd=d, check=True, env=settings)
        return
    with (d / log).open("w") as f:
        subprocess.run(cmd, cwd=d, check=True, stdout=f, env=settings)
    return (d / log).read_text()


def build(d, executables=("first", "transfer", "kernel")):
    for source in [
        WINDOW / "level34/endpoints.cpp",
        WINDOW / "level34/bounds.cpp",
        BASE / "field.cpp",
        WINDOW / "solve.cpp",
        WINDOW / "level35/arm.inc",
        BASE / "paths.hpp",
        BASE / "prefix.cpp",
        BASE / "slots.cpp",
    ]:
        shutil.copyfile(source, d / source.name)
    run(d, ["patch", "-p0", "-i", WINDOW / "level35/panels.patch"])
    (d / "field.cpp").rename(d / "signed.cpp")
    for ext in ("cpp", "inc", "hpp"):
        for f in HERE.glob("*." + ext):
            shutil.copyfile(f, d / f.name)
    if {"parents", "words", "ancestor", "lower", "igg", "mixtures"} & set(executables):
        raw = (BASE / "products.cpp").read_text()
        assert raw.count('#include "tail.hpp"') == 1
        (d / "products.cpp").write_text(
            raw.replace('#include "tail.hpp"', '#include "endpoints.hpp"')
        )
        shutil.copyfile(HERE.parent / "singlet/repack.hpp", d / "repack.hpp")
    for exe in executables:
        run(
            d,
            [
                CXX,
                "-std=c++20",
                "-O3",
                "-ffp-contract=off",
                "-o",
                exe,
                exe + ".cpp",
                "memo.cpp",
                "prefix.cpp",
                *(["slots.cpp"] if exe == "kernel" else []),
                *LIB,
            ],
        )
    return d


def table(d):
    base = tables.setup

    def setup(*a):
        base(*a)
        names = (
            "CCCBBBB DDDBBAA DDDBBB EEEBAA FEEBB FFFAA HDDBB GFFB IEEB HGG JFF".split()
        )
        allrows = sorted(
            set().union(*(tables.c.shapes(shape(s)) for s in names)),
            key=lambda t: (sum(t), t),
        )
        assert len(allrows) == 672
        tables.c.diagrams = lambda _: allrows

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 44, 251, 1, d / "table")
    finally:
        tables.setup = base
    b = tables.b
    dist = {b.I: 0}
    for i in range(11):
        for u, h in list(dist.items()):
            if h == i:
                for v, _ in b.step(u):
                    dist.setdefault(v, i + 1)
    with (d / "casimir").open("w") as f:
        for x, y in sorted(dist, key=lambda t: (dist[t], t)):
            if x >= y:
                for _ in range(1 + int(x == y)):
                    print(x * x + x * y + y * y + 3 * (x + y), file=f)
    for file, expected in (
        ("table", "155e33e6e0218e98436b8434e0475f76cb4ad0b08ba47cdf0d231e917dfaaee1"),
        ("casimir", "87f90e12d7e3391e5f3f65818827ac1fedf56f2f0d66e6183045a5f018edb4b6"),
    ):
        digest = sha256((d / file).read_bytes()).hexdigest()
        print(file, digest)
        assert digest == expected
    data = HERE.parent / "quadratic/data/HGG.cycles.gz"
    (d / "HGG.cycles").write_bytes(gzip.decompress(data.read_bytes()))


def check(d):
    (d / "frames").mkdir()
    v = run(
        d,
        [*PY, HERE / "dimensions.py", "table", "GFFB", "1", "5", "14", "sizes"],
        "dimensions.log",
    )
    print(v.splitlines()[-1])
    small = run(d, ["./transfer"], "test.log")
    assert "total 495462" in small
    print(small.splitlines()[-1])
    opts = dict(
        SIZES=d / "sizes",
        SU_RUNS=d / "frames",
        THRESH=520,
        PROFILE=1,
        DETAIL=1,
        FRAME_MIB=150,
        STREAM=10500,
        CHUNK=2112,
        KEEP=600,
        SLAB=224,
        SIGN_ONLY=1,
    )
    v = run(d, ["./first"], "first.log", **opts)
    print(v.splitlines()[-1])
    assert "four source cycles and first images closed" in v
    columns = (d / "first.bin").read_bytes()
    hashes = [sha256(columns[i::4]).hexdigest() for i in range(4)]
    print("first", *hashes)
    assert hashes == [
        "51436bf841833c62f511aba988908d7162a379af6d901028f35895f5d32d519d",
        "b6c2749c825e4da33679c7a8e75d7f1208f22eecaae9a6454603d8a29e630fa3",
        "d516428523c0009318562febd25daf6ed9e230f29dc2630007c84a0b19eacca4",
        "cd1a4079e1b50304f1b9ff76a538eeede22092fd069981e1fc449bb3880ea36f",
    ]
    v = run(
        d, ["./transfer", "GFFB", "1", "13", "0", "4"], "image.log", IMAGES=1, **opts
    )
    assert "combined 2347957 x 8" in v
    fast = {
        **opts,
        "STREAM": 8400,
        "CHUNK": 1472,
        "KEEP": 420,
        "SLAB": 320,
        "THRESH": 770,
    }
    cmd = ["./kernel", "table", "GFFB"]
    v = run(d, cmd, "lower.log", LAST_Y=11, **fast)
    values = [
        tuple(map(int, m))
        for m in re.findall(r"^component (\d+) (\d+) (\d+) ", v, re.M)
    ]
    print("lower", values)
    assert values == [(i, 0, 0) for i in range(7)] + [
        (7, 40, 0),
        (8, 1663, 0),
        (9, 22387, 0),
        (10, 136799, 0),
        (11, 468854, 34),
    ]
    v = run(
        d,
        cmd,
        "upper.log",
        LAST_Y=12,
        AUGMENT=12,
        COLUMNS=8,
        EXTRA="augmented.bin",
        **opts,
    )
    assert "total 468854 + rank 986650 + free 19 = 1455515 + 8" in v
    assert "verified on all 2347957 rows" in v
    rows = [
        list(map(int, line.split(":")[1].split()))
        for line in v.splitlines()
        if line.startswith("image ")
    ]
    assert len(rows) == 8 and all(len(t) == 19 for t in rows)
    assert not any(rows[2]) and not any(rows[3]) and nmod_mat(rows, 251).rank() == 6
    print("relations", len(rows), len(rows[0]), "projection rank", 6, "zero rows", 3, 4)
    print(v.splitlines()[-1])
    v = run(d, ["./transfer", "GFFB", "1", "12", "19", "8"], "move.log", **opts)
    assert "closed 2347957 * 13" in v
    print(v.splitlines()[-1])
    (d / "piv.GFFB.1.11").rename(d / "plain.11")
    v = run(
        d,
        cmd,
        "test11.log",
        RANK_ONLY=1,
        LAST_Y=11,
        AUGMENT=11,
        COLUMNS=13,
        EXTRA="translated.bin",
        **fast,
    )
    assert "total 136799 + rank 468867 + free 34 = 605687 + 13" in v
    assert "relations 34 from 0 of 13" in v
    print(*v.splitlines()[-2:], sep="\n")
    print("first rank 2, two translated survivors")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, help="save the replay in a new directory")
    args = parser.parse_args()
    if args.work:
        d = args.work.resolve()
        d.mkdir()
        table(d)
        check(build(d))
    else:
        with TemporaryDirectory() as tmp:
            d = Path(tmp).resolve()
            table(d)
            check(build(d))


if __name__ == "__main__":
    main()
