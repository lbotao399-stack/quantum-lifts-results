"""Recompute the level-36 signed ranks, images and physical tables."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import shutil
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import replay
from replay import BASE, CXX, LIB, PY, call
from level34 import run as earlier
from level35 import run as previous
from level36 import relations

if not __debug__:
    raise RuntimeError("enable assertions")

# Expand every row in these prefixes to strengthen the sampled lower bound.
FULL = [("HGC", 0, 12)]


def combined(work):
    d = work / "combined"
    d.mkdir()
    for name in "rank.hpp rank.cpp census.hpp generated.cpp products.cpp".split():
        shutil.copyfile(BASE / name, d / name)
    for (
        name
    ) in "endpoints.hpp endpoints.cpp bounds.cpp split.cpp supplement.cpp".split():
        shutil.copyfile(earlier.HERE / name, d / name)
    call(d, ["patch", "-p0", "-i", HERE / "sign.patch"])
    call(
        d,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            "-I",
            earlier.HERE,
            "-I",
            BASE,
            "supplement.cpp",
            "rank.cpp",
            "products.cpp",
            "endpoints.cpp",
            *(work / (s + ".o") for s in ("solve", "slots", "prefix")),
            *LIB,
            "-o",
            work / "combined-products",
        ],
    )


def build(work):
    previous.build(work)
    call(work, ["patch", "-p0", "-i", HERE / "reduce.patch"])
    call(
        work,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            "-I",
            previous.HERE,
            "-I",
            earlier.HERE,
            "-I",
            BASE,
            "bounds.cpp",
            "endpoints.cpp",
            "prefix.o",
            "slots.o",
            *LIB,
            "-o",
            "signed",
        ],
    )
    combined(work)


def bounds(work, p):
    d = work / str(p)
    d.mkdir()
    table = d / "table"
    call(d, [*PY, BASE / "tables.py", "SU3", 36, p, 1, "table"])
    group = replay.shapes(table, 36)
    assert len(group) == len(set(group)) == 118
    earlier.controls(work, d)
    previous.signed(work, d, table, group)
    rows = {
        (line.split()[1].decode(), int(line.split()[2])): line
        for line in (d / "ranks").read_bytes().splitlines()
    }
    assert len(rows) == 236
    for s, b, y in FULL:
        both = [rows[s, i] for i in (0, 1)]
        with TemporaryDirectory(dir=d) as tmp:
            previous.complete_prefix(work, Path(tmp), table, s, both, b, y)
        rows[s, b] = both[b]
        print("Strengthened", both[b].decode(), flush=True)
    (d / "ranks").write_bytes(b"".join(rows[k] + b"\n" for k in sorted(rows)))


def images(work):
    replay.cartan(work, 36)
    d = work / "cart"
    relations.lower(d)
    call(d, [work / "maps", "table", "lower", "maps.txt"])
    for s in relations.CASES:
        call(d, [*PY, HERE / "relations.py", s], s + ".relations")
        print((d / (s + ".relations")).read_text().strip(), flush=True)
    d = work / "supp"
    d.mkdir()
    call(d, [*PY, HERE / "parent_columns.py", "parents"])
    call(d, [work / "combined-products", work / "251/table", "parents"], "result")
    print((d / "result").read_text().strip(), flush=True)


def pins():
    previous.pins()
    for p in sorted(
        [
            previous.HERE / "data/su3-35.json.gz",
            *(p for p in HERE.iterdir() if p.suffix in (".py", ".json", ".patch")),
            *(
                BASE.parent / "su3_d1_20261221" / name
                for name in ("README.md", "receipt.txt")
            ),
        ]
    ):
        print(sha256(p.read_bytes()).hexdigest(), p.relative_to(BASE.parent))


def finish(work, write):
    earlier.receipt(work)
    call(work, [*PY, HERE / "check.py", work, *(["--write"] if write else [])])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scratch", type=Path, help="parent of an empty temporary directory"
    )
    parser.add_argument(
        "--write", action="store_true", help="regenerate the published data"
    )
    args = parser.parse_args()
    pins()
    with TemporaryDirectory(dir=args.scratch) as tmp:
        work = Path(tmp).resolve()
        build(work)
        bounds(work, 251)
        images(work)
        bounds(work, 239)
        finish(work, args.write)
