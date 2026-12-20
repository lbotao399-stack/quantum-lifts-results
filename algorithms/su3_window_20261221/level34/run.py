"""Rebuild both signed bounds, the product ranks and all native tables."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import replay  # noqa: E402
from replay import CXX, LIB, BASE, PY, call  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")
FLAGS = [CXX, "-std=c++17", "-O3", "-Wall"]


def build(work):
    replay.compile_tools(work)
    fast(work)
    products(work)


def fast(work):
    call(
        work,
        [
            *FLAGS,
            HERE / "endpoints.cpp",
            HERE / "bounds.cpp",
            "solve.o",
            "prefix.o",
            "slots.o",
            *LIB,
            "-o",
            "signed",
        ],
    )


def products(work):
    for name in ("supplement", "maps"):
        extra = [BASE / "differential.cpp"] if name == "maps" else []
        call(
            work,
            [
                *FLAGS,
                HERE / (name + ".cpp"),
                *extra,
                *(s + ".o" for s in "solve slots prefix tail products rank".split()),
                *LIB,
                "-o",
                name,
            ],
        )


def controls(work, d):
    for exe, out in (("bounds", "controls"), ("signed", "expanded-control")):
        call(d, [work / exe, "table", "DDD", "GDD", "FDCA"], out, CHECK="1")


def bounds(work, prime):
    d = work / str(prime)
    d.mkdir()
    call(d, [*PY, BASE / "tables.py", "SU3", 34, prime, 1, "table"])
    group = replay.shapes(d / "table", 34)
    assert len(group) == 92
    controls(work, d)
    call(d, [work / "bounds", "table", *group[:72]], "small")
    call(d, [work / "signed", "table", *group[72:]], "large")
    join(d)


def join(d):
    with (d / "ranks").open("wb") as out:
        for name in ("small", "large"):
            lines = (d / name).read_bytes().splitlines()
            assert not any(row.startswith((b"over ", b"memory ")) for row in lines)
            for line in lines:
                if line.startswith(b"row "):
                    out.write(line + b"\n")
    print("Signed rows", d.name, len((d / "ranks").read_text().splitlines()))


def images(work):
    replay.cartan(work, 34)
    d = work / "cart"
    with (d / "lower").open("w") as f:
        for line in (d / "routes").read_text().splitlines():
            row = json.loads(line)
            t = "".join(chr(n + 64) for n in row["t"])
            print(t, row["Y"], row["cartan"], file=f)
    call(d, [work / "maps", "table", "lower", "maps.txt"])
    for s in ("DBBBBAA", "CCBBBB"):
        call(d, [*PY, HERE / "relations.py", s], s + ".relations")
        print((d / (s + ".relations")).read_text().strip())
    d = work / "supp"
    d.mkdir()
    call(d, [*PY, HERE / "parents.py", "parents"])
    call(d, [work / "supplement", work / "251/table", "parents"], "result")
    print((d / "result").read_text().strip())


def pins():
    replay.pins()
    for path in sorted(
        [
            HERE.parent / "data/su3-33.json.gz",
            *(p for p in HERE.iterdir() if p.suffix in (".py", ".cpp", ".hpp")),
        ]
    ):
        print(
            sha256(path.read_bytes()).hexdigest(), path.relative_to(HERE.parent.parent)
        )


def receipt(work):
    for f in [
        "251/table",
        "239/table",
        "cart/lower",
        "cart/maps.txt",
        "supp/parents",
        "supp/result",
    ]:
        print(sha256((work / f).read_bytes()).hexdigest(), f)
    for d in ("251", "239"):
        for name in ("controls", "expanded-control", "ranks"):
            rows = sorted(
                line.split(" elapsed ")[0]
                for line in (work / d / name).read_text().splitlines()
                if line.startswith("row ")
            )
            print(
                sha256(("\n".join(rows) + "\n").encode()).hexdigest(),
                d,
                name,
                len(rows),
            )


def finish(work, write):
    receipt(work)
    call(work, [*PY, HERE / "census.py", work, *(["--write"] if write else [])])


if __name__ == "__main__":
    pins()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        build(work)
        bounds(work, 251)
        images(work)
        bounds(work, 239)
        finish(work, "--write" in sys.argv)
