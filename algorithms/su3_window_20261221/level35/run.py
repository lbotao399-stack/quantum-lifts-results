"""Replay the signed bounds, relations, augmentations and native tables at 35."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re
import shutil
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import replay
from replay import BASE, CXX, LIB, PY, call
from level34 import run as earlier

if not __debug__:
    raise RuntimeError("enable assertions")
for key in ("STREAM", "CHUNK", "KEEP", "THRESH", "POS", "NEG", "SIGN_ONLY", "LAST_Y"):
    replay.ENV.pop(key, None)


def panels(work):
    # Apply the implementation delta only to disposable copies.
    for source in (
        earlier.HERE / "endpoints.cpp",
        earlier.HERE / "bounds.cpp",
        BASE / "field.cpp",
        HERE.parent / "solve.cpp",
    ):
        shutil.copyfile(source, work / source.name)
    call(work, ["patch", "-p0", "-i", HERE / "panels.patch"])
    (work / "field.cpp").rename(work / "signed.cpp")
    call(
        work,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            "-I",
            HERE,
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


def build(work):
    replay.compile_tools(work)
    panels(work)
    earlier.products(work)


def strengthen(line, extra):
    # Both profiles are certified rank lower bounds. Recover each
    # cochain dimension before taking their termwise maximum.
    w = line.split()
    z = extra.split()
    assert w[:3] == z[:3] and w[0] == b"row"
    a = list(map(int, w[3 : w.index(b"elapsed")]))
    b = list(map(int, z[3 : z.index(b"elapsed")]))
    assert len(b) <= len(a) and len(a) % 2 == len(b) % 2 == 0

    def dims(x):
        return [x[i] + x[i + 1] + (x[i - 2] if i else 0) for i in range(0, len(x), 2)]

    full = dims(a)
    assert full[: len(b) // 2] == dims(b)
    for i in range(0, len(b), 2):
        a[i] = max(a[i], b[i])
    for i, n in enumerate(full):
        a[2 * i + 1] = n - a[2 * i] - (a[2 * i - 2] if i else 0)
    assert min(a) >= 0
    return b" ".join(w[:3] + [str(x).encode() for x in a] + w[w.index(b"elapsed") :])


def complete_prefix(work, path, table, s, rows, b, y):
    call(
        path,
        [work / "signed", table, s],
        "allrows",
        ALLROWS="1",
        CHECK="1",
        SIGN_ONLY=str(b),
        LAST_Y=str(y),
    )
    (extra,) = [
        v for v in (path / "allrows").read_bytes().splitlines() if v.startswith(b"row ")
    ]
    assert extra.split().index(b"elapsed") == 3 + 2 * (y + 1)
    print("Full prefix", extra.decode(), flush=True)
    rows[b] = strengthen(rows[b], extra)


def signed(work, d, table, group):
    opts = dict(STREAM="16384", KEEP="350")
    with (d / "ranks").open("wb") as dst:
        for s in group:
            assert re.fullmatch("[A-Z]+", s)
            with TemporaryDirectory(dir=d) as directory:
                path = Path(directory)
                call(path, [work / "signed", table, s], "result", **opts)
                lines = (path / "result").read_bytes().splitlines()
                assert not any(v.startswith((b"over ", b"memory ")) for v in lines)
                rows = [v for v in lines if v.startswith(b"row ")]
                assert len(rows) == 2
                if s == "HECA":
                    complete_prefix(work, path, table, s, rows, 0, 10)
                for line in rows:
                    dst.write(line + b"\n")
                    print(line.decode(), flush=True)


def bounds(work, p):
    d = work / str(p)
    d.mkdir()
    call(d, [*PY, BASE / "tables.py", "SU3", 35, p, 1, "table"])
    group = replay.shapes(d / "table", 35)
    assert len(group) == 67
    earlier.controls(work, d)
    signed(work, d, d / "table", group)


def images(work):
    replay.cartan(work, 35)
    d = work / "cart"
    with (d / "lower").open("w") as f:
        for line in (d / "routes").read_text().splitlines():
            r = json.loads(line)
            print("".join(chr(n + 64) for n in r["t"]), r["Y"], r["cartan"], file=f)
    call(d, [work / "maps", "table", "lower", "maps.txt"])
    for s in ("CBBBBAAA", "DCCBBA"):
        call(d, [*PY, HERE / "relations.py", s], s + ".relations")
        print((d / (s + ".relations")).read_text().strip())
    d = work / "supp"
    d.mkdir()
    call(d, [*PY, HERE / "parents.py", "parents"])
    call(d, [work / "supplement", work / "251/table", "parents"], "result")
    print((d / "result").read_text().strip())


def pins():
    earlier.pins()
    for path in sorted(
        [
            earlier.HERE / "data/su3-34.json.gz",
            *(
                v
                for v in HERE.iterdir()
                if v.suffix in (".py", ".inc", ".json", ".patch")
            ),
        ]
    ):
        print(
            sha256(path.read_bytes()).hexdigest(), path.relative_to(HERE.parent.parent)
        )


def finish(work, write):
    earlier.receipt(work)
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
