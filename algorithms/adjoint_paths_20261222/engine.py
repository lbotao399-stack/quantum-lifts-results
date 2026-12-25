"""Rebuild the Taylor census in fresh temporary storage, with optional subdiagrams."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json, os, platform, shutil, subprocess, sys

here = Path(__file__).resolve().parent
front = here.parent / "frontier_20261220"
if not __debug__:
    raise RuntimeError("enable assertions")
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="2",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
env.pop("TRACE_ONLY", None)
py = [sys.executable, "-B"]


def run(d, cmd, **kw):
    subprocess.run(list(map(str, cmd)), cwd=d, env=kw.pop("env", env), check=True, **kw)


def digest(p):
    print(sha256(p.read_bytes()).hexdigest(), p.name, flush=True)


def build(d, arrow=None):
    for ext in ("cpp", "hpp"):
        for f in front.glob("*." + ext):
            shutil.copyfile(f, d / f.name)
    run(d, ["patch", "-s", "-p0", "-i", here / "path.patch"])
    cc = os.environ.get("CXX", "c++")
    lib = (
        ["-framework", "Accelerate"]
        if platform.system() == "Darwin"
        else ["-lopenblas"]
    )
    inc = [cc, "-std=c++17", "-O3", "-ffp-contract=off", "-fno-strict-aliasing", "-I."]
    names = (
        "field prefix tail rank differential products slots generated census".split()
    )
    for s in names:
        digest(d / (s + ".cpp"))
        run(d, inc + ["-c", s + ".cpp"])
    run(d, [cc, *[s + ".o" for s in names], *lib, "-o", "census"])
    if arrow:
        for f in ["first.cpp", "fan.patch"]:
            shutil.copyfile(arrow / f, d / f)
            digest(d / f)
        shutil.copyfile(here.parent / "g2_window_20261221/fan.hpp", d / "fan.hpp")
        run(d, ["patch", "-s", "-p0", "-i", "fan.patch"])
        run(d, inc + ["first.cpp", *[s + ".o" for s in names[:5]], *lib, "-o", "first"])


def tables(d, kind, p, cap, sign=False):
    name = d / ("signed" if sign else "unsigned")
    cmd = [here / "d4.py", kind, cap, p, 1] if sign else [here / "table.py", cap]
    run(d, [*py, *cmd, name], env=dict(env, PRIME=str(p), ROOTS=kind))
    digest(name)
    return name


def ordered(rows):
    return sorted(rows, key=lambda v: (sum(v["t"]), v["t"], -v["sign"], v["Y"]))


def store(path, rows, write):
    raw = "".join(
        json.dumps(v, separators=(",", ":")) + "\n" for v in ordered(rows)
    ).encode()
    if write:
        assert not path.exists()
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest(), path.name, len(rows), "multiplicities", flush=True)


def read(path):
    return list(map(json.loads, gzip.decompress(path.read_bytes()).splitlines()))


def census(d, folder, table, kind, p, cap, targets=(), trace=False, save=False):
    flags = dict(env, LEVEL=str(cap), ROOTS=kind)
    if trace:
        flags["TRACE_ONLY"] = "1"
    with TemporaryDirectory(dir=d) as tmp:
        data = Path(tmp)
        with (d / "report").open("w") as log:
            run(
                data,
                [d / "census", table, "filtered", "rows", *targets],
                env=flags,
                stdout=log,
            )
        line = (d / "report").read_text().splitlines()[-1]
        assert line.startswith("PASS ")
        print(line, flush=True)
        rows = list(map(json.loads, (data / "rows").read_text().splitlines()))
        path = folder / (
            "data/" + ("trace" if trace else "rows") + "-" + str(p) + ".jsonl.gz"
        )
        if targets:
            expected = [
                r
                for r in read(path)
                if any(
                    len(r["t"]) <= len(s)
                    and all(i <= ord(c) - 64 for i, c in zip(r["t"], s))
                    for s in targets
                )
            ]
            assert ordered(rows) == expected
            print("All selected rows and parent routes agree", len(rows), flush=True)
        else:
            store(path, rows, save)
