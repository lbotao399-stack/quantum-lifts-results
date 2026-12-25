"""Run after ../run.py. Accepts the path to the same scratch directory."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys
import os
import shutil
import subprocess
from flint import fmpq as Q, fmpq_mat as M
from candidate import emit, terms, ROOT
from fierz import wick

HERE = Path(__file__).resolve().parent


def build(src, wd):
    for f in ["adjoint", "metric", "strings"]:
        shutil.copyfile(src / f, wd / f)
    subprocess.run(
        [sys.executable, "-B", HERE.parent / "rbuild.py"], cwd=wd, check=True
    )
    s = (wd / "ingest.hpp").read_text()
    for old, new in [
        ("assert(n == (degree(t) == 15 ? 25025 : 42));", "assert(n==5005);"),
        ("if (n == 42)\n      swap(start[7], start[8]);", "swap(start[10],start[11]);"),
        ('seed ? "seed" : "source"', '"literal"'),
        (
            "assert(n == (l.size() == 3 ? 71588 : 16616));",
            "assert(n==(l.size()==4?1794:l.size()==3?2724:562));",
        ),
    ]:
        assert s.count(old) == 1, old
        s = s.replace(old, new)
    (wd / "ingest.hpp").write_text(s)
    lines = (src / "anchors.txt").read_text().splitlines()
    i = lines.index("EBBBB 9 28 10 18 61")
    (wd / "partners").write_text("\n".join(lines[i + 1 : i + 19]) + "\n")
    default = "/opt/homebrew" if sys.platform == "darwin" else "/usr"
    prefix = Path(os.getenv("GMP_PREFIX", default))
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-I.",
            "-I" + str(prefix / "include"),
            "-L" + str(prefix / "lib"),
            HERE / "partner.cpp",
            *libs,
            "-lgmpxx",
            "-lgmp",
            "-o",
            "partner",
        ],
        cwd=wd,
        check=True,
    )


def compare(src, wd):
    data = json.loads(gzip.decompress((src / "EBBBB9.json.gz").read_bytes()))
    x = [Q(t) for t in (wd / "partner.cross").read_text().splitlines()]
    assert len(x) == 1 + 3743 + 18 and x[0] == 5171748864
    with open(src / "EBBBB9.rows") as f:
        assert list(map(int, next(f).split())) == [3683, 2174, 10, 18]
        assert list(map(int, next(f).split())) == data["pivots"]
        n = 2174 + 18
        g = M(n, n)
        for i, line in enumerate(f):
            r = iter(line.split())
            for j, a in zip(r, r, strict=True):
                g[i, int(j)] = g[int(j), i] = Q(a)
    v = M(n, 1, [x[1 + i] for i in data["pivots"]] + x[-18:])
    c = g.solve(v, algorithm="dixon")
    assert g * c == v and (c.transpose() * v)[0, 0] == 216 * x[0]
    co = M(8, 1, c.entries()[-8:])
    h = M([[Q(j) for j in r] for r in data["gram"]])
    assert co and any(co.entries())
    z = (co.transpose() * h * co)[0, 0]
    assert 0 < z <= x[0]
    print("partner", list(map(str, co.entries())), "harmonic norm", str(z)[:80])
    return dict(
        raw=str(x[0]),
        coefficients=list(map(str, c.entries())),
        harmonic_norm=str(z),
        cross_sha256=sha256((wd / "partner.cross").read_bytes()).hexdigest(),
        literal_sha256=sha256((wd / "literal").read_bytes()).hexdigest(),
    )


def main():
    assert len(sys.argv) in (2, 3)
    src = Path(sys.argv[1]).resolve() / "rational"
    wd = src.parent / "comparison"
    wd.mkdir()
    os.chdir(wd)
    subprocess.run([sys.executable, "-B", ROOT / "replay.py"], check=True)
    emit(terms())
    assert wick() == 5171748864
    build(src, wd)
    subprocess.run([wd / "partner"], check=True)
    out = compare(src, wd)
    data = (json.dumps(out, sort_keys=True, indent=1) + "\n").encode()
    dest = HERE / "result.json"
    if sys.argv[2:] == ["--record"]:
        dest.write_bytes(data)
    assert data == dest.read_bytes()
    print("matched partner", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
