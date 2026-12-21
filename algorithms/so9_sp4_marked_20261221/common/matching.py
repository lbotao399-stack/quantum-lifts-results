"""Compare two matching ideals after symmetrizing the letters on each circle."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from flint import nmod_mat
import gzip
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = HERE.parent / "ideal"
sys.path.insert(0, str(SRC))
import replay

FILES = dict(replay.INPUTS)
for family, file in zip("bc", ("so7", "sp3")):
    FILES[family] = ROOT / "so7_sp3_29_20261221/data" / (file + ".json.gz")


def table(work, family, diagram):
    script = SRC / "identities.py"
    args = []
    if family.islower():
        source = script.read_text()
        script = work / "three.py"
        script.write_text(
            source.replace("t[0] >= 10", "t[0] >= 8")
            .replace("5 <= t[0]", "4 <= t[0]")
            .replace("Path(__file__).resolve().parents[2]", "Path(sys.argv.pop(1))")
        )
        args.append(ROOT)
    degree = sum(ord(k) - 64 for k in diagram)
    keys = [f"{diagram}:{j}" for j in (degree - 2, degree - 1)]
    f = work / (family + diagram)
    if not f.exists():
        with f.open("w") as out:
            replay.command(work, sys.executable, "-B", script, *args, family.upper(), *keys, stdout=out)
        print("input", family, diagram, sha256(f.read_bytes()).hexdigest())
    return f


def project(work, p, family, diagram):
    f = table(work, family, diagram)
    rows = json.load(gzip.open(FILES[family]))
    r = next(v for v in rows if "".join(chr(64 + i) for i in v["t"]) == diagram)
    n = {"FEE": 36, "FDCA": 112, "FFCA": 4}[diagram]
    with TemporaryDirectory(dir=work) as folder:
        out = replay.command(
            folder, work / "circles", f, str(p), diagram, str(n),
            stdout=subprocess.PIPE
        ).stdout
        seen = []
        for line in out.splitlines():
            tag = line.partition(" cpu ")[0]
            v = tag.split()
            if v[0] == "space":
                assert v[1] == diagram and int(v[3]) == r["relations"][int(v[2])]
                seen.append(int(v[2]))
            elif v[0] == "projection":
                assert seen == [sum(r["t"]) - 2, sum(r["t"]) - 1]
                assert v[1] == diagram and int(v[3]) == r["ideal_out"][seen[0]]
                print(p, family, *[r["relations"][i] for i in seen], tag)
            elif v[0] == "projection-rank":
                assert int(v[2]) == (106 if diagram == "FDCA" else min(30, n))
        body = (Path(folder) / "coordinates").read_bytes()
        a = {}
        for line in body.decode().splitlines():
            k, *z = line.split()
            assert k not in a and len(z) == n
            a[k] = list(map(int, z))
        print(p, family, diagram, len(a), "rows", sha256(body).hexdigest())
        return a


def pivots(A):
    B, n = A.rref()
    return [next(j for j in range(B.ncols()) if B[i, j]) for i in range(n)]


def compare(p, title, a, b, expected, control=False):
    n, m = len(next(iter(a.values()))), len(next(iter(b.values())))
    keys = sorted(a.keys() | b.keys())
    left = [a.get(k, [0] * n) for k in keys]
    right = [b.get(k, [0] * m) for k in keys]
    rows = [x + y for x, y in zip(left, right)]
    A = nmod_mat(rows, p)
    ranks = nmod_mat(left, p).rank(), nmod_mat(right, p).rank(), A.rank()
    assert ranks == expected
    I, J = pivots(A.transpose()), pivots(A)
    minor = nmod_mat([[rows[i][j] for j in J] for i in I], p)
    det = int(minor.det())
    assert det and len(I) == len(J) == expected[-1]
    print(p, title, len(rows), "rows ranks", *ranks, "minor", det)
    print("rows", *I)
    print("cols", *J)
    if control:
        flipped = nmod_mat(
            [x + [(-1)**k.count(".") * c for c in y] for k,x,y in zip(keys,left,right)], p
        )
        print("omit one minus per symplectic circle", flipped.rank())
        assert flipped.rank() == 57


def run(work):
    replay.manifest()
    for f in (HERE / "circles.cpp", Path(__file__), FILES["b"], FILES["c"]):
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    replay.compile_in(work, [])
    (work / "project.hpp").write_text(
        (SRC / "probe.cpp").read_text().split("void probe(")[0]
    )
    replay.command(
        work, replay.CXX, "-std=c++20", "-O3", "-I", replay.FRONT,
        "-I", SRC, "-I", work, HERE / "circles.cpp", replay.FRONT / "field.cpp",
        *replay.LIB, "-o", "circles"
    )
    for p in (251, 239):
        b, c = (project(work, p, g, "FEE") for g in "BC")
        compare(p, "FEE", b, c, (30, 30, 31), True)
        b, c = (project(work, p, g, "FDCA") for g in "bc")
        compare(p, "FDCA", b, c, (106, 106, 107))
        u, v = (project(work, p, g, "FFCA") for g in "BC")
        compare(p, "SO7 and SO9 derivative", b, u, (106, 4, 106))
        compare(p, "Sp3 and Sp4 derivative", c, v, (106, 4, 106))
        compare(p, "SO7 and Sp4 derivative", b, v, (106, 4, 107))
    print("SIGNED CIRCLE TESTS PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
