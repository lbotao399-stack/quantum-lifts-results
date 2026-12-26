"""Generate all 35 universal one-hook relations from lower symplectic ones."""

from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import struct
import subprocess
import sys

from flint import nmod_mat

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[2]
sys.path.insert(0, str(ALG / "so9_sp4_marked_20261221/planes"))
import replay as base  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def build(d):
    # Generate rows with at most one double on all subshapes of IBBBB.
    source = (base.HERE / "assembly.py").read_text()
    source = (
        source[: source.index("tags = ")]
        + 'tags = ["IBBBB"]\n'
        + source[source.index("seq = {p for") :]
    )
    for file, raw, changes in [
        (
            "assembly.py",
            source,
            [
                ("Path(__file__).resolve().parents[2]", "Path(sys.argv.pop(1))"),
                ("in (4, 7)", "in (4, 8)"),
                ("min(14,", "min(16,"),
            ],
        ),
        (
            "planes.cpp",
            (base.HERE / "planes.cpp").read_text(),
            [
                ("unitary == 7", "unitary == 8"),
                ("unitary != 7", "unitary != 8"),
                ("y <= 14", "y <= 16"),
                ("n - y <= 2", "n - y <= 1"),
            ],
        ),
    ]:
        for old, new in changes:
            assert raw.count(old) == 1
            raw = raw.replace(old, new)
        (d / file).write_text(raw)
    subprocess.run(
        [
            base.CXX,
            "-std=c++20",
            "-O3",
            "-I",
            base.FRONT,
            "-I",
            base.HERE,
            "planes.cpp",
            *base.SOURCES,
            *base.LIB,
            "-o",
            "planes",
        ],
        cwd=d,
        check=True,
    )


def table(d, p):
    root = d / str(p)
    root.mkdir()
    for name in ("pick", "source", "r8", "r4"):
        (root / name).mkdir()
    for r in ("8", "4"):
        with (root / ("w" + r)).open("w") as out:
            subprocess.run(
                [sys.executable, "-B", d / "assembly.py", ALG, r, str(p)],
                cwd=root,
                check=True,
                stdout=out,
            )
        with (root / ("l" + r)).open("w") as out:
            subprocess.run(
                [d / "planes", "../w" + r], cwd=root / ("r" + r), stdout=out, check=True
            )
    return root


def proof(d, p):
    def read(f):
        v = (d / f).read_bytes()
        n, m = struct.unpack("ii", v[:8])
        return nmod_mat(n, m, list(memoryview(v)[8:].cast("b")), p)

    def col(A, b):
        return nmod_mat(
            A.nrows(), len(b), [A[i, j] for i in range(A.nrows()) for j in b], p
        )

    def hor(n, R):
        return nmod_mat(
            n,
            sum(r.ncols() for r in R),
            [r[i, j] for i in range(n) for r in R for j in range(r.ncols())],
            p,
        )

    tab = {
        "".join(chr(i + 64) for i in x["t"]): x
        for x in json.load(
            gzip.open(ALG / "so9_odd_20261222/symplectic/data/sp4.json.gz")
        )
    }
    done = {}
    fresh = {}
    for s in (d / "l8").read_text().splitlines():
        t, y, _, _, k, *_ = s.split()
        k = int(k)
        y = int(y)
        if not k:
            continue
        tag = t + "-" + str(y)
        Z = read("r8/" + tag)
        W = read("r4/" + tag)
        picks = list(map(int, (d / "pick" / tag).read_text().split()))
        U = col(W, picks)
        assert col(Z, picks).rank() == k and U.rank() == W.nrows()
        if t in tab:
            assert tab[t]["stable"][y] == k
        deficit = k - W.nrows()
        if not deficit:
            done[t, y] = nmod_mat(k, 0, p)
            continue
        if t in tab and tab[t]["stable_image"][y] == W.nrows():
            R, n = U.nullspace()
            assert n == deficit
            done[t, y] = col(R, range(n))
            continue
        offset = 0
        parts = []
        for line in (d / "source" / tag).read_text().splitlines():
            a, b, h = line.split()
            assert int(h) in (1, 2, 4, 6, 8)
            R = done[a, int(b)]
            if R.ncols():
                columns = range(offset, offset + R.nrows())
                assert not col(W, columns) * R
                parts.append(col(Z, columns) * R)
            offset += R.nrows()
        assert offset + (len(t) == 1 and ord(t) - 64 == y) == Z.ncols()
        Q = hor(k, parts)
        done[t, y] = col(Z, picks).solve(Q)
        assert not U * done[t, y]
        fresh[t, y] = Q.rank()
        assert fresh[t, y] == k == deficit
        print(p, t, y, "propagated", Q.rank(), "of", k)
    assert fresh == {("HBBBB", 16): 11, ("IBBBA", 16): 8, ("IBBBB", 16): 35}


def check():
    with TemporaryDirectory() as w:
        d = Path(w).resolve()
        build(d)
        for p in (251, 239):
            proof(table(d, p), p)


if __name__ == "__main__":
    check()
