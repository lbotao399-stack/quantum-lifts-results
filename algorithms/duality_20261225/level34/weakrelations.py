"""Generation tests for all unrestricted extra physical product inputs."""

from contextlib import chdir, redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys
from data34 import ALG, MARKED, diagram, level
import relations34 as r

GOALS = {
    "DDCBB-12": 10,
    "ECCBB-12": 16,
    "FDDB-12": 12,
    "GDCB-12": 23,
    "GDCAA-12": 45,
    "HCCAA-12": 31,
    "GDCB-14": 160,
    "HCCB-14": 93,
    "FFE-14": 28,
    "GEE-14": 63,
}
# Restrict the undotted tests at 32 and the dotted tests at 34 to the listed parents.
CURRENTS = {
    "FEE-14": ("EEC", "FEB"),
    "GED-14": ("GDB",),
    "GDCB-14": ("GDB",),
    "HCCB-14": ("HCB", "FCBB"),
}


def test(d, p):
    with chdir(d):
        r.P = p
        done, diag = r.build(4, GOALS, CURRENTS)
        for tag, h in GOALS.items():
            s, y = tag.split("-")
            t = diagram(s)
            assert level(t) == 34
            assert done[t, int(y)].ncols() == h
            for v in Path("source", tag).read_text().splitlines():
                q, m, op = v.split()
                if op in ("3", "-1") and q not in CURRENTS.get(tag, ()):
                    continue
                assert level(diagram(q)) <= 32


def main():
    for k in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[k] = "1"
    with TemporaryDirectory(suffix=".nosync") as tmp:
        w = Path(tmp).resolve()
        with redirect_stdout(StringIO()):
            r.previous.sources(w)
        tags = sorted({"HDAA"} | {a.split("-")[0] for a in GOALS})
        f = w / "assembly.py"
        f.write_text(r.previous.replace(f.read_text(), '["FECB","GFD"]', repr(tags)))
        stage = r.stage
        call = r.previous.call
        call(
            w,
            stage.CXX,
            "-std=c++20",
            "-O3",
            "-I",
            stage.FRONT,
            "-I",
            MARKED / "planes",
            "planes.cpp",
            *stage.SOURCES,
            *stage.LIB,
            "-o",
            "planes",
        )
        for p in (251, 239):
            d = w / str(p)
            for z in ("r7", "r4", "source", "pick"):
                (d / z).mkdir(parents=True)
            for n in ("7", "4"):
                with (d / ("w" + n)).open("w") as out:
                    call(
                        d,
                        sys.executable,
                        "-B",
                        w / "assembly.py",
                        ALG,
                        n,
                        str(p),
                        stdout=out,
                    )
                with (d / ("l" + n)).open("w") as out:
                    call(d / ("r" + n), w / "planes", "../w" + n, stdout=out)
                print(
                    "planes",
                    p,
                    n,
                    sha256((d / ("w" + n)).read_bytes()).hexdigest(),
                    flush=True,
                )
            test(d, p)


if __name__ == "__main__":
    if sys.argv[1:]:
        raise ValueError
    main()
