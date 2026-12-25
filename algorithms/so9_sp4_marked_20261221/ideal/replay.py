"""Rebuild the two orthogonal and four symplectic nonzero remainder tests."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import gzip
import json
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FRONT = ROOT / "frontier_20261220"
CXX = os.environ.get("CXX", "c++")
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
ENV = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="2",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
for k in ("PYTHONOPTIMIZE", "PYTHONPATH"):
    ENV.pop(k, None)
INPUTS = {
    "B": ROOT / "so9_window_20261221" / "data" / "so9.json.gz",
    "C": ROOT / "sp4_33_20261221" / "data" / "sp4.json.gz",
}
CASES = [
    ("B", "second EEEA DDDBA CCCBBA", "EEEA DDDBA DDDBA CCCBBA"),
    ("B", "second FEE EDDB DCCBB", "FEE EDDB EDDB DCCBB"),
    (
        "C",
        "first DCCBB CBBBBB first FEE EDDB first GFC FEBB",
        "FEE EDDB DCCBB CBBBBB GFC FEBB",
    ),
    ("C", "FFCA EEBBA", ""),
    ("C", "GECA FDBBA", ""),
]
EXPECTED = {
    "EEEA": (61, 44),
    "FEE B": (29, 36),
    "DCCBB": (0, 0),
    "FEE C": (-13, 55),
    "GFC": (-32, -36),
    "FFCA": (88, 4),
    "GECA": (-71, 66),
}


def manifest():
    deps = [
        FRONT / f
        for f in ["paths.hpp", "slots.cpp", "prefix.cpp", "field.hpp", "field.cpp"]
    ]
    for f in [
        *sorted(HERE.glob("*.cpp")),
        *sorted(HERE.glob("*.py")),
        *deps,
        ROOT / "su_windows_20261220/characters.py",
        *INPUTS.values(),
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))


def command(work, *args, **kw):
    return subprocess.run(args, cwd=work, check=True, env=ENV, text=True, **kw)


def compile_in(work, targets):
    source = (FRONT / "slots.cpp").read_text()
    (work / "angular.hpp").write_text(
        source[: source.index("void read_tables(")]
        + source[source.index("int ntab(") :]
    )
    source = (FRONT / "prefix.cpp").read_text()
    (work / "open.hpp").write_text(
        source[: source.index("Mat single2(")].replace("links[c][b]", "paircol(c,b)")
    )
    for k in targets:
        command(
            work,
            CXX,
            "-std=c++20",
            "-O3",
            "-I",
            FRONT,
            "-I",
            work,
            HERE / (k + ".cpp"),
            FRONT / "field.cpp",
            *LIB,
            "-o",
            k,
        )


def read(family):
    return {
        "".join(chr(64 + i) for i in q["t"]): q
        for q in json.load(gzip.open(INPUTS[family]))
    }


def test(work, family, target, p, act, case):
    with TemporaryDirectory(dir=work) as sub:
        c = command(
            sub,
            work / target,
            work / "input",
            str(p),
            *act.split(),
            stdout=subprocess.PIPE,
        )
    lines = [x.partition(" cpu ")[0] for x in c.stdout.splitlines()]
    dims = read(family)
    seen = []
    present = {}
    for row in lines:
        a = row.split()
        if a[0] == "space":
            t = a[1]
            y = int(a[2])
            present.setdefault(t, []).append(y)
            assert dims[t]["relations"][y] == int(a[3])
        elif a[0] in ("projection", "kernel", "cokernel"):
            t = a[1]
            assert dims[t]["ideal_out"][min(present[t])] == int(a[3])
            print(row)
        elif a[0] == "middle":
            mid = act.split()[2]
            assert dims[mid]["ideal_out"][min(present[mid])] == int(a[2])
            print(row)
        elif a[0] in ("freedom", "preimage", "rank", "input", "anticommutator"):
            print(row)
        elif a[0] in ("sample", "first", "second"):
            print(row)
            key = a[1] + (" " + family if a[1] == "FEE" else "")
            m = EXPECTED[key][int(p == 239)]
            if a[0] == "sample":
                assert int(a[3]) == 1 and int(a[5]) == m != 0
            else:
                assert int(a[4]) == int(bool(m))
                if m:
                    assert int(a[a.index("minor") + 1]) == m
            seen.append(key)
    if target == "block":
        assert (
            sum(x.startswith("anticommutator ") for x in lines) == len(act.split()) // 2
        )
    else:
        assert len(seen) == (3 if case == 2 else 1)


def main(work, cases):
    manifest()
    compile_in(work, ["tests", "block", "probe"])
    for j in cases:
        g, act, pair = CASES[j]
        keys = set()
        for t in act.split():
            if t in ("first", "second"):
                continue
            d = sum(ord(k) - 64 for k in t)
            keys.update(f"{t}:{y}" for y in range(d - 2, d + 1))
        with (work / "input").open("w") as f:
            command(
                work,
                sys.executable,
                "-B",
                HERE / "identities.py",
                g,
                *sorted(keys),
                stdout=f,
            )
        print("branch table", j, sha256((work / "input").read_bytes()).hexdigest())
        for p in (251, 239):
            print(g, p, act)
            test(work, g, "tests" if pair else "probe", p, act, j)
            if pair:
                test(work, g, "block", p, pair, j)
                if j == 0:
                    print("Opposite triple sign")
                    test(work, g, "block", p, "EEEA DDDBA opposite", j)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as tmp:
        main(Path(tmp), [int(x) for x in sys.argv[1:]] or range(len(CASES)))
