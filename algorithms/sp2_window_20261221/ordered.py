"""Recompute both first remainders and the opposite-sign controls."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
IDEAL = ROOT / "so9_sp4_marked_20261221" / "ideal"
sys.path.insert(0, str(IDEAL))
import replay

EXPECTED = {"B": (-125, -69), "C": (-38, 89)}
SIZES = {
    ("DCC", 8): 112,
    ("DCC", 9): 67,
    ("CBBB", 7): 34,
    ("CBBB", 8): 25,
    ("CBBB", 9): 3,
}


def run(temp):
    for f in [
        HERE / "ordered.py",
        *(
            IDEAL / name
            for name in (
                "tests.cpp",
                "block.cpp",
                "basis.cpp",
                "matrices.cpp",
                "paths.cpp",
                "colour.cpp",
                "replay.py",
                "identities.py",
            )
        ),
        ROOT / "su_windows_20261220/characters.py",
        *(
            ROOT / "frontier_20261220" / s
            for s in ("slots.cpp", "prefix.cpp", "field.cpp", "field.hpp", "paths.hpp")
        ),
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
        if f.parent != IDEAL:
            continue
        s = f.read_text()
        if f.name == "colour.cpp":
            s = s.replace("sp ? c - 8 : c - 9", "sp ? c - 4 : c - 5").replace(
                "a[0] < 10", "a[0] < 6"
            )
        if f.name == "identities.py":
            s = (
                s.replace("t[0] >= 10", "t[0] >= 6")
                .replace("5 <= t[0]", "3 <= t[0]")
                .replace("Path(__file__).resolve().parents[2]", "Path(sys.argv.pop(1))")
            )
        (temp / f.name).write_text(s)
    replay.HERE = temp
    replay.compile_in(temp, ["tests", "block"])
    for g in "BC":
        with (temp / "input").open("w") as f:
            replay.command(
                temp,
                sys.executable,
                "-B",
                "identities.py",
                ROOT,
                g,
                *[s + ":" + str(y) for s, y in SIZES],
                stdout=f,
            )
        print(g, sha256((temp / "input").read_bytes()).hexdigest())
        for p in (251, 239):
            print(g, p)
            for mode, steps in [
                ("tests", ["first", "DCC", "CBBB"]),
                ("block", ["DCC", "CBBB"]),
                ("block", ["DCC", "CBBB", "opposite"]),
            ]:
                with TemporaryDirectory(dir=temp) as folder:
                    result = replay.command(
                        folder,
                        temp / mode,
                        temp / "input",
                        str(p),
                        *steps,
                        stdout=subprocess.PIPE,
                    )
                found = set()
                for line in result.stdout.splitlines():
                    w = line.partition(" cpu ")[0].split()
                    if w[0] == "space":
                        key = w[1], int(w[2])
                        assert SIZES[key] == int(w[3])
                        found.add(key)
                    elif w[0] == "kernel":
                        assert w[1:] == ["DCC", "rank", "58", "nullity", "54"]
                        print(*w)
                    elif w[0] == "cokernel":
                        assert w[1:] == ["CBBB", "rank", "20", "codim", "5"]
                        print(*w)
                    elif w[0] == "first":
                        assert w[1:9] == [
                            "DCC",
                            "CBBB",
                            "rank",
                            "1",
                            "on",
                            "5",
                            "by",
                            "54",
                        ]
                        assert int(w[-1]) == EXPECTED[g][p == 239] != 0
                        print(*w)
                        found.add("first")
                    elif w[0] == "classical":
                        assert w[1:5] == ["DCC", "58", "CBBB", "3"]
                        print(*w[:5])
                    elif w[0] == "anticommutator":
                        assert (int(w[1]) > 0) == ("opposite" in steps)
                        print(*steps, *w)
                        found.add("control")
                last = ("CBBB", 9 if mode == "tests" else 7)
                assert found == (set(SIZES) - {last}) | {
                    "first" if mode == "tests" else "control"
                }


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
