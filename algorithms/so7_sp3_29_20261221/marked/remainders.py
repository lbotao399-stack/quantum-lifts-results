"""Check first remainders on the full identity cycles and their incoming freedom."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = ROOT / "so9_sp4_marked_20261221/ideal"
sys.path.insert(0, str(SRC))
import replay

replay.INPUTS = {
    a: HERE.parent / "data" / (b + ".json.gz") for a, b in zip("BC", ["so7", "sp3"])
}
PAIRS = [("HCC", "GBBB"), ("GDC", "FCBB"), ("FDCA", "ECBBA"), ("GCCA", "FBBBA")]
EXPECT = {
    "B": [(114, -2), (82, 73), (-63, -21)],
    "C": [(-104, 44), (-72, 36), (43, -69), (61, -104)],
}


def check(folder, g, p, pairs):
    table = replay.read(g)
    for target in ["tests", "block"]:
        steps = [
            k
            for x, y in pairs
            for k in (["first", x, y] if target == "tests" else [x, y])
        ]
        with TemporaryDirectory(dir=folder) as d:
            res = replay.command(
                d,
                folder / target,
                folder / "input",
                str(p),
                *steps,
                stdout=subprocess.PIPE,
            )
        seen = []
        for line in res.stdout.splitlines():
            row = line.partition(" cpu ")[0]
            v = row.split()
            if v[0] == "space":
                assert table[v[1]]["relations"][int(v[2])] == int(v[3])
            elif v[0] == "classical":
                x, y = pairs[len(seen)]
                assert (v[1], v[3]) == (x, y) and (int(v[2]), int(v[4])) == (
                    table[x]["ideal_out"][12],
                    table[y]["ideal_out"][12],
                )
                print(*v[:5])
            elif v[0] in ("kernel", "cokernel"):
                assert (
                    int(v[3])
                    == table[v[1]]["ideal_out"][12 if v[0] == "kernel" else 11]
                )
                print(row)
            elif v[0] == "first":
                assert tuple(v[1:3]) == pairs[len(seen)]
                assert (
                    int(v[4]) == 1
                    and int(v[-1]) == EXPECT[g][len(seen)][int(p == 239)] != 0
                )
                seen.append(tuple(v[1:3]))
                print(row)
            elif v[0] == "anticommutator":
                assert int(v[1]) == 0
                seen.append(pairs[len(seen)])
                print(row)
        assert seen == pairs


def run(work):
    replay.manifest()
    replay.HERE = work
    for f in [*SRC.glob("*.cpp"), SRC / "identities.py"]:
        s = f.read_text()
        if f.name == "colour.cpp":
            s = s.replace("sp ? c - 8 : c - 9", "sp ? c - 6 : c - 7").replace(
                "< 10", "< 8"
            )
        if f.name == "identities.py":
            s = (
                s.replace("t[0] >= 10", "t[0] >= 8")
                .replace("5 <= t[0]", "4 <= t[0]")
                .replace("Path(__file__).resolve().parents[2]", "Path(sys.argv.pop(1))")
            )
        (work / f.name).write_text(s)
    replay.compile_in(work, ["tests", "block"])
    for g in "BC":
        pairs = PAIRS[: len(EXPECT[g])]
        keys = []
        for pair in pairs:
            for s in pair:
                d = sum(ord(b) - 64 for b in s)
                keys.extend(f"{s}:{y}" for y in range(d - 2, d + 1))
        with (work / "input").open("w") as f:
            replay.command(
                work, sys.executable, "-B", "identities.py", ROOT, g, *keys, stdout=f
            )
        print(g, sha256((work / "input").read_bytes()).hexdigest())
        for p in (251, 239):
            print(g, p)
            check(work, g, p, pairs)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
