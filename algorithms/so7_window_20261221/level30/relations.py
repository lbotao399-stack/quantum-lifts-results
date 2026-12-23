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

replay.INPUTS = {"B": HERE / "data/so7.json.gz"}
PAIRS = [("EDCB", "DCBBB"), ("FCCB", "EBBBB")]
EXPECT = {"B": [(62, -56), (-97, 29)]}


def stored():
    table = replay.read("B")
    tested = {}
    for line in (HERE / "data/two.txt").read_text().splitlines():
        p, s, u, *numbers = line.split()
        p = int(p)
        assert p in (251, 239) and (s, u) in PAIRS and (p, s) not in tested
        x, k, y, l, w, r, i, j, a, z = map(int, numbers)
        src, tgt = table[s], table[u]
        assert x == src["ideal_out"][12] and k == src["relations"][12] - x
        assert y == tgt["ideal_out"][11] and l == tgt["relations"][12] - y
        assert w == tgt["ideal_out"][12]
        assert l - w == tgt["ideal_H"][12] and z == 0
        assert r == tgt["ideal_kernel"][12] == tgt["H"][11] == 1
        assert 0 <= i < l and 0 <= j < k and a % p
        assert a == EXPECT["B"][PAIRS.index((s, u))][int(p == 239)]
        tested[p, s] = (i, j, a)
    assert len(tested) == 4
    print(
        "two pairs",
        len(tested),
        "tests",
        sha256((HERE / "data/two.txt").read_bytes()).hexdigest(),
    )
    return tested


def check(folder, g, p, pairs, tested):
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
                assert int(v[5]) == table[v[1]]["relations"][12] - int(v[3])
                print(row)
            elif v[0] == "first":
                assert tuple(v[1:3]) == pairs[len(seen)]
                assert (
                    int(v[4]) == 1
                    and int(v[-1]) == EXPECT[g][len(seen)][int(p == 239)] != 0
                )
                assert tuple(map(int, v[10:15:2])) == tested[p, v[1]]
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
    for g in "B":
        pairs = PAIRS[: len(EXPECT[g])]
        keys = []
        for pair in zip(*pairs):
            for s in pair:
                d = sum(ord(b) - 64 for b in s)
                keys.extend(f"{s}:{y}" for y in range(d - 2, d + 1))
        with (work / "input").open("w") as f:
            replay.command(
                work, sys.executable, "-B", "identities.py", ROOT, g, *keys, stdout=f
            )
        digest = sha256((work / "input").read_bytes()).hexdigest()
        assert (
            digest == "da89c911a9e39768d10ca9410053c76af073434183754080f11fdf3e60076a80"
        )
        print(g, digest)
        for p in (251, 239):
            print(g, p)
            check(work, g, p, pairs, tested)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--stored"]):
        raise ValueError
    tested = stored()
    if sys.argv[1:]:
        sys.exit()
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
