"""Restrict Q1 to three-pair cycles. Compute Q0 on the entire source and target."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json, sys, subprocess

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
SRC = ALG / "so9_sp4_marked_20261221/ideal"
sys.path.insert(0, str(SRC))
import replay as colour


def run(work):
    data = json.load(gzip.open(HERE / "data/sp3.json.gz"))
    ledger = {"".join(chr(64 + j) for j in x["t"]): x for x in data}
    x, y = ledger["FFC"], ledger["EEBB"]
    assert (
        x["H"][11] == 0
        and x["stable"][12] - x["stable_image"][12] == x["ideal_H"][12] == 45
    )
    assert y["ideal_kernel"][12] == y["H"][11] == 1 and not y["stable_image"][11]
    for f in [
        *sorted(SRC.glob("*.cpp")),
        SRC / "identities.py",
        HERE / "remainder.cpp",
    ]:
        (work / f.name).write_bytes(f.read_bytes())
    colour.command(work, "patch", "-s", "-p0", "-i", HERE / "third.patch")
    colour.HERE = work
    colour.compile_in(work, ["remainder"])
    for f in sorted(work.iterdir()):
        if f.suffix in (".py", ".cpp", ".hpp"):
            print(sha256(f.read_bytes()).hexdigest(), f.name)
    keys = ["FFC:12", "FFC:13", "FFC:14", "EEBB:11", "EEBB:12", "EEBB:13"]
    with (work / "input").open("w") as f:
        colour.command(
            work, sys.executable, "-B", "identities.py", ALG, "C", *keys, stdout=f
        )
    print(sha256((work / "input").read_bytes()).hexdigest(), "input")
    for p in (251, 239):
        print("prime", p)
        with TemporaryDirectory(dir=work) as wd:
            test = colour.command(
                wd,
                work / "remainder",
                work / "input",
                str(p),
                "FFC",
                "EEBB",
                stdout=subprocess.PIPE,
            )
        spaces = {}
        other = []
        for line in test.stdout.splitlines():
            l = line.partition(" cpu ")[0]
            w = l.split()
            if w[0] == "space":
                _, s, i, n = w
                assert ledger[s]["relations"][int(i)] == int(n)
                spaces[s + ":" + i] = int(n)
            elif w[0] == "X":
                assert l == f"X {x['ideal_out'][12]} X2 {x['ideal_out'][13]} square 0"
            elif w[0] == "Y":
                assert l == f"Y {y['ideal_out'][11]} W {y['ideal_out'][12]} square 0"
            elif w[0] == "minor":
                i, j, m = map(int, w[1:])
                assert 0 <= i < 4981 and 0 <= j < 4224 and m % p != 0
            elif w[0] not in ("vertices", "space-block", "terms"):
                other.append(l)
            print(l)
        assert set(keys) == spaces.keys()
        assert [x for x in test.stdout.splitlines() if x.startswith("minor ")] and w[
            0
        ] == "minor"
        assert other == [
            "three-pair anticommutator 0",
            "kernel 4224 cokernel 4981",
            "rank 1",
        ]


if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
