"""First coefficients on six marked inputs with the entire split map retained."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json, sys, subprocess

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
SRC = ALG / "so9_sp4_marked_20261221/ideal"
sys.path.insert(0, str(SRC))
import replay as colour

CASES = {
    "FED": "EDCB",
    "FFC": "EEBB",
    "GDD": "FCCB",
    "GEC": "FDBB",
    "HDC": "GCBB",
    "ICC": "HBBB",
}
EXPECT = dict(FED=1, FFC=0, GDD=1, GEC=2, HDC=2, ICC=1)


def ledger():
    return {
        "".join(chr(64 + j) for j in x["t"]): x
        for x in json.load(gzip.open(HERE / "data/so7.json.gz"))
    }


def extract(text, s, p, table):
    u = CASES[s]
    x, y = table[s], table[u]
    spaces = {}
    result = {}
    for line in text.splitlines():
        l = line.partition(" cpu ")[0]
        tag, *v = l.split()
        if tag == "space":
            t, i, n = v
            assert table[t]["relations"][int(i)] == int(n) and (t, int(i)) not in spaces
            spaces[t, int(i)] = int(n)
        elif tag not in ("vertices", "space-block", "terms"):
            assert tag not in result
            result[tag] = v
    assert set(spaces) == {
        (t, i) for t, j in [(s, 12), (u, 11)] for i in range(j, j + 3)
    }
    assert result.pop("X") == [
        str(x["ideal_out"][12]),
        "X2",
        str(x["ideal_out"][13]),
        "square",
        "0",
    ]
    assert result.pop("Y") == [
        str(y["ideal_out"][11]),
        "W",
        str(y["ideal_out"][12]),
        "square",
        "0",
    ]
    assert result.pop("three-pair") == ["anticommutator", "0"]
    K, tag, L = result.pop("kernel")
    assert tag == "cokernel"
    (rank,) = result.pop("rank")
    minor = list(map(int, result.pop("minor", [])))
    assert not result
    return [
        p,
        s,
        u,
        *x["ideal_out"][12:14],
        *y["ideal_out"][11:13],
        int(K),
        int(L),
        int(rank),
        *minor,
    ]


def verify(row, table):
    p, s, u, a, b, c, d, k, l, r, *minor = row
    x, y = table[s], table[u]
    assert p in (239, 251) and u == CASES[s] and r == EXPECT[s]
    assert [a, b] == x["ideal_out"][12:14] and [c, d] == y["ideal_out"][11:13]
    assert a + b == x["relations"][13] and not x["ideal_H"][13]
    assert 0 < k <= x["relations"][12] - a and l == y["relations"][12] - c
    assert r == y["ideal_kernel"][12] == y["H"][11] and not y["stable_image"][11]
    assert (
        x["ideal_H"][12] == x["stable"][12] - x["stable_image"][12] and not x["H"][11]
    )
    if r:
        i, j, m = minor
        assert 0 <= i < l and 0 <= j < k and m % p != 0
    else:
        assert not minor


def stored(table):
    z = {}
    for line in (HERE / "data/third.txt").read_text().splitlines():
        p, s, u, *v = line.split()
        key = int(p), s
        assert key not in z
        row = [int(p), s, u, *map(int, v)]
        verify(row, table)
        z[key] = row
    assert set(z) == {(p, t) for p in (251, 239) for t in CASES}
    print(
        "three pairs",
        len(z),
        "tests",
        sha256((HERE / "data/third.txt").read_bytes()).hexdigest(),
    )
    return z


def prepare(work):
    for f in [
        *sorted(SRC.glob("*.cpp")),
        SRC / "identities.py",
        HERE / "remainder.cpp",
    ]:
        (work / f.name).write_bytes(f.read_bytes())
    colour.command(
        work,
        "patch",
        "-s",
        "-p0",
        "-i",
        ALG / "sp3_window_20261221/level30/third.patch",
    )
    colour.HERE = work
    colour.compile_in(work, ["remainder"])
    for f in sorted(work.iterdir()):
        if f.suffix in (".py", ".cpp", ".hpp"):
            print(sha256(f.read_bytes()).hexdigest(), f.name)
    keys = [
        f"{t}:{y}"
        for s, u in CASES.items()
        for t, i in [(s, 12), (u, 11)]
        for y in range(i, i + 3)
    ]
    with (work / "input").open("w") as f:
        colour.command(
            work, sys.executable, "-B", "identities.py", ALG, "B", *keys, stdout=f
        )
    assert (
        sha256((work / "input").read_bytes()).hexdigest()
        == "ae2cfc4b237f4977875e68cb0407428a89177094c3672fbb36377e2c68f940f1"
    )


def run(work, selected):
    tab = ledger()
    ref = stored(tab)
    prepare(work)
    for s in selected:
        for p in (251, 239):
            with TemporaryDirectory(dir=work) as wd:
                test = colour.command(
                    wd,
                    work / "remainder",
                    work / "input",
                    str(p),
                    s,
                    CASES[s],
                    stdout=subprocess.PIPE,
                )
            out = extract(test.stdout, s, p, tab)
            assert out == ref[p, s]
            print(*out, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    if sys.argv[1:] == ["--stored"]:
        stored(ledger())
        sys.exit()
    if not set(sys.argv[1:]) <= CASES.keys():
        raise ValueError
    with TemporaryDirectory() as wd:
        run(Path(wd).resolve(), sys.argv[1:] or CASES)
