"""Run the two symplectic sections in a fresh directory."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys, os, shutil, subprocess, copy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = ROOT / "so11_window_20261220"
FRONT = ROOT / "frontier_20261220"


def stage(work):
    os.chdir(work)
    os.environ["ALGORITHMS"] = str(ROOT)
    sys.path[:0] = [str(work), str(HERE), str(HERE.parent)]
    for src, names in [
        (
            ROOT / "sp3_window_20261221",
            "prepare.py dimensions.py local.py scalar.py crossproof.py rules.py source.cpp inter.cpp project.cpp",
        ),
        (ROOT / "sp4_33_20261221", "select.cpp transfer.cpp quadratic.cpp"),
        (HERE, "adrop.cpp prehook.cpp"),
        (HERE.parent, "twice.cpp"),
    ]:
        for name in names.split():
            shutil.copyfile(src / name, name)
    subprocess.run(["patch", "-s", "-p0", "-i", HERE / "level.patch"], check=True)
    from prepare import prepare
    from reduction import process

    prepare()
    for hdr, source in [
        ("ordinary", "project"),
        ("cross", "inter"),
        ("hterms", "transfer"),
    ]:
        s = Path(source + ".cpp").read_text()
        Path(hdr + ".hpp").write_text(
            s[: s.index("Mat compute_piece" if hdr == "hterms" else "int main(")]
        )
    s = (OLD / "delete.hpp").read_text()
    Path("differentiate.hpp").write_text(
        s[s.index("map<Part, Poly> differentiate") : s.index("Mat rowstack(")].strip()
        + "\n"
    )
    for f in sorted(work.iterdir()):
        if f.is_file():
            print(sha256(f.read_bytes()).hexdigest(), f.name)
    flags = [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-I", FRONT]
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    process([*flags, "-c", FRONT / "field.cpp", "-o", "field.o"])
    for prog in "source inter project arithmetic transfer prehook adrop quadratic twice select".split():
        src = FRONT / "arithmetic.cpp" if prog == "arithmetic" else prog + ".cpp"
        process(
            [
                *flags,
                *(["-DSYMPLECTIC"] if prog == "twice" else []),
                src,
                "field.o",
                "-lz",
                *libs,
                "-o",
                prog,
            ]
        )
    print(process(["./arithmetic"]))
    print(process([sys.executable, "-Bu", "crossproof.py"]))


def calculate(p, D, first):
    from reduction import process, calculate as reduce

    a, b, checks, projection = reduce(p, D, first)
    data = {"operations": projection}
    rows = "FDD EED EDDA".split()
    data["raw10"] = process(
        ["./twice", "scalar.tab", "part1", 10, "CBBBBA", "CCBBB", "DBBBB"]
    )
    data["raw12"] = process(["./twice", "scalar.tab", "part1", 12, *rows])
    data["prelog"] = process(["./prehook", *rows])
    data["droplog"] = process(["./adrop", *rows])
    shapes = "EDDA FDCA GCCA GDBA FFAA GDC HCC HDAA".split()
    skip = ["DDCA,DDD,ECCA", "EDBA,EDC,FCBA", "FCBA,GBBA", "FCBA"]
    data["picked"] = "".join(
        process(["./select", s], SKIP="," + k + ",") for s, k in zip(shapes, skip)
    )
    data["picked"] += process(["./select", *shapes[4:]], SKIP="")
    data["pickedTransfers"] = process(["./transfer", *shapes])
    data["quadratic"] = process(["./quadratic", "GBBB", "ECBBA", "FBBBA", "FCBB"])
    return a, b, checks, data


def run(work):
    stage(work)
    from dimensions import check, base
    from bounds import verify
    from native import ledger

    D = check()
    first = base(D)
    result = [
        verify(p, copy.deepcopy(D), *calculate(p, D, first)) for p in ("251", "239")
    ]
    assert result[0] == result[1]
    ledger("sp3", result[0], bool(sys.argv[1:]))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
