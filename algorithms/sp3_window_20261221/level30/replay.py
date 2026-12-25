"""Run the two symplectic sections in a fresh directory."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys, os, shutil, subprocess, json, gzip


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PREV = ROOT / "so7_sp3_29_20261221"
OLD = ROOT / "so11_window_20261220"
FRONT = ROOT / "frontier_20261220"


def stage(work, compile=True):
    os.chdir(work)
    os.environ["ALGORITHMS"] = str(ROOT)
    sys.path[:0] = [str(work), str(HERE), str(PREV)]
    for src, names in [
        (
            ROOT / "sp3_window_20261221",
            "prepare.py dimensions.py local.py scalar.py crossproof.py rules.py source.cpp inter.cpp project.cpp",
        ),
        (ROOT / "sp4_33_20261221", "select.cpp transfer.cpp quadratic.cpp"),
        (PREV / "sp", "adrop.cpp prehook.cpp reduction.py"),
        (HERE, "cut.cpp products.cpp conditions.hpp"),
        (PREV, "twice.cpp native.py"),
    ]:
        for name in names.split():
            shutil.copyfile(src / name, name)
    subprocess.run(["patch", "-s", "-p0", "-i", PREV / "sp/level.patch"], check=True)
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
    a = Path("ordinary.hpp").read_text()
    a = a.replace(
        "map<Key, Mat> lower;",
        """map<Key, Mat> lower, total;
map<Key, map<pair<Part, int>, int>> hook_rows;""",
    )
    a = a.replace(
        "  auto F = Factor(Mat(T));",
        """  total[{u, p}] = tr(T);
  hook_rows[{u, p}] = layout;
  auto F = Factor(Mat(T));""",
    )
    b = Path("twice.cpp").read_text()
    a += '\n#include "differentiate.hpp"\n'
    a += b[b.index("using LinesV") : b.index("struct Lifted")].strip() + "\n"
    Path("col.hpp").write_text(a)
    if not compile:
        return
    for f in sorted(work.iterdir()):
        if f.is_file():
            print(sha256(f.read_bytes()).hexdigest(), f.name)
    flags = [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-I", FRONT]
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    process([*flags, "-c", FRONT / "field.cpp", "-o", "field.o"])
    for prog in "source inter project arithmetic transfer prehook adrop quadratic twice select cut products".split():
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
    from dimensions import code, read

    a, b, checks, projection = reduce(p, D, first)
    for line in projection.splitlines():
        tag, s, *v = line.split()
        assert tag == "op"
        i, h, k, u, r, n = map(int, v)
        t = read(s)
        assert h >= a[t, i] >= k and u >= r and n >= k + r
        assert i not in checks[t]["operation"]
        checks[t]["operation"][i] = [a[t, i], k, r, n]
    data = {}
    for y, targets in (
        (10, "BBBBBB BBBBBAA"),
        (12, "HBBB GCBB FDBB FCCB EEBB EDCB DDDB DDDAA"),
    ):
        data["raw" + str(y)] = process(
            ["./twice", "scalar.tab", "part1", y, *targets.split()]
        )
    data["cut"] = process(["./cut", "BBBBBB", "DDDB"])
    rows = "FDD EDDA EDCB FDBB GCBB HBBB EEBB FCCB".split()
    data["pre"] = process(["./prehook", *rows])
    data["cross"] = process(["./adrop", *rows])
    shapes = ["GDAAA", "FEAAA", "FDBAA", "EDCAA", "DDDAA"]
    omit = ["", "", "ECBAA,EDBA,FCBA", "DDBAA,DDCA,ECBAA,EDBA", "DDCA"]
    data["selection"] = "".join(
        process(["./select", s], SKIP="," + v + ",")
        for s, v in zip(shapes, omit, strict=True)
    )
    data["transfer"] = process(["./transfer", *shapes])
    data["quadratic"] = process(["./quadratic", "EBBBB", "DCBBB"])
    data["products"] = process(
        ["./products", "GCBB", "HBBB", "EEBB", "FCCB", "EDCB", "FDBB"]
    )
    for k, v in data.items():
        data[k] = [l for l in v.splitlines() if not l.startswith(("op ", "cross "))]
        print(p, k, *data[k], sep="\n")
    return dict(
        ranks={code(t): v for t, v in checks.items() if sum(t) < 15}, tests=data
    )


def save(p, report, record):
    name = HERE / "data" / f"reduction-{p}.json.gz"
    raw = json.dumps(report, sort_keys=True, separators=(",", ":")).encode()
    if record:
        name.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(name.read_bytes()) == raw
    print(p, sha256(raw).hexdigest(), len(raw))


def run(work, record):
    stage(work)
    from dimensions import check, base

    D = check()
    first = base(D)
    for p in ("251", "239"):
        save(p, calculate(p, D, first), record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve(), bool(sys.argv[1:]))
