"""First-image products, pure hook tests and the mixed insertion."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys, importlib.util, os, hashlib, json, shutil, gzip

ROOT = Path(__file__).resolve().parent
SO = ROOT.parent / "so7_window_20261221"
spec = importlib.util.spec_from_file_location("seven", SO / "run.py")
seven = importlib.util.module_from_spec(spec)
spec.loader.exec_module(seven)
nine = seven.nine


def inputs():
    for f in nine.SOURCES + [seven.NINE / "mixed.cpp"]:
        shutil.copyfile(f, f.name)
    shutil.copyfile(seven.NINE / "native.py", "native.py")
    for f in (seven.NINE / "so9.patch", SO / "so7.patch"):
        seven.call(["patch", "-s", "-p0", "-i", f])
    t = Path("mixed.cpp").read_text()
    Path("transport.hpp").write_text(t[: t.index("void check(const Part &u)")])
    shutil.copyfile(ROOT / "probes.cpp", "probes.cpp")
    for f in [
        "transport.hpp",
        "core.hpp",
        "probes.cpp",
        "scalar.hpp",
        "base.cpp",
        "local.py",
        "loop.py",
        "insert.py",
    ]:
        print(hashlib.sha256(Path(f).read_bytes()).hexdigest(), f)
    opts = [nine.CXX, "-O3", "-std=c++20", "-I", nine.FRONT]
    seven.call([*opts, "-c", nine.FRONT / "field.cpp", "-o", "field.o"])
    for f in ("base", "probes"):
        seven.call([*opts, f + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", f])


def test(p):
    for f, tag in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
        seven.py(f + ".py", p, log=tag + p)
    tab = json.load(gzip.open(SO / "data/so7.json.gz"))
    seq = [nine.label(row["t"]) for row in tab if sum(row["t"]) in (8, 11)]
    seven.call(["./base", "rules" + p, "b" + p, *seq], log="base" + p, VERIFY="1")
    seven.call(["./probes", "rules" + p, "b" + p], log="test" + p)
    ranks = {}
    labels = set()
    for line in Path("test" + p).read_text().splitlines():
        print(p, line)
        v = line.split()
        if v[0] == "step":
            if int(v[-1]):
                labels.add((v[1], v[2]))
        else:
            assert v[0] == "probe"
            ranks[v[1]] = tuple(map(int, (v[3], v[7], v[-1])))
    assert ranks == {"DBBBA": (3, 3, 4), "CBBBAA": (0, 0, 1), "CBBBB": (1, 1, 1)}
    assert {("DBBBA", "DCCB"), ("DBBBA", "CCCBA"), ("CBBBAA", "DCBBA")} <= labels


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as d:
        os.chdir(d)
        inputs()
        for p in ["251", "239"]:
            test(p)
        print("verified", nine.usage())
