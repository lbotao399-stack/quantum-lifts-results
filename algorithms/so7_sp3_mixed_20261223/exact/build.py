"""Rebuild the signed matching operators in characteristic zero."""

from pathlib import Path
from hashlib import sha256
import subprocess, os, sys, shutil

HERE = Path(__file__).resolve().parent
MIX = HERE.parent
ALG = MIX.parent
OLD = ALG / "so9_sp4_marked_20261221"
sys.path.insert(0, str(ALG / "su3_primary_20261220"))
import rbuild


def run(*args, **kw):
    return subprocess.run([str(x) for x in args], check=True, **kw)


def digest(name):
    return sha256(Path(name).read_bytes()).hexdigest()


def patch(name):
    s = (HERE / name).read_text().splitlines()
    run("patch", "-s", "-p0", input=("\n".join(x or " " for x in s) + "\n").encode())


def base():
    rbuild.adapt()
    for name in ("basis.cpp", "paths.cpp", "matrices.cpp", "colour.cpp"):
        shutil.copyfile(OLD / "ideal" / name, name)
    for f in MIX.glob("*.hpp"):
        shutil.copyfile(f, f.name)
    s = (ALG / "so_sp_magnetic_20261223/profiles.cpp").read_text()
    Path("sym.hpp").write_text(
        s[: s.index("void dump")]
        + s[s.index("int keepEdges") : s.index("const Mat &first4")]
    )
    s = Path("slots.cpp").read_text()
    Path("angular.hpp").write_text(
        s[: s.index("void read_tables(")] + s[s.index("int ntab(") :]
    )
    Path("open.hpp").write_text(Path("prefix.cpp").read_text().split("Mat single2(")[0])
    patch("adapt.patch")
    for f in [*HERE.glob("*.hpp"), HERE / "exact.cpp", HERE / "minor.py"]:
        shutil.copyfile(f, f.name)


def compile(name):
    lib = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    if os.getenv("GMP_PREFIX"):
        g = Path(os.environ["GMP_PREFIX"])
    elif sys.platform == "darwin" and shutil.which("brew"):
        g = Path(
            subprocess.check_output(["brew", "--prefix", "gmp"], text=True).strip()
        )
    else:
        g = Path("/usr")
    run(
        os.environ.get("CXX", "c++"),
        "-std=c++20",
        "-O3",
        "-I" + str(g / "include"),
        "-L" + str(g / "lib"),
        name + ".cpp",
        "-lgmpxx",
        "-lgmp",
        *lib,
        "-o",
        name,
    )


def colour(g):
    b = "CCC:8 CCC:9 DCCB:10 DCCB:11 DCCB:12 CCBBA:9 CCBBA:10 CCBBA:11 DBBBA:9 DBBBA:10 DBBBA:11 DCBB:9 DCBB:10 DCBB:11 EBBB:9 EBBB:10 EBBB:11"
    main = "CBBBB:9 CBBBB:10 CBBBB:11 EDCB:12 EDCB:13 FCCB:12 FCCB:13 DCBBB:11 DCBBB:12 DCBBB:13 EBBBB:11 EBBBB:12 EBBBB:13".split()
    if g == "B":
        main = b.split() + main
        for s in ("ECC", "DCCA", "CCCB"):
            main.extend([s + ":10", s + ":11"])
        for s in ("DDCA", "EDC", "ECCA", "FCC"):
            main.extend([s + ":10", s + ":11", s + ":12"])
    else:
        main = "EBBB:9 EBBB:10 EBBB:11 FCC:10 FCC:11 FCC:12".split() + main
    name = g + ".table"
    with open(name, "w") as f:
        run(sys.executable, "-B", MIX / "tables.py", g, *main, stdout=f)
    print(name, digest(name), flush=True)
    assert (
        digest(name)
        == dict(
            B="b6e8f0f2091bdcfd132b9a5777d26e7ca28c49fb13b7c6a60e98015c240069a3",
            C="d6404d41171d40509794b1fc8cfc2119c5cfacaa203dd367a394239e17d8f8cf",
        )[g]
    )
    Path(g).mkdir()


def build():
    base()
    compile("exact")
    for g in "BC":
        colour(g)


if __name__ == "__main__":
    build()
