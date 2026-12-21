"""Reproduce the seven-colour tables using the two preceding odd-orthogonal solvers."""

from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, importlib.util, json, os, shutil, sys

ROOT = Path(__file__).resolve().parent
NINE = ROOT.parent / "so9_window_20261221"
spec = importlib.util.spec_from_file_location("nine", NINE / "run.py")
nine = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nine)
call, py, env = nine.call, nine.py, nine.ENV


def prepare():
    env["PYTHONPATH"] = os.pathsep.join(
        [str(Path.cwd()), os.environ.get("PYTHONPATH", "")]
    )
    env["BASISMB"] = "450"
    for f in nine.SOURCES + [NINE / "mixed.cpp"]:
        shutil.copyfile(f, f.name)
    shutil.copyfile(NINE / "native.py", "native.py")
    env["SEVEN"] = str(ROOT)
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env["PYTHONPATH"]
    for f in (NINE / "so9.patch", ROOT / "so7.patch"):
        call(["patch", "-s", "-p0", "-i", f])
    for f in sorted(Path.cwd().glob("*")):
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    opts = [nine.CXX, "-std=c++20", "-O3", "-I", nine.FRONT]
    call([*opts, "-c", nine.FRONT / "field.cpp", "-o", "field.o"])
    gmp = Path(os.environ.get("GMP_PREFIX", "/opt/homebrew"))
    extra = (
        ["-I" + str(gmp / "include"), "-L" + str(gmp / "lib")] if gmp.exists() else []
    )
    for p in [*nine.CPP, "mixed", "arithmetic"]:
        src = nine.FRONT / "arithmetic.cpp" if p == "arithmetic" else p + ".cpp"
        libs = [*extra, "-lgmpxx", "-lgmp"] if p == "quotient" else ["-lz"]
        call([*opts, src, "field.o", *libs, *nine.BLAS, "-o", p])
    call(["./arithmetic"])
    for f in ("edges.py", "spectrum.py", "spin.py"):
        py(f)


def modular(prime):
    for f, tag in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
        py(f + ".py", prime, log=tag + prime)
    call(["./ident", "rules" + prime], log="ident" + prime + ".log")
    terms = {}
    for row in json.loads(Path("e1.json").read_text()):
        t = tuple(row["t"])
        n = max((m for _, q, m in row["dims"] if not q), default=0)
        if n:
            terms[nine.label(t)] = (sum(t), n)

    def use(tag, program, start, **opts):
        seq = sorted(
            (s for s, (d, _) in terms.items() if d >= start),
            key=lambda s: (terms[s], s),
        )
        if tag == "scalar":
            seq = [s for s in seq if terms[s][0] % 2 == 0]
        call(
            ["./" + program, "rules" + prime, "b" + prime, *seq],
            log=tag + prime + ".log",
            **opts,
        )

    use("base", "base", 8, VERIFY="1")
    use("single", "single", 10)
    use("scalar", "scalar", 8)
    use("delete", "delete", 10)
    use("even", "fast", 9, EVEN="1", SHORT="1")
    # This list is recomputed from the entire first page in pages.py.
    call(
        [
            "./mixed",
            "rules" + prime,
            "b" + prime,
            "11",
            "EDCA",
            "FCCA",
            "FDC",
            "DDDA",
            "EDD",
            "EEC",
        ],
        log="mixed" + prime + ".log",
        CHECK="1",
    )


def exact():
    from pages import rows, name, allr

    h = {t: list(map(int, v[2 : v.index("cpu") : 3])) for t, v in rows("base251", "e2")}
    x = allr(h)
    tops = sorted(name(t) for t, z in h.items() if sum(t) % 2 and z[0])
    py("rational.py", "8", *tops, log="rational.log")
    one = sorted(name(t) for t, w in x.items() if not sum(t) % 2 and w[1, 0] + w[0, 1])
    for i, s in enumerate(one):
        py("endone.py", s, s + ".sparse", log="one.log", append=bool(i))
        py("gauge.py", s, log="one.log", append=True)
        call(["./quotient", "251", s], log="one.log", append=True)


def main(work):
    os.chdir(work)
    sys.path.insert(0, str(work))
    os.environ["CHARACTERS"] = env["CHARACTERS"]
    nine.pins()
    for f in sorted(ROOT.iterdir()):
        if f.suffix in (".py", ".patch"):
            print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    prepare()
    for p in ["251", "239"]:
        modular(p)
    exact()
    py("native.py", *sys.argv[1:])
    print("verified", nine.usage())


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    assert sys.argv[1:] in ([], ["--record"])
    with TemporaryDirectory() as wd:
        main(Path(wd).resolve())
