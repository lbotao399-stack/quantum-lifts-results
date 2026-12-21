"""Build the eight-mark calculation in an empty working directory."""

import hashlib, importlib.util, os, shutil, sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
base = ROOT / "so7_window_20261221"
spec = importlib.util.spec_from_file_location("seven", base / "run.py")
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
call, py, env, nine = old.call, old.py, old.env, old.nine


def prepare():
    # The same inherited source patches and compile flags as at 27.
    old.prepare()
    for k in ("spectrum.py", "spin.py"):
        p = Path(k)
        s = (
            p.read_text()
            .replace("27", "29")
            .replace("range(8, 14)", "range(8, 15)")
            .replace("range(14)", "range(15)")
            .replace("range(3, 14 - sum(t))", "range(3, 15 - sum(t))")
        )
        p.write_text(s)
    # Swapping equal odd B or D factors changes the auxiliary-spin symmetrizer.
    q = Path("rational.py").read_text()
    w = "(h * (r - 1))"
    assert q.count(w) == 1
    Path("graded.py").write_text(
        q.replace(w, '(h * (r - 1) * (-1 if i[1] in "BD" else 1))')
    )
    q = Path("fast.cpp").read_text()
    assert q.count("if (!a.h() ||") == 1
    Path("omit.cpp").write_text(
        q.replace(
            "if (!a.h() ||",
            'if ((p==2 && (t==part("GBBB") || t==part("FCBB") || t==part("ECBBA"))) || !a.h() ||',
        )
    )
    for name in ["two.py", "../twice.cpp"]:
        shutil.copyfile(HERE / name, Path(name).name)
    for f in "spin.py spectrum.py graded.py two.py twice.cpp omit.cpp".split():
        print(hashlib.sha256(Path(f).read_bytes()).hexdigest(), f)
    for k in ("spectrum.py", "spin.py"):
        py(k)
    for tag in ("twice", "omit"):
        call(
            [
                nine.CXX,
                "-std=c++20",
                "-O3",
                "-I",
                nine.FRONT,
                tag + ".cpp",
                "field.o",
                "-lz",
                *nine.BLAS,
                "-o",
                tag,
            ]
        )


def extra(p):
    rules, folder = "rules" + p, "b" + p
    call(
        [
            "./mixed",
            rules,
            folder,
            "11",
            *"DDCB ECCB EDCA FCCA FDC DCCBA DCCAAA DDCAA ECCAA DDDA EDD EEC EECA FDCA FEC EDDA EED FDD".split(),
        ],
        log="mixed" + p + ".log",
        CHECK="1",
    )
    call(["./twice", rules, folder, "12", "FDD", "EED", "EDDA"], log="raw" + p + ".log")
    args = [
        s.split()[1]
        for s in Path("even" + p + ".log").read_text().splitlines()
        if s.startswith("op ") and s.split()[2] == "2"
    ]
    call(["./omit", rules, folder, *args], log="omit" + p + ".log", EXCESS="2")


def rational():
    old.exact()
    for s in ("GBBB", "ECBBA", "FCBB"):
        py("endone.py", s, s + ".sparse", log="one.log", append=True)
        py("gauge.py", s, log="one.log", append=True)
        call(["./quotient", "251", s], log="one.log", append=True)
    py("two.py", log="two.log")
    print(Path("two.log").read_text())


def run(work):
    os.chdir(work)
    sys.path[:0] = [str(work), str(base)]
    os.environ["CHARACTERS"] = env["CHARACTERS"]
    nine.pins()
    for f in [
        base / "run.py",
        base / "so7.patch",
        base / "pages.py",
        HERE / "replay.py",
        HERE / "bounds.py",
    ]:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    prepare()
    for p in ("251", "239"):
        old.modular(p)
        extra(p)
    rational()
    py(HERE / "bounds.py", *sys.argv[1:])
    print("verified", nine.usage())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
