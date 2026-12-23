"""Recompute the eight-mark presentation and its restrictions through level 30."""

from pathlib import Path
import hashlib, importlib.util, json, os, shutil, subprocess, sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
PAIR = ALG / "so7_sp3_29_20261221"
OTHER = ALG / "sp3_window_20261221/level30"
ODD = ALG / "so9_odd_20261222"
sys.path.insert(0, str(PAIR))
spec = importlib.util.spec_from_file_location("orthogonal", PAIR / "so/replay.py")
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
call, py, env, nine = old.call, old.py, old.env, old.nine
LARGE = [
    "FDBAA",
    "FED",
    "FFC",
    "GDD",
    "GEC",
    "GFB",
    "HDC",
    "HEB",
    "HFA",
    "ICBA",
    "ICC",
    "IDB",
    "IEA",
    "JCB",
    "JDA",
]
OMIT = [
    "DDDAA",
    "DDDB",
    "EDCAA",
    "EDCB",
    "EEBAA",
    "EEBB",
    "FCCAA",
    "FCCB",
    "FDBAA",
    "FDBB",
    "FEAAA",
    "GCBAA",
    "GCBB",
    "GDAAA",
    "HBBAA",
    "HBBB",
    "HCAAA",
    "IBAAA",
    "JAAAA",
]
MIXED = ["CCCBAA", "CCCBB", "DDDAA", "DDDB", "EDCAA", "EDCB", "FCCAA", "FCCB"]
RAW = [
    "DDDAA",
    "DDDB",
    "EDCAA",
    "EDCB",
    "EEBB",
    "FCCAA",
    "FCCB",
    "FDBB",
    "GCBB",
    "HBBB",
]


def code(t):
    return "".join(chr(64 + i) for i in t)


def shape(s):
    return tuple(ord(q) - 64 for q in s)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def stage(folder, build=False):
    os.chdir(folder)
    os.environ["CHARACTERS"] = env["CHARACTERS"]
    sys.path[:0] = [str(folder), str(PAIR), str(HERE.parent)]
    if build:
        old.prepare()
    else:
        for f in nine.SOURCES + [ALG / "so9_window_20261221/mixed.cpp"]:
            shutil.copyfile(f, f.name)
        shutil.copyfile(ALG / "so9_window_20261221/native.py", "native.py")
        env["SEVEN"] = str(HERE.parent)
        for f in [ALG / "so9_window_20261221/so9.patch", HERE.parent / "so7.patch"]:
            call(["patch", "-s", "-p0", "-i", f])
    for key in ["spectrum.py", "spin.py"]:
        f = Path(key)
        src = f.read_text()
        previous = 29 if build else 27
        n = previous // 2 + 1
        src = (
            src.replace(str(previous), "30")
            .replace(f"range(8, {n})", "range(8, 16)")
            .replace(f"range({n})", "range(16)")
            .replace(f"range(3, {n} - sum(t))", "range(3, 16 - sum(t))")
        )
        f.write_text(src)
        py(key)
        print(hashlib.sha256(f.read_bytes()).hexdigest(), key)
    if build:
        env["BASISMB"] = "850"
        call(["patch", "-s", "-p0", "-i", ODD / "group.patch"])
        omit = Path("omit.cpp")
        last = 't==part("ECBBA")'
        assert omit.read_text().count(last) == 1
        omit.write_text(
            omit.read_text().replace(
                last, last + ' || t==part("DCBBB") || t==part("EBBBB")'
            )
        )
        call(
            [
                nine.CXX,
                "-std=c++20",
                "-O3",
                "-I",
                nine.FRONT,
                "omit.cpp",
                "field.o",
                "-lz",
                *nine.BLAS,
                "-o",
                "omit",
            ]
        )
        for key in ["group.hpp", "rank.cpp"]:
            f = Path(key)
            f.write_text(
                (ODD / key)
                .read_text()
                .replace("degree(t.s) - 10", "degree(t.s) - 8")
                .replace("2 * (10 + p)", "2 * (8 + p)")
            )
        call(
            [
                nine.CXX,
                "-std=c++20",
                "-O3",
                "-I",
                nine.FRONT,
                "rank.cpp",
                "field.o",
                "-lz",
                *nine.BLAS,
                "-o",
                "rank",
            ]
        )
    shutil.copyfile(PAIR / "native.py", "native.py")
    s = (OTHER / "level.patch").read_text()
    s = s[s.index("--- native.py") :].replace("data/sp3.csv.gz", "data/so7.csv.gz")
    Path("level.patch").write_text(s)
    call(["patch", "-s", "-p0", "-i", "level.patch"])


def reduce_text(paths):
    rows = []
    for path in sorted(paths):
        for line in path.read_text().splitlines():
            v = line.split()
            if not v:
                continue
            tag = v[0]
            if tag == "e2":
                v = v[: v.index("cpu")]
            elif tag == "part":
                if v[3] != "q1":
                    continue
            elif tag == "op":
                if path.name.startswith("omit"):
                    v[0] = "omit"
                v = v[:9]
            elif tag == "raw":
                pass
            elif tag == "mixed" or tag == "primitive":
                v = v[:5]
            elif tag == "scalar":
                v = v[:6]
            else:
                continue
            if level(shape(v[1])) <= 30:
                rows.append(" ".join(v))
    return ("\n".join(sorted(rows)) + "\n").encode()


def cases():
    return {
        tuple(x["t"]): max((n for p, q, n in x["dims"] if not q), default=0)
        for x in json.load(open("e1.json"))
    }


def field(p):
    for k, f in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
        py(k + ".py", p, log=f + p)
    table, planes = "rules" + p, "b" + p
    call(["./ident", table], log="ident" + p + ".log")
    seq = []
    for t, n in sorted(cases().items(), key=lambda r: (sum(r[0]), r[0])):
        if not n:
            continue
        s = code(t)
        if level(t) == 30:
            seq.append(s)
        program = "rank" if s in LARGE else "base"
        call(["./" + program, table, planes, s], log="base" + p + ".log", append=True)
    print("new diagrams with open coordinates", len(seq))
    for s in seq:
        for program in ["single", "scalar", "delete", "fast"]:
            if program == "scalar" and sum(shape(s)) % 2:
                continue
            call(
                ["./" + program, table, planes, s],
                log="reduce" + p + ".log",
                append=True,
                **({"EVEN": "1", "SHORT": "1"} if program == "fast" else {}),
            )
    for tag, program, y, seq in (
        ("omit", "omit", [], OMIT),
        ("mixed", "mixed", ["11"], MIXED),
        ("raw", "twice", ["12"], RAW),
    ):
        for t in seq:
            extra = (
                {"EXCESS": "2"}
                if tag == "omit"
                else {"CHECK": "1"}
                if tag == "mixed"
                else {}
            )
            call(
                ["./" + program, table, planes, *y, t],
                log=tag + p + ".log",
                append=True,
                **extra,
            )
    data = reduce_text(
        [Path(tag + p + ".log") for tag in ("base", "reduce", "omit", "mixed", "raw")]
    )
    assert data == (HERE / "data" / ("endpoint-" + p + ".txt")).read_bytes()
    print(hashlib.sha256(data).hexdigest(), p)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise ValueError
    with TemporaryDirectory() as wd:
        stage(Path(wd).resolve(), True)
        for p in ("251", "239"):
            field(p)
