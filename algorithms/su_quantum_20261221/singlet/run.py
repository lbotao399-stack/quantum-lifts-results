"""Build the projected product, nine relations, the ordered dotted map and duals."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import platform
import subprocess
import flint, numpy

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
WIN = ALG / "su3_window_20261221"
ONE = ALG / "su3_d1_20261221"
sys.path[:0] = [str(ONE), str(WIN)]
from verify import casimir
from replay import BASE, PY, LIB, CXX, call

if not __debug__:
    raise RuntimeError("enable assertions")


def pins():
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        flint.__version__,
        numpy.__version__,
        flush=True,
    )
    print(subprocess.check_output([CXX, "--version"], text=True).splitlines()[0])
    files = {
        *HERE.glob("*.cpp"),
        *HERE.glob("*.hpp"),
        *HERE.glob("*.py"),
        ONE / "verify.py",
        WIN / "solve.cpp",
        WIN / "replay.py",
        WIN / "window.py",
        WIN / "level36/data/su3-36.json.gz",
        ALG / "g2_d2_20261219/checks/components.py",
    }
    files.update(
        BASE / n
        for n in [
            "field.cpp",
            "field.hpp",
            "tail.hpp",
            "rank.hpp",
            "paths.hpp",
            "slots.cpp",
            "unitary.py",
            "tables.py",
        ]
    )
    files.update(
        BASE / (s + ".cpp")
        for s in ["prefix", "tail", "products", "differential", "rank"]
    )
    files.update(
        ALG / "su_windows_20261220" / s for s in ["characters.py", "colour.py"]
    )
    for f in sorted(files):
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ALG))
    sys.stdout.flush()


def run(work, record):
    pins()
    call(work, [*PY, HERE / "labelled.py"])
    flags = [CXX, "-std=c++17", "-O3", "-Wall", "-I", BASE]
    objs = []
    for s in ("solve", "prefix", "tail", "products", "differential", "rank"):
        objs.append(s + ".o")
        call(
            work,
            [
                *flags,
                "-c",
                (WIN if s == "solve" else BASE) / (s + ".cpp"),
                "-o",
                objs[-1],
            ],
        )
    for name in ("products", "action"):
        call(work, [*flags, HERE / (name + ".cpp"), *objs, *LIB, "-o", name])
    (work / "cas").write_text(casimir())
    for p in [251, 239]:
        d = work / str(p)
        d.mkdir()
        call(d, [*PY, BASE / "tables.py", "SU3", 36, p, 1, "table"])
        print(
            p,
            "finite table",
            sha256((d / "table").read_bytes()).hexdigest(),
            flush=True,
        )
        call(d, [work / "products", "table"])
        call(d, [work / "action", "table", work / "cas"])
        call(d, [*PY, HERE / "dual.py", p, *(["--record"] if record else [])])
    print("verified two signed systems", flush=True)


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    with TemporaryDirectory() as tmp:
        run(Path(tmp), bool(sys.argv[1:]))
