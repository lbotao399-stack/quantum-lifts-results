"""Three simultaneous lower projections on the symplectic mixed map."""

from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from subprocess import PIPE

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "descent"))
from transport import OLD, old, call  # noqa: E402


def emit():
    import prefix

    prefix.setup(3, "C")

    def blocks():
        for t, n in [("EDBBB", 14), ("EBBBB", 12), ("DCBBB", 12), ("ECBBA", 12)]:
            for y in range(n - 1, n + 2):
                yield t, y

    prefix.make("C", list(blocks()))


def build(d):
    for f in [*sorted(old.SRC.glob("*.cpp")), old.SRC / "identities.py"]:
        (d / f.name).write_bytes(f.read_bytes())
    call(d, "patch", "-s", "-p0", "-i", old.THIRD)
    src = (OLD / "profiles.cpp").read_text().split("int main(")[0]
    (d / "profiles.hpp").write_text(src)
    src = (HERE.parent / "descent/removal.cpp").read_text().split("int main(")[0]
    start = src.index("    if (f && q.substr(k)")
    end = src.index("  return z;", start)
    src = (
        src[:start]
        + """    if (f && finish(p[0],q.substr(0,k))==low) {
      int m=k?strip(p[0],low,true).at(q.substr(0,k)).second:1;
      int n=strip(low,p.back(),false).at(q.substr(k)).second;
      z=centre(z+centre(f*m)*n);
    }
"""
        + src[end:]
    )
    (d / "projection.hpp").write_text(src)
    (d / "append.hpp").write_text(
        (OLD.parent / "so7_sp3_mixed_20261223/append.hpp")
        .read_text()
        .replace('#include "sym.hpp"', "")
    )
    for f in ["component.cpp", "planes.hpp"]:
        (d / f).write_bytes((HERE / f).read_bytes())
    old.colour.HERE = d
    old.colour.compile_in(d, ["component"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--table"]:
        emit()
    else:
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            build(base)
            tab = call(
                base,
                sys.executable,
                "-B",
                HERE / "component.py",
                "--table",
                stdout=PIPE,
            ).stdout
            for p in [251, 239]:
                with TemporaryDirectory(dir=base) as work:
                    d = Path(work)
                    (d / "input").write_text(tab)
                    lines = call(
                        d, base / "component", "input", str(p), stdout=PIPE
                    ).stdout.splitlines()
                    print("C projection", p)
                    for line in lines:
                        if line.startswith(("sym ", "image ", "multiple ")):
                            print(line)
                    print(
                        "coordinates digest",
                        sha256((d / "mixed").read_bytes()).hexdigest(),
                        flush=True,
                    )
