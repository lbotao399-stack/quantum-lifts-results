"""Multiplication of two orthogonal first images with the quadratic hook."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from subprocess import PIPE
from hashlib import sha256

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "descent"))
from transport import OLD, old, call  # noqa: E402


def emit():
    import prefix

    prefix.setup(3, "B")
    prefix.make(
        "B",
        [
            (t, y + i)
            for t, y in [("EDBBB", 14), ("EBBBB", 12), ("DCBBB", 12)]
            for i in range(2)
        ],
    )


def build(d):
    for f in [*sorted(old.SRC.glob("*.cpp")), old.SRC / "identities.py"]:
        (d / f.name).write_bytes(f.read_bytes())
    src = (OLD / "profiles.cpp").read_text().split("int main(")[0]
    (d / "profiles.hpp").write_text(src)
    (d / "append.hpp").write_text(
        (OLD.parent / "so7_sp3_mixed_20261223/append.hpp")
        .read_text()
        .replace('#include "sym.hpp"', "")
    )
    for f in ["product.cpp", "planes.hpp"]:
        (d / f).write_bytes((HERE / f).read_bytes())
    old.colour.HERE = d
    old.colour.compile_in(d, ["product"])


if __name__ == "__main__":
    if sys.argv[1:] == ["--table"]:
        emit()
    else:
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            build(base)
            tab = call(
                base, sys.executable, "-B", HERE / "product.py", "--table", stdout=PIPE
            ).stdout
            for p in [251, 239]:
                with TemporaryDirectory(dir=base) as work:
                    d = Path(work)
                    (d / "input").write_text(tab)
                    data = call(
                        d, base / "product", "input", str(p), stdout=PIPE
                    ).stdout
                    for line in data.splitlines():
                        if line.startswith(("identity ", "products ", "joint ")):
                            print(line)
                    print(
                        "profile digest",
                        sha256((d / "profiles").read_bytes()).hexdigest(),
                        flush=True,
                    )
