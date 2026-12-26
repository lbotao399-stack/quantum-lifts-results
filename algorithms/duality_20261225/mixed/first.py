"""Test the image of the first supercharge on a kernel of trace identities."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from subprocess import PIPE
from hashlib import sha256

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "descent"))
from transport import OLD, old, call  # noqa: E402


def inputs(g, t, s):
    import prefix

    prefix.setup(4, g)
    y = sum(prefix.ids.code(t)) - 2
    prefix.make(g, [(t, y + i) for i in range(3)] + [(s, y + i - 1) for i in range(3)])


def build(d):
    for f in [*sorted(old.SRC.glob("*.cpp")), old.SRC / "identities.py"]:
        (d / f.name).write_bytes(f.read_bytes())
    src = (OLD / "profiles.cpp").read_text().split("int main(")[0]
    (d / "profiles.hpp").write_text(src)
    path = d / "matrices.cpp"
    src = path.read_text()
    for a, b in [
        ("int triple_sign", '#include "narrow.hpp"\nint triple_sign'),
        (
            "if (transpose) {",
            "if(project_block(M,input,v,i,h))return;\n  if (transpose) {",
        ),
        (
            "Mat M(transpose ? x.n : y.n, transpose ? y.n : x.n);",
            "Mat M=result_matrix(y.n,x.n,transpose);",
        ),
    ]:
        assert src.count(a) == 1
        src = src.replace(a, b)
    path.write_text(src)
    for f in ["first.cpp", "planes.hpp", "narrow.hpp"]:
        (d / f).write_bytes((HERE / f).read_bytes())
    old.colour.HERE = d
    old.colour.compile_in(d, ["first"])


def test(base, g, t, s, p):
    tab = call(
        base, sys.executable, "-B", HERE / "first.py", "--table", g, t, s, stdout=PIPE
    ).stdout
    with TemporaryDirectory(dir=base) as temp:
        d = Path(temp)
        (d / "input").write_text(tab)
        data = call(d, base / "first", "input", str(p), t, s, stdout=PIPE).stdout
        print("identity test", g, p)
        for line in data.splitlines():
            if line.startswith(("space ", "terminal ", "folded ", "pivots ", "ranks ")):
                print(line.split(" cpu ")[0])
        print(
            "digest",
            sha256(
                b"".join((d / f).read_bytes() for f in ["cycles", "quantum"])
            ).hexdigest(),
            flush=True,
        )


if __name__ == "__main__":
    if sys.argv[1:2] == ["--table"]:
        inputs(*sys.argv[2:])
    else:
        with TemporaryDirectory() as temp:
            b = Path(temp).resolve()
            build(b)
            for p in [251, 239]:
                for g in "CB":
                    test(b, g, "FECB", "EDBBB", p)
