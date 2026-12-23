"""Build all four mixed tensors in temporary directories."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import subprocess, sys

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
OLD = ALG / "so9_sp4_marked_20261221/ideal"
sys.path.insert(0, str(OLD))
import importlib.util

spec = importlib.util.spec_from_file_location("marked", OLD / "replay.py")
marked = importlib.util.module_from_spec(spec)
spec.loader.exec_module(marked)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def prepare(d):
    for name in ("basis", "colour", "matrices", "paths"):
        s = (OLD / (name + ".cpp")).read_text()
        if name == "colour":
            s = s.replace("sp ? c - 8 : c - 9", "sp ? c - 6 : c - 7").replace(
                "if (a[0] < 10)", "if (a[0] < 8 && t[0] >= 8)"
            )
        if name == "matrices":
            s = s.replace("int angular(", "Shape cutshape;\nint angular(")
            s = s.replace(
                "using Tag = tuple<Step, Step, int, int, int>;",
                "using Tag = tuple<Step, Step, int, int, int, Shape>;",
            )
            s = s.replace("job.kind, surplus});", "job.kind, surplus, cutshape});")
            s = s.replace(
                "  assert(horizontal(r, V)",
                "  if (!cutshape.empty()) r = cutshape;\n  assert(horizontal(r, V)",
            )
            assert s.count("cutshape") == 4
        (d / (name + ".cpp")).write_text(s)
    s = (ALG / "so_sp_magnetic_20261223/profiles.cpp").read_text().split("int main(")[0]
    (d / "sym.hpp").write_text(s)
    for f in [*HERE.glob("*.hpp"), HERE / "products.cpp"]:
        (d / f.name).write_bytes(f.read_bytes())
    marked.HERE = d
    marked.compile_in(d, ["products"])
    for f in sorted(d.iterdir()):
        if f.suffix in (".cpp", ".hpp"):
            print(digest(f), f.name)
    for g in "BC":
        pairs = []
        if g == "B":
            pairs.extend(["CCC:8", "CCC:9"])
            for k in "DCCB CCBBA DBBBA DCBB EBBB".split():
                b = 10 if k == "DCCB" else 9
                pairs.extend(f"{k}:{i}" for i in range(b, b + 3))
        for k, b in [
            ("CBBBB", 9),
            ("EDCB", 12),
            ("FCCB", 12),
            ("DCBBB", 11),
            ("EBBBB", 11),
        ]:
            pairs.extend(f"{k}:{i}" for i in range(b, 14 if b >= 11 else 12))
        out = d / g
        with out.open("w") as f:
            marked.command(
                d, sys.executable, "-B", HERE / "tables.py", g, *pairs, stdout=f
            )
        print(g, digest(out), flush=True)
        assert (
            digest(out)
            == dict(
                B="88dfe3abd23451d6f26b44e3e690934d793e219f265bfbab3ec755dc2a288a0b",
                C="d6404d41171d40509794b1fc8cfc2119c5cfacaa203dd367a394239e17d8f8cf",
            )[g]
        )


def build(d):
    prepare(d)
    for p in (251, 239):
        for t in ("FCCB", "EDCB"):
            for g in "BC":
                r = d / (g + t + str(p))
                r.mkdir()
                with (r / "log").open("w") as f:
                    marked.command(r, d / "products", d / g, str(p), t, stdout=f)
                lines = (r / "log").read_text().splitlines()
                print(g, t, p)
                for l in lines:
                    if l.split()[0] in (
                        "route",
                        "residual",
                        "section",
                        "freedom",
                        "file",
                        "kernel",
                        "source",
                        "primitive",
                        "split",
                    ):
                        print(l.partition(" cpu ")[0])
                sys.stdout.flush()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise ValueError
    from tensor import check

    with TemporaryDirectory() as tmp:
        work = Path(tmp).resolve()
        build(work)
        check(work)
