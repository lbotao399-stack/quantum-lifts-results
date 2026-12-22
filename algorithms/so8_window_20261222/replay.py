"""Fresh SO8 ranks and first maps. Use 'full' to include every Taylor diagram."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "adjoint_paths_20261222"))
from engine import build, tables, census, digest, run, env, py


def main(mode):
    assert mode in ("smoke", "full")
    for f in sorted(here.glob("*.py")):
        digest(f)
    run(here, [*py, "triality.py"])
    targets = [] if mode == "full" else ["CCCB", "BBBBB", "CCC", "BBBB"]
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        build(d, here)
        run(d, [*py, here / "casimir.py"], env=dict(env, ROOTS="D4", PRIME="251"))
        digest(d / "cas")
        for p in (251, 239):
            t = tables(d, "D4", p, 28)
            with TemporaryDirectory(dir=d) as folder:
                run(folder, [d / "first", t, d / "cas", "CCC", "BBBB", "CCCB", "BBBBB"])
            t = tables(d, "D4", p, 26, True)
            for trace in (False, True):
                census(d, here, t, "D4", p, 24, targets, trace)


if __name__ == "__main__":
    main(sys.argv[1])
