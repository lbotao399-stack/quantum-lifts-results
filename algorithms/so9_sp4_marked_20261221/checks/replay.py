"""Check endpoint reconnections directly on the matching basis."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from hashlib import sha256

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ideal"))
from replay import command, FRONT, CXX, LIB  # noqa: E402

if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    with TemporaryDirectory() as d:
        work = Path(d)
        source = (FRONT / "slots.cpp").read_text()
        (work / "angular.hpp").write_text(
            source[: source.index("void read_tables(")]
            + source[source.index("int ntab(") :]
        )
        source = (FRONT / "prefix.cpp").read_text()
        (work / "open.hpp").write_text(
            source[: source.index("Mat single2(")].replace(
                "links[c][b]", "paircol(c,b)"
            )
        )
        file = HERE / "matching.cpp"
        print(sha256(file.read_bytes()).hexdigest(), file.name)
        command(
            work,
            CXX,
            "-std=c++20",
            "-O3",
            "-I",
            FRONT,
            "-I",
            work,
            file,
            FRONT / "field.cpp",
            *LIB,
            "-o",
            "matching",
        )
        for p in ("251", "239"):
            for f in ("B", "C"):
                command(work, work / "matching", f, p)
