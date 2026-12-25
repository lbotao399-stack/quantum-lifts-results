"""Rebuild the stable product recipes and the finite diagonal restrictions."""

from hashlib import sha256
from pathlib import Path
import os, subprocess, sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / "so9_sp4_marked_20261221/planes"
F = ROOT / "frontier_20261220"
W = ROOT / "so7_sp3_window_20261221"
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
CXX = os.environ.get("CXX", "c++")
SOURCES = [
    F / (x + ".cpp") for x in "field prefix tail products rank differential".split()
]


def run(work):
    def call(args, path=work, output=None):
        if output:
            with (work / output).open("w") as f:
                subprocess.run(args, cwd=path, check=True, stdout=f)
        else:
            subprocess.run(args, cwd=path, check=True)

    for f in [
        HERE / "planes.py",
        HERE / "span.py",
        BASE / "assembly.py",
        BASE / "planes.cpp",
        BASE / "variation.cpp",
        W / "diagonal.cpp",
        W / "weyl.py",
        ROOT / "so9_sp4_window_20261221/weyl.py",
        BASE.parent / "ideal/identities.py",
        *SOURCES,
        F / "slots.cpp",
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    # Reuse the three-axis / A3 computation without a level-27 input table.
    s = (
        (W / "weyl.py")
        .read_text()
        .replace(
            "Path(__file__).resolve().parent.parent", "Path(" + repr(str(ROOT)) + ")"
        )
    )
    s = (
        s[: s.index("    from compare import SP")]
        + """    c.LIMIT["A"]=29
    make(list(c.diagrams("A")), int(sys.argv[1]))
"""
    )
    (work / "weyl29.py").write_text(s)
    flags = [CXX, "-std=c++20", "-O3", "-I", F]
    call(
        [*flags, W / "diagonal.cpp", *SOURCES, F / "slots.cpp", *LIB, "-o", "diagonal"]
    )
    for p in ("251", "239"):
        call([sys.executable, "-B", "weyl29.py", p], output="table")
        call(["./diagonal", "table"], output="diag")
        z = (work / "diag").read_bytes()
        assert z == (HERE.parent / "data/cartan.txt").read_bytes()
        print(p, "diagonal", len(z.splitlines()), sha256(z).hexdigest())
    # Evaluate exactly the same products on six planes and on three.
    s = (
        (BASE / "assembly.py")
        .read_text()
        .replace("Path(__file__).resolve().parents[2]", "Path(" + repr(str(ROOT)) + ")")
        .replace("(4, 7)", "(3, 6)")
    )
    tags = "HCC GDC FDCA GCCA FDD EED EDDA DCCBA EDD DDDA ECCB DDCB DCCB".split()
    s = s[: s.index("tags = ")] + f"tags = {tags!r}\n" + s[s.index("seq = {p for") :]
    (work / "assembly.py").write_text(s)
    s = (BASE / "planes.cpp").read_text().replace('"moment.cpp"', '"variation.cpp"')
    s = s.replace("unitary == 7", "unitary == 6").replace(
        "unitary != 7", "unitary != 6"
    )
    s = s.replace("y <= 14", "y <= 12").replace("n - y <= 2", "n - y <= 4")
    # Add the quartic current only on Y = 10 -> 12, excess one -> two.
    s = (
        s[: s.index("  if (y == 14")]
        + """
  if (y == 12 && d == 14)
    for (auto &[key,v] : history) {
      auto &[s,k]=key;
      if (k!=10 || degree(s)!=11 || !horizontal(s,t)) continue;
      auto Z=zeros(space,v.n);
      Paths q(s,0);
      vary(q,p,v.x,Z);
      sources.push_back({key,3});
      M=hcat(M,gather(Z));
    }
"""
        + s[s.index("  auto z = Factor") :]
    )
    (work / "planes.cpp").write_text(s)
    call([*flags, "-I", BASE, "planes.cpp", *SOURCES, *LIB, "-o", "planes"])
    for d in ("source", "pick", "r6", "r3"):
        (work / d).mkdir()
    for p in ("251", "239"):
        for w in ("6", "3"):
            call([sys.executable, "-B", "assembly.py", w, p], output="w" + w)
            print(
                p,
                w,
                *[
                    sha256((work / (tag + w)).read_bytes()).hexdigest()
                    for tag in ("w", "pow")
                ],
            )
            call([work / "planes", "../w" + w], work / ("r" + w), "l" + w)
        call([sys.executable, "-B", HERE / "span.py", p])


if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
