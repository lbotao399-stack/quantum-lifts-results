"""Independent protected-word kernels by polynomial evaluation at two, five and six planes."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import os, sys, subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = ROOT / "so9_sp4_marked_20261221/planes"
F = ROOT / "frontier_20261220"
CXX = os.environ.get("CXX", "c++")
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
SMALL = ROOT / "so9_sp4_window_20261221"
from pages import data, orders

LINK = [
    F / (k + ".cpp") for k in "field prefix tail products rank differential".split()
]


def run(work):
    for f in [
        HERE / "plane_check.py",
        HERE / "pages.py",
        HERE / "current.cpp",
        HERE / "data/sp2-31.json.gz",
        SMALL / "diagonal.cpp",
        ROOT / "so7_sp3_29_20261221/compare.py",
        ROOT / "so9_window_20261221/audit.py",
        HERE / "relations.py",
        BASE / "assembly.py",
        BASE / "planes.cpp",
        BASE / "variation.cpp",
        BASE.parent / "ideal/identities.py",
        ROOT / "so9_sp4_window_20261221/weyl.py",
        ROOT / "su_windows_20261220/characters.py",
        ROOT / "so11_window_20261220/spectrum.py",
        *LINK,
        *(
            F / s
            for s in ("paths.hpp", "field.hpp", "tail.hpp", "rank.hpp", "slots.cpp")
        ),
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    env = dict(os.environ)
    for k in ("PYTHONPATH", "PYTHONOPTIMIZE"):
        env.pop(k, None)

    def call(*args, cwd=work, out=None):
        if out is not None:
            with (work / out).open("w") as stream:
                subprocess.run(args, check=True, env=env, cwd=cwd, stdout=stream)
        else:
            subprocess.run(args, check=True, env=env, cwd=cwd)

    flags = [CXX, "-std=c++20", "-O3", "-I", F]
    s = (SMALL / "weyl.py").read_text()
    s = (
        s.replace(
            "Path(__file__).resolve().parents[1]", "Path(" + repr(str(ROOT)) + ")"
        )
        .replace("four planes", "two planes")
        .replace("RANK = 4", "RANK = 2")
        .replace("SIZE = 384", "SIZE = 8")
        .replace("((4,), ()) and N == 20", "((2,), ()) and N == 5")
        .replace("0, 4, N", "0, 2, N")
        .replace("B4", "C2")
    )
    s = (
        s[: s.index("    from compare import")]
        + """    c.LIMIT["C2"]=31
    make(list(c.diagrams("C2")), int(sys.argv[1]))
"""
    )
    (work / "weyl.py").write_text(s)
    s = (
        (SMALL / "diagonal.cpp")
        .read_text()
        .replace("four independent", "two independent")
        .replace("unitary == 4", "unitary == 2")
        .replace("d <= 8", "d <= 4")
        .replace("n > 8", "n > 4")
    )
    (work / "diagonal.cpp").write_text(s)
    for f in LINK:
        call(*flags, "-c", f)
    obj = [f.stem + ".o" for f in LINK]
    call(*flags, "diagonal.cpp", F / "slots.cpp", *obj, *LIB, "-o", "diagonal")
    for p in ("251", "239"):
        call(sys.executable, "-B", "weyl.py", p, out="table")
        with TemporaryDirectory(dir=work) as z:
            call(work / "diagonal", "../table", cwd=z, out="diag")
        v = (work / "diag").read_bytes()
        assert v == (HERE / "data/cartan.txt").read_bytes()
        print(p, "Cartan", len(v.splitlines()), sha256(v).hexdigest())
    steps = orders(data())[-1]
    for W in (5, 6):
        tags = sorted(
            {s for s, y, *_ in steps if (y <= 10) == (W == 5)}
            | ({"CBBBB", "CCCAA", "ECCBA", "DDAA"} if W == 5 else set())
        )
        t = (
            (BASE / "assembly.py")
            .read_text()
            .replace(
                "Path(__file__).resolve().parents[2]", "Path(" + repr(str(ROOT)) + ")"
            )
            .replace("(4, 7)", f"(2, {W})")
        )
        t = (
            t[: t.index("tags = ")]
            + f"tags = {tags!r}\n"
            + t[t.index("seq = {p for") :]
        )
        t = (
            t[: t.index("            if j != 0 and j not in steps(0)")]
            + t[t.index("            h = len(A[i].keys()") :]
        )
        (work / "assembly.py").write_text(t)
        s = (
            (BASE / "planes.cpp")
            .read_text()
            .replace('"moment.cpp"', '"current.cpp"')
            .replace("unitary == 7", f"unitary == {W}")
            .replace("unitary != 7", f"unitary != {W}")
            .replace("y <= 14", f"y <= {2 * W}")
            .replace("n - y <= 2", "n - y <= " + ("6" if W == 5 else "3"))
        )
        s = (
            s[: s.index("  if (y == 14")]
            + """
  if (label=="EDCA-10" || label=="EDD-10" || label=="FDC-10")
    for(auto &[key,v]:history){
      auto &[s,k]=key;
      if(k!=y-2||degree(s)!=d-3||!horizontal(s,t))continue;
      if(d==13 && serial(s)!="DDAA")continue;
      Mat M1(n,v.n);
      if(n&&!v.x.empty()){
        auto V=zeros(space,v.n);
        Paths q(s,0);
        act(q,p,v.x,V);
        M1=gather(V);
        if(d==12){
          auto T=zeros(space,v.n);
          vary(q,p,v.x,T);
          assert(M1.buf==gather(T).buf);
        }
      }
      M=hcat(M,M1);
      sources.push_back({key,3});
    }
"""
            + s[s.index("  auto z = Factor") :]
        )
        (work / "planes.cpp").write_text(s)
        call(*flags, "-I", BASE, "-I", HERE, "planes.cpp", *obj, *LIB, "-o", "planes")
        for d in ("r" + str(W), "r2", "pick", "source"):
            (work / d).mkdir(exist_ok=True)
        for p in ("251", "239"):
            for w in (str(W), "2"):
                call(sys.executable, "-B", "assembly.py", w, p, out="w" + w)
                print(
                    p,
                    w,
                    *[
                        sha256((work / (tag + w)).read_bytes()).hexdigest()
                        for tag in ("w", "pow")
                    ],
                )
                call(work / "planes", "../w" + w, cwd=work / ("r" + w), out="l" + w)
            call(sys.executable, "-Bu", HERE / "relations.py", p, str(W))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as d:
        run(Path(d).resolve())
