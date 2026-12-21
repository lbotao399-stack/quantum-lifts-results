"""Rank of the propagated difference between the two defining traces."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import run
from pages import data, orders, expand, shape, HERE


def source():
    s = (HERE / "harmonic.cpp").read_text()
    i = s.index("    auto V = dense")
    j = s.index("  }\n}\nint main", i)
    s = (
        s[:i]
        + """
    closed(op, scatter(q,space), p.spaces(y+1));
    int cols=U.n;
    auto augmented = Factor(hcat(U,q));
    auto incoming = Factor(std::move(U)).r;
    int gain = augmented.r - incoming;
    cout << "gain " << label << " " << y << " " << nh << " " << gain
         << " incoming " << incoming << " columns " << cols << " " << q.n << endl;
    if (!propagate) {
      assert(gain == 1 && incoming == 103);
      if(!nh)
        rep=select_cols(q, Vec{augmented.cols.at(incoming)-cols});
      calls++;
    } else positive+=gain;
"""
        + s[j:]
    )
    i = s.index("    if (!inside(t, {5, 4, 4})")
    j = s.index("    for (int y = 8;", i)
    return (
        s[:i]
        + """
    if(2*degree(t)+degree(t.substr(3))>29)
      continue;
"""
        + s[j:]
    ).replace("positive == 11", "positive == 39")


def verify(work):
    run.stage(work)
    d = data()
    *_, G, X, steps = orders(d)
    wanted = Counter(
        {(t, y): n for (t, y), n in G.items() if 2 * sum(t) + sum(t[3:]) <= 29}
    )
    assert len(wanted) == 30 and wanted.total() == 40
    for f in (
        Path(__file__),
        HERE / "pages.py",
        HERE / "data/sp2-31.json.gz",
        HERE / "data/cartan.txt",
    ):
        print(sha256(f.read_bytes()).hexdigest(), f.name)
    cpp = work / "lattice.cpp"
    cpp.write_text(source())
    print(sha256(cpp.read_bytes()).hexdigest(), cpp.name)
    run.call(
        work,
        run.CXX,
        "-std=c++17",
        "-O3",
        "-Wall",
        "-I",
        work,
        "-I",
        run.F,
        cpp,
        "prefix.cpp",
        "rank.cpp",
        *run.LINK,
        *run.LIB,
        "-o",
        "lattice",
    )
    for p in ("251", "239"):
        tab = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", tab)
        print(p, sha256(tab.read_bytes()).hexdigest())
        with TemporaryDirectory(dir=work) as tmp:
            v = run.call(tmp, work / "lattice", tab, stdout=subprocess.PIPE)
        visited = set()
        gained = Counter()
        for line in v.stdout.splitlines():
            print(line)
            if not line.startswith("gain "):
                continue
            _, a, y, h, n, _, r, _, c, cols = line.split()
            t, y = shape(a), int(y)
            assert (t, y, h) not in visited
            visited.add((t, y, h))
            assert d[t]["ranks"][y - 1] == int(r)
            assert d[t]["C"][y - 1] == int(c)
            if h != "0":
                assert (a, y, h, n) == ("DCC", 8, "1", "1")
            elif int(n):
                gained[t, y] = int(n)
        assert gained == wanted
        total = Counter()
        for q, n in expand(gained).items():
            if q[0] <= 29:
                total[q[0]] += n
        assert total.total() == 6186
        print(
            p,
            "types",
            len(gained),
            "copies",
            gained.total(),
            "components",
            total.total(),
        )
        print(sorted(total.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as tmp:
        verify(Path(tmp).resolve())
