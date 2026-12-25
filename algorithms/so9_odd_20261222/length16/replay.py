"""Recompute the degree-seventeen KCC source and the six scalar target columns."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip
import os
import sys
import json
import shutil

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from run import ROOT, nine, shape, stage, TABLE

if not __debug__:
    raise RuntimeError("enable assertions")


def change(name, before, after):
    f = Path(name)
    source = f.read_text()
    assert source.count(before) == 1
    f.write_text(source.replace(before, after))


def build():
    stage()
    change("core.hpp", "Letter G[64]", "Letter G[66]")
    change("core.hpp", "rules[4][64]", "rules[4][66]")
    change("scalar.hpp", "assert(k <= 8)", "assert(k <= 10)")
    change(
        "scalar.hpp",
        "      if (r == k) {",
        """      // Retain the ten-mark sector and the full ordinary scalar dual.
      if (j + r > 6 && j + r != degree(t)) continue;
      if (r == k) {""",
    )
    shutil.copyfile(HERE / "product.cpp", "product.cpp")
    shutil.copyfile(ROOT / "short.cpp", "short.cpp")
    change(
        "short.cpp",
        '"FE", "FDA", "FCB", "EDB", "DDC"',
        '"JA", "IB", "HC", "HBA", "GBB"',
    )
    for f in (
        HERE / "replay.py",
        *map(Path, ("core.hpp", "scalar.hpp", "short.cpp", "fast.cpp", "product.cpp")),
    ):
        print(sha256(f.read_bytes()).hexdigest(), f.name)
    flags = [nine.CXX, "-O3", "-std=c++20", "-I", nine.FRONT]
    for name in ("short", "fast", "product"):
        nine.call([*flags, name + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", name])


def dimensions():
    sys.path.insert(0, os.getcwd())
    import spectrum

    spectrum.collect()
    spectrum.first_page()
    from spin import allr, cyclic, lr, allcounts, e

    tab = {tuple(r["t"]): r for r in json.load(gzip.open(TABLE))}
    t = shape("KCC")
    z = allcounts(17)
    assert (
        [z[t, i] for i in range(8)]
        == [e[t].get(i, 0) for i in range(8)]
        == [1161, 6052, 12025, 12867, 8051, 2828, 495, 35]
    )
    h = {u: [v[2] for v in row["checks"].get("open", [])] for u, row in tab.items()}
    h[t] = [1, 39, 0, 12, 0, 0, 0, 0]
    w = allr(h)[t]
    assert w == {
        (0, 0): 1,
        (1, 0): 39,
        (0, 1): 40,
        (3, 0): 12,
        (2, 1): 22,
        (1, 2): 20,
        (0, 3): 3,
    }
    print("KCC residual", sorted(w.items()))
    for i, q in [(1, 2), (0, 3)]:
        terms = Counter()
        for u, a in h.items():
            if len(a) <= i or not a[i] or 17 - sum(u) < 2 + q:
                continue
            for v, n in cyclic(17 - sum(u), q).items():
                m = dict(lr(u, v)).get(t, 0)
                if m:
                    terms[nine.label(u), nine.label(v)] += n * m * a[i]
        print(i, q, sorted(terms.items()))
        assert sum(terms.values()) == w[i, q]
    sp = json.load(gzip.open(ROOT / "symplectic/data/sp4.json.gz"))
    (s,) = [r["stable"] for r in sp if tuple(r["t"]) == t]
    assert s == [0] * 12 + [54, 0, 332, 0, 166, 0]
    target = tab[shape("JBBB")]
    assert target["H"][16] == target["stable_image"][16] == 6
    assert target["ideal_H"][16] == 17
    for name in "KCB JDB JCC JCBA LBB KBBA".split():
        v = tab[shape(name)]
        assert not v["checks"].get("jump")
        for y in (14, 16):
            assert v["stable"][y] - v["stable_image"][y] == v["ideal_H"][y]
    return tab


def field(p, tab):
    for src, tag in (("local", "rules"), ("loop", "loop"), ("insert", "in")):
        nine.py(src + ".py", p, log=tag + p)
    args = ["rules" + p, "b" + p]

    def compute(src, names, key):
        nine.call(["./" + src, *args, *names], log=key + p, VERIFY="1")
        seen = set()
        for line in Path(key + p).read_text().splitlines():
            if not line.startswith("e2 "):
                continue
            _, s, *v = line.split(" cpu ")[0].split()
            assert s not in seen
            seen.add(s)
            v = list(map(int, v))
            if s == "KCC":
                assert v[::3] == [1161, 6052, 12025, 12867, 8051, 2828, 495, 35]
                assert v[2::3] == [1, 39, 0, 12, 0, 0, 0, 0]
                assert all(
                    a == v[3 * i + 1] + v[3 * i + 2] + (v[3 * i - 2] if i else 0)
                    for i, a in enumerate(v[::3])
                )
                print(p, line)
            else:
                old = tab[shape(s)]["checks"].get("open", [])
                assert v == sum(old, []) or not (any(v) or old), (s, v, old)
        assert seen == set(names)
        print(p, key, " ".join(sorted(seen)))

    t = shape("KCC")
    small = sorted(
        {
            nine.label(s)
            for s in tab
            if sum(s) in (10, 12, 14)
            and len(s) <= 3
            and all(x <= y for x, y in zip(s, t))
        }
        | set("JA IB HC HBA GBB DDBB JBBB".split())
    )
    compute("base", small, "parents")
    nine.call(["./product", *args])
    nine.call(["./short", *args], log="short" + p)
    lines = Path("short" + p).read_text().splitlines()
    assert lines == [
        "nonquadratic " + name + " 4 " + ("F" if name in ("JA", "IB") else "DB") + " 1"
        for name in ("JA", "IB", "HC", "HBA", "GBB")
    ]
    for line in lines:
        print(p, line)
    compute("rank", ["KCC"], "large")
    compute("rank", "KCB JDB JCC JCBA LBB KBBA".split(), "prior")
    nine.call(["./fast", *args, "KCC"], log="restriction" + p, EVEN="1")
    a = Path("restriction" + p).read_text().splitlines()
    for line in a:
        print(p, line)
    assert [s.split()[:9] for s in a] == [
        x.split() for x in ("op KCC 1 39 39 40 40 150 0", "op KCC 3 12 12 22 22 152 0")
    ]
    print("checked", p, nine.usage())


if __name__ == "__main__":
    with TemporaryDirectory(suffix=".nosync") as scratch:
        os.chdir(scratch)
        build()
        data = dimensions()
        for prime in ("251", "239"):
            field(prime, data)
