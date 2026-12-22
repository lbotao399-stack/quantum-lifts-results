"""Check every GFD ideal row needed for the compact level-34 comparison."""

from collections import Counter
from pathlib import Path
import gzip, hashlib, json, os, shutil
from tempfile import TemporaryDirectory
from run import ROOT, nine, bounds, shape, stage


def setup():
    stage()
    shutil.copyfile(ROOT / "short.cpp", "short.cpp")
    flags = [nine.CXX, "-O3", "-std=c++20", "-I", nine.FRONT]
    for f in [ROOT / "sector.py", Path("fast.cpp"), Path("short.cpp")]:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    for n in ("fast", "short"):
        nine.call([*flags, n + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", n])


def check(tab):
    from spin import allr, lr, cyclic

    t = shape("GFD")
    h = {s: [v[2] for v in row["checks"].get("open", [])] for s, row in tab.items()}
    h[t] = [0, 47, 0, 19, 0, 0, 0, 0]
    w = allr(h)[t]
    assert w == {
        (1, 0): 47,
        (0, 1): 55,
        (0, 2): 4,
        (1, 1): 3,
        (3, 0): 19,
        (2, 1): 50,
        (1, 2): 30,
        (0, 3): 5,
        (2, 2): 1,
        (3, 2): 1,
        (3, 1): 1,
    }
    print("open and positive factors", sorted(w.items()))
    for i, q in [(1, 2), (0, 3), (2, 2), (3, 1), (3, 2)]:
        terms = Counter()
        for s, a in h.items():
            if len(a) <= i or not a[i] or 17 - sum(s) < 2 + q:
                continue
            for u, n in cyclic(17 - sum(s), q).items():
                m = dict(lr(s, u)).get(t, 0)
                if m:
                    terms[nine.label(s), nine.label(u)] += n * m * a[i]
        print(i, q, sorted(terms.items()))
        assert sum(terms.values()) == w[i, q]
        if (i, q) == (3, 2):
            assert terms == {("EEC", "BAA"): 1}
        if (i, q) == (3, 1):
            assert terms == {("FDD", "BA"): 1}
        if (i, q) == (2, 2):
            assert terms == {("FDC", "BAA"): 1}
    v = Counter()
    for (i, q), m in w.items():
        v[17 - i - q] += m
    for y in [14, 15]:
        v[y] -= 4
    assert v == {12: 1, 13: 2, 14: 100, 15: 3, 16: 102}
    sp = json.load(gzip.open(ROOT / "symplectic/data/sp4.json.gz"))
    (s,) = [r["stable"] for r in sp if tuple(r["t"]) == t]
    assert s == [0] * 10 + [11, 0, 166, 0, 403, 0, 144, 0]
    print("length stable ideal stable_image extra finite")
    for y in range(10, 18):
        image = s[y] - v[y] if y % 2 == 0 else 0
        extra = v[y + 1] if y % 2 == 0 else 0
        print(y, s[y], v[y], image, extra, image + extra)


def run(p, tab):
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
            if s == "GFD":
                assert v[::3] == [1822, 11137, 24444, 27771, 17963, 6460, 1147, 74]
                assert v[2::3] == [0, 47, 0, 19, 0, 0, 0, 0]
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

    t = shape("GFD")
    small = sorted(
        {
            nine.label(s)
            for s in tab
            if sum(s) in (10, 12, 14)
            and len(s) <= 3
            and all(x <= y for x, y in zip(s, t))
        }
        | set("FE FDA FCB EDB DDC".split())
    )
    compute("base", small, "parents")
    nine.call(["./short", *args], log="short" + p)
    z = Path("short" + p).read_text().splitlines()
    assert z == [
        "nonquadratic " + s + " 4 " + ("BBB" if s == "FCB" else "DB") + " 1"
        for s in ["FE", "FDA", "FCB", "EDB", "DDC"]
    ], z
    for line in z:
        print(p, line)
    compute("rank", ["GFD"], "large")
    compute("rank", "FEE FFD GED GFC HEC".split(), "prior")
    for k, expected in [("3", "16 16 50 50 205 3"), ("1", "47 47 55 55 113 0")]:
        if k == "1":
            compute("rank", ["FFCA"], "four")
        f = "substitute" + k + p
        nine.call(["./fast", *args, "GFD"], log=f, EXCESS=k)
        (a,) = Path(f).read_text().splitlines()
        assert a.startswith("op GFD " + k + " " + expected + " "), a
        print(p, a)
    print("checked", p, nine.usage())


if __name__ == "__main__":
    with TemporaryDirectory(suffix=".nosync") as d:
        os.chdir(d)
        setup()
        tab = bounds()
        check(tab)
        for p in ("251", "239"):
            run(p, tab)
