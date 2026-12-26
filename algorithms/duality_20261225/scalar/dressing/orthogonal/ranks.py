"""Build the two endpoint frames and check the stable and transgression minors."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import os
import sys
import json
import gzip
from tempfile import TemporaryDirectory
from shutil import copyfile

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[3]
OLD = ALG / "so9_odd_20261222"
sys.path.insert(0, str(OLD))
from run import nine, TABLE, EARLY, shape  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def edit(name, changes):
    p = Path(name)
    s = p.read_text()
    for a, b in changes:
        assert s.count(a) == 1, a
        s = s.replace(a, b)
    p.write_text(s)


def stage():
    os.environ["CHARACTERS"] = str(nine.CHAR)
    nine.ENV["PYTHONPATH"] = str(Path.cwd())
    for f in nine.SOURCES:
        copyfile(f, f.name)
    for patch in [nine.ROOT / "so9.patch", OLD / "cache.patch", OLD / "group.patch"]:
        nine.call(["patch", "-s", "-p0", "-i", patch])
    copyfile(OLD / "group.hpp", "group.hpp")
    Path("lower.hpp").write_text(
        (EARLY / "probes.cpp").read_text().split("void test(")[0]
    )
    for name in ["blocks.inc", "ranks.cpp", "products.cpp"]:
        copyfile(HERE / name, name)
    edit(
        "core.hpp",
        [
            ("Letter G[64]", "Letter G[66]"),
            ("rules[4][64]", "rules[4][66]"),
            ("  if (m < 96)", '  #include "blocks.inc"\n  if (m < 96)'),
            ("if (k > m)\n        break;", "if (k > m)\n        continue;"),
        ],
    )
    edit("deform.hpp", [("insertion[64]", "insertion[66]")])
    edit(
        "scalar.hpp",
        [
            ("assert(k <= 8)", "assert(k <= 10)"),
            (
                "      if (r == k) {",
                "      if (j+r>6 && j+r!=degree(t)) continue;\n      if (r == k) {",
            ),
        ],
    )
    sources = [
        HERE / "ranks.py",
        TABLE,
        nine.FRONT / "field.cpp",
        nine.FRONT / "field.hpp",
        nine.FRONT / "slots.cpp",
        nine.FRONT / "paths.hpp",
        nine.CHAR / "characters.py",
    ]
    sources.extend(sorted(Path.cwd().glob("*.hpp")))
    sources.extend(
        Path(s)
        for s in [
            "ranks.cpp",
            "products.cpp",
            "blocks.inc",
            "spin.py",
            "local.py",
            "spectrum.py",
            "loop.py",
            "insert.py",
        ]
    )
    h = sha256()
    for f in sources:
        h.update(f.name.encode() + b"\0" + sha256(f.read_bytes()).digest())
    print("endpoint source set", h.hexdigest(), flush=True)
    flags = [nine.CXX, "-O3", "-std=c++20", "-I", nine.FRONT]
    nine.call([*flags, "-c", nine.FRONT / "field.cpp", "-o", "field.o"])
    for target in ["ranks", "products"]:
        nine.call([*flags, target + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", target])


def dimensions():
    # Import the signed ten-mark spin count, with no old level cutoff.
    Path("e1.json").write_text("[]")
    sys.path.insert(0, str(Path.cwd()))
    from spectrum import c, stable
    import spin

    targets = [shape("JCCB"), shape("IBBBB")]

    def inside(s, t):
        return len(s) <= len(t) and all(x <= y for x, y in zip(s, t))

    spin.allowed = lambda s: any(inside(s, t) for t in targets)
    with gzip.open(TABLE) as f:
        tab = {tuple(row["t"]): row for row in json.load(f)}
    for t, expect, extra in zip(
        targets,
        [(6277, 37329, 96477), (238, 1915, 4497)],
        [(1, 1, 1, 1, 1), (1, 2, 2, 4, 7)],
    ):
        counts = spin.allcounts(sum(t))
        assert tuple(counts[t, i] for i in range(3)) == expect
        hooks = {}
        for d in range(10, sum(t) - 2):
            for s in c.partitions(d):
                if not inside(s, t):
                    continue
                for hook, n in spin.cyclic(sum(t) - d, 1).items():
                    m = n * dict(spin.lr(s, hook)).get(t, 0)
                    if not m:
                        continue
                    assert s in tab, (t, s)
                    block = tab[s]["checks"].get("open", [])
                    if block and block[0][2]:
                        assert m == 1
                        hooks[nine.label(s), hook[0]] = block[0][2]
        assert tuple(sorted(hooks.values())) == extra
        print(
            "open",
            nine.label(t),
            *expect,
            "hook coefficients",
            sorted(hooks.items()),
            flush=True,
        )
    z = sum(n * c.character(targets[1], w) for w, n in stable(16, 1).items())
    assert z == 35
    print("universal IBBBB at 16", int(z), flush=True)
    return tab


def new_order(p):
    # Change only the storage order of the width-two and width-three
    # letters. Combine exchanged two-path outputs of the same cut.
    def number(i):
        if 13 <= i <= 17:
            return i + 6
        if 19 <= i <= 23:
            return i - 6
        return i

    a = Path("rules" + p).read_text().splitlines()
    n = int(a[0].split()[1])
    g = {}
    for line in a[1 : 1 + n]:
        i, k, h, j, r = line.split()
        g[int(i)] = int(k), h, int(j), int(r)
    assert len(set(map(number, g))) == n
    rows = [a[0]]
    for i, v in sorted(g.items(), key=lambda x: number(x[0])):
        rows.append(" ".join(map(str, (number(i), *v))))
    r = Counter()
    for line in a[1 + n : a.index("-1")]:
        op, h, i, j, c = map(int, line.split())
        if op == 0 and j and number(i) > number(j):
            c *= (-1) ** (g[i][2] + g[j][2] - g[h][2] + g[i][3] * g[j][3])
            i, j = j, i
        r[op, number(h), number(i), number(j)] += c
    for k, c in r.items():
        if c % int(p):
            rows.append(" ".join(map(str, (*k, c % int(p)))))
    rows.extend(a[a.index("-1") :])
    Path("wide" + p).write_text("\n".join(rows) + "\n")
    path = Path("loop" + p)
    a = path.read_text().splitlines()
    for j in range(a.index("-1") + 1, len(a) - 1):
        k, h, g, i, x = map(int, a[j].split())
        a[j] = " ".join(map(str, [k, h, g, number(i), x]))
    path.write_text("\n".join(a) + "\n")


def run(p, tab):
    for src, tag in [("local", "rules"), ("insert", "in"), ("loop", "loop")]:
        nine.py(src + ".py", p, log=tag + p)
    small = "DDBB EBBA FBBB GBBA FBBAA EBBBA EBBBAA DBBB DBBAA CBBBA IBBA HBBB HBBAA GBBBA FCCB HCCB IBBBB".split()
    large = "ECC GCC FCCA ICC HCCA FCCB HCCB JCCB".split()
    nine.call(
        ["./ranks", "rules" + p, "small", *small],
        log="small.txt",
        VERIFY="1",
        BASISMB="1100",
    )
    nine.call(["./products", "rules" + p, "small"], log="products.txt")
    new_order(p)
    nine.call(["./ranks", "wide" + p, "large", *large], log="large.txt", BASISMB="1100")

    def check(file, tags):
        z = {}
        for line in Path(file).read_text().splitlines():
            if line.startswith("e2 "):
                _, tag, *a = line.split(" cpu ")[0].split()
                z[tag] = list(map(int, a))
                if tag not in ("IBBBB", "JCCB"):
                    b = tab[shape(tag)]["checks"].get("open", [])
                    assert z[tag][:3] == (b[0] if b else [0, 0, 0]), (tag, z[tag], b)
        assert set(z) == set(tags)
        return z

    x = check("small.txt", small)
    y = check("large.txt", large)
    for t in set(x) & set(y):
        assert x[t] == y[t]
    print("field", p, "calibrations", x["FCCB"], x["HCCB"])
    print("IBBBB", x["IBBBB"])
    for s in Path("products.txt").read_text().splitlines():
        if not s.startswith("t "):
            print(s)
    print("JCCB", y["JCCB"])
    lines = Path("large.txt").read_text().splitlines()
    j = next(i for i, line in enumerate(lines) if line.startswith("cross JCCB"))
    print("folded hook test", " ".join(lines[j].split()[:5]))
    for line in lines[j + 1 : j + 3]:
        print(line.rstrip())


def main():
    cwd = Path.cwd()
    with TemporaryDirectory() as d:
        try:
            os.chdir(d)
            stage()
            tab = dimensions()
            for p in ["251", "239"]:
                run(p, tab)
        finally:
            os.chdir(cwd)


if __name__ == "__main__":
    main()
