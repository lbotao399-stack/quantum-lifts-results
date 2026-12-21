"""Fresh replay of the C3 endpoint calculation and native ledger."""

from prepare import ROOT, OLD, prepare
from dimensions import REGION, check, base, code, read, hooks, terminal
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, os, subprocess, sys, resource, shutil

FRONT = ROOT.parent / "frontier_20261220"
env = {
    **os.environ,
    "PYTHONDONTWRITEBYTECODE": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "2",
    "VERIFY": "1",
}
for key in ["DETAIL", "OUTPUT", "CHAIN", "NOSECTION", "PYTHONOPTIMIZE", "BASISMB"]:
    env.pop(key, None)


def process(args, **opts):
    return subprocess.run(
        list(map(str, args)),
        text=True,
        check=True,
        env={**env, **opts},
        stdout=subprocess.PIPE,
    ).stdout


def compile_code():
    prepare()
    cxx = os.environ.get("CXX", "c++")
    flags = [cxx, "-std=c++20", "-O3", "-I", FRONT]
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    sources = ["source", "inter", "project"]
    for name in sources:
        shutil.copyfile(ROOT / (name + ".cpp"), name + ".cpp")
    for f in sorted(
        list(Path.cwd().glob("*"))
        + list(ROOT.glob("*.py"))
        + [
            FRONT / p
            for p in (
                "field.cpp",
                "slots.cpp",
                "paths.hpp",
                "field.hpp",
                "arithmetic.cpp",
            )
        ]
        + [OLD / "spectrum.py", ROOT.parent / "su_windows_20261220/characters.py"]
    ):
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    process([*flags, "-c", FRONT / "field.cpp", "-o", "field.o"])
    for prog in sources + ["arithmetic"]:
        src = FRONT / "arithmetic.cpp" if prog == "arithmetic" else prog + ".cpp"
        process([*flags, src, "field.o", "-lz", *libs, "-o", prog])
    print(process(["./arithmetic"]).strip())


def tables(p):
    for script, args, name in [
        ("local", [], "local.tab"),
        ("scalar", [14], "scalar.tab"),
        ("rules", ["cross"], "inter.tab"),
        ("rules", ["insert"], "in" + p),
    ]:
        Path(name).write_text(
            process([sys.executable, "-B", ROOT / (script + ".py"), p, *args])
        )


def rank(rows, m):
    expected = {
        (t, p): n
        for t, z in rows.items()
        for (j, p, q), n in z.items()
        if m == j and not q
    }
    assert hooks(expected) == {
        (t, p, q): n for t, z in rows.items() for (j, p, q), n in z.items() if m == j
    }
    cutoff = 4 if m == 1 else 9
    shapes = sorted(set(t for t, p in expected), key=lambda t: (sum(t), t))
    result = process(
        [
            "./source",
            "scalar.tab" if m == 1 else "local.tab",
            m,
            cutoff,
            "part" + str(m),
            *map(code, shapes),
        ]
    )
    total = Counter()
    h = Counter()
    records = {}
    for row in result.splitlines():
        z = row.split()
        assert z[0] == "e2"
        t = read(z[1])
        ranks = list(map(int, z[2 : z.index("cpu")]))
        assert len(ranks) == 3 * (sum(t) - cutoff + 1)
        prev = 0
        for p, (dim, r, a) in enumerate(zip(ranks[::3], ranks[1::3], ranks[2::3])):
            assert min(r, a) >= 0 and dim == prev + r + a
            prev = r
            if dim:
                total[t, p] = dim
                records.setdefault(t, {})[p] = [dim, r, a]
            if a:
                h[t, p] = a
        assert not prev
    assert dict(total) == expected
    return h, records, shapes


def vertical(t, u):
    return len(t) <= len(u) and all(
        a - b in (0, 1) for a, b in zip(u, t + (0,) * len(u))
    )


def calculate(p, D, rows):
    tables(p)
    a, x, seq = rank(rows, 1)
    b, y, second = rank(rows, 2)
    joint = set(seq) & set(second)
    v = process(["./inter", 4, "part", *map(code, sorted(joint))], CHAIN="1")
    tested = {
        read(t): int(k)
        for tag, t, k in map(str.split, v.splitlines())
        if tag == "chain"
    }
    assert set(tested) == joint
    print("full chain", p, len(joint), sum(tested.values()), "entries")
    print("field", p, "initial", sum(a.values()), sum(b.values()))
    assert all((sum(t) - i) % 2 == 0 for t, i in a)
    pairs = {(t, i) for t, i in b if a[t, i + 1]}
    args = [s for t, i in sorted(pairs) for s in (code(t), i)]
    cross = process(["./inter", 4, "part", *args])
    checks = {
        t: dict(one=x.get(t, {}), two=y.get(t, {}), cross={}, operation={})
        for t in REGION
    }
    for line in cross.splitlines():
        v = line.split()
        assert v[0] == "cross"
        t = read(v[1])
        i, u, w, r = map(int, v[2:6])
        pairs.remove((t, i))
        assert a[t, i + 1] == u and b[t, i] == w == r
        checks[t]["cross"][i] = r
        a[t, i + 1] -= r
        b[t, i] -= r
    assert not pairs and min(a.values()) >= 0
    assert all((sum(t) - i) % 2 == 0 for (t, i), n in b.items() if n)
    bottom = {read("FCC"), read("FDAA")}
    assert +b == Counter(
        {(t, sum(t) - 12): sum(vertical(s, t) for s in bottom) for t in REGION}
    )
    assert sum(b.values()) == 8
    H = hooks(a)
    H.update(hooks({(t, i + 2): h for (t, i), h in b.items()}))
    ideal = Counter()
    extra = Counter()
    for (t, i, q), n in H.items():
        length = sum(t) - i - q
        assert length in (8, 10, 12)
        ideal[t, length] += n
        extra[length, q] += n
    for t in REGION:
        d = sum(t)
        assert terminal(t) == D[t]["stable"][d] - ideal[t, d]
    print(
        "after crossing",
        sum(a.values()),
        sum(b.values()),
        "with positive hooks",
        sorted(extra.items()),
    )
    projection = process(["./project", "scalar.tab", "part1", *map(code, seq)])
    ranks = Counter()
    core = Counter()
    for v in projection.splitlines():
        z = v.split()
        assert z[0] == "op"
        t = read(z[1])
        i, h, k, u, r, n = map(int, z[2:])
        assert h >= a[t, i] >= k and u >= r == H[t, i - 1, 1]
        assert not (t, i) in ranks
        ranks[t, i] = k
        checks[t]["operation"][i] = [a[t, i], k, r, n]
        core[t, i] = r
    assert +core == Counter({(t, i + 1): h for (t, i, q), h in H.items() if q == 1})
    defect = Counter(
        {
            (t, sum(t) - 10): sum(vertical(s, t) for s in (read("EBBB"), read("CBBBB")))
            for t in REGION
        }
    )
    assert +defect == Counter(
        {
            (read(w), sum(read(w)) - 10): 1
            for w in ["EBBB", "CBBBB", "FBBB", "ECBB", "EBBBA"]
        }
    )
    assert Counter({k: n for k, n in a.items() if k[1]}) - ranks == +defect
    for t, i in +defect:
        if i == 1:
            assert D[t]["stable"][10] == ideal[t, 10] - 1
    print(
        "one exterior pair",
        sum(ranks.values()),
        sum(core.values()),
        "defects",
        sorted(code(t) for t, i in +defect),
    )
    return ideal, checks


def main(record):
    D = check()
    first = base(D)
    compile_code()
    print(process([sys.executable, "-B", ROOT / "crossproof.py"]).strip())
    a = calculate("251", D, first)
    assert calculate("239", D, first) == a
    from extra import test

    test(a[0])
    from ledger import save

    save(D, *a, record)
    z = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(
        "passed",
        round(z.ru_utime + z.ru_stime, 2),
        "child CPU seconds",
        z.ru_maxrss,
        "max RSS",
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError("run with assertions enabled, optionally with --record")
    with TemporaryDirectory() as wd:
        os.chdir(wd)
        main("--record" in sys.argv)
