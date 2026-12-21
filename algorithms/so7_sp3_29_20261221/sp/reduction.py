"""Fresh replay of the C3 endpoint calculation and native ledger."""

from prepare import ROOT, OLD
from dimensions import REGION, code, read, hooks
from collections import Counter
from pathlib import Path
import os, subprocess, sys

FRONT = OLD.parent / "frontier_20261220"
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
    assert set(D) == set(REGION)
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
    assert (len(joint), sum(tested.values()), sum(a.values()), sum(b.values())) == (
        107,
        380325,
        2038,
        365,
    )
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
        assert a[t, i + 1] == u and b[t, i] == w and 0 <= r <= min(u, w)
        checks[t]["cross"][i] = r
        a[t, i + 1] -= r
        b[t, i] -= r
    assert not pairs and min(a.values()) >= 0
    print("cross rank", sum(sum(z["cross"].values()) for z in checks.values()))
    projection = process(["./project", "scalar.tab", "part1", *map(code, seq)])
    return a, b, checks, projection
