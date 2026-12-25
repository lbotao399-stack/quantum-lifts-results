"""Exact incident counts from each changed diagram and the two smaller complexes."""

from collections import Counter
import csv
from hashlib import sha256
import sys
from blocks import (
    ALG,
    BASE,
    HERE,
    START,
    base,
    census,
    changes,
    code,
    dims,
    previous,
    tail,
)
from magnetic import rows
import current
import review
import recompute


def reference(g, t):
    a = base(g)[t]
    y = 2 * START[g] + 2
    return tuple(a["ideal_out"][y:])


def special(g, r, s, t, y):
    # Kernel of H(I) -> H(C), one copy per ordinary diagram, prior to weight expansion.
    if g == "C":
        return int(s == 1 and t == (2 * r - 1, 2, 2, 2) and y == 2 * r + 4)
    if y == 2 * r + 5:
        return [
            {(2 * r, 3, 3): 1, (2 * r - 1, 4, 3): 3},
            {(2 * r - 1, 3, 3): 1, (2 * r - 2, 4, 3): 1, (2 * r - 2, 3, 3, 1): 1},
            {},
            {},
        ][s].get(t, 0)
    if y == 2 * r + 3:
        return [
            {},
            {(2 * r - 2, 4, 3): 1, (2 * r - 2, 3, 3, 1): 1},
            {(2 * r - 2, 3, 3): 1, (2 * r - 3, 4, 3): 1, (2 * r - 3, 3, 3, 1): 1},
            {},
        ][s].get(t, 0)
    return 0


def ledger():
    out = {}
    with recompute.DATA.open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == recompute.FIELDS
        for g, r, s, k, y, n, m, lift, first, second in reader:
            key = (g, int(r), int(s), k, int(y))
            assert key not in out and all(len(x) == 64 for x in (first, second))
            out[key] = int(n), int(m), int(lift) if lift else None
    return out


def incidents(emit=False):
    slots = ledger()
    changing = changes()
    assert sum(map(len, changing.values())) == 95
    counts = Counter()
    by = {}
    report = []
    for g, start in START.items():
        for r in range(start, 9):
            Y = 2 * r + 2
            total = Counter()
            for s in range(4):
                for t, m in census(r, s).items():
                    n = dims(g, r, s, t)
                    changed = t in changing.get((g, r, s), ())
                    u = previous(t)
                    prior = by.get((g, r - 1, s, u))
                    if r == start:
                        rank = reference(g, t)
                    elif not changed:
                        assert dims(g, r - 1, s, u) == n
                        rank = prior
                    else:
                        rank = []
                        for i, x in enumerate(n):
                            y = Y + i
                            if y == Y and s == 0 and (g, r, code(t)) != ("C", 5, "IEB"):
                                assert prior[0] == dims(g, r - 1, s, u)[0] == x
                                rank.append(x)
                                continue
                            size, z, h = slots.pop((g, r, s, code(t), y))
                            assert size == x and 0 <= z <= x
                            inc = rank[-1] if rank else 0
                            if y % 2 == 0 and sum(t) - y <= 3:
                                assert h == x - inc - z
                                counts["symbols"] += 1
                                counts["increment"] += h
                            else:
                                assert h is None
                            rank.append(z)
                        assert s != 0 or rank[0] == n[0]
                    assert len(rank) == len(n) and not rank[-1]
                    by[g, r, s, t] = tuple(rank)
                    for i, x in enumerate(n):
                        y = Y + i
                        h = x - rank[i - 1] - rank[i]
                        kernel = special(g, r, s, t, y)
                        assert h >= kernel
                        if y % 2:
                            assert h == kernel, (g, r, s, t, y, h, kernel)
                        elif changed:
                            assert kernel == 0
                        if r == start:
                            b = base(g)[t]
                            assert (
                                b["ideal_H"][y] == h
                                and h - kernel == b["stable"][y] - b["stable_image"][y]
                            )
                        if prior is not None and not changed:
                            assert kernel == special(g, r - 1, s, u, y - 2)
                        e = sum(t) - y
                        total[s, e, "loss"] += m * (h - kernel)
                        total[s, e + 1, "outside"] += m * kernel
                        if r == 6:
                            report.append(
                                [
                                    g,
                                    s,
                                    code(t),
                                    m,
                                    y,
                                    x,
                                    rank[i - 1],
                                    rank[i],
                                    h,
                                    h - kernel,
                                    kernel,
                                ]
                            )

            def losses(e):
                return sum(total[s, e, "loss"] for s in range(4))

            def outside(e):
                return sum(total[s, e, "outside"] for s in range(4))

            by[g, r] = [v for e in (3, 2, 1) for v in (losses(e), outside(e))]
            assert not outside(4) and not outside(5)
            print("rank", r, g, "losses and additions at excess 3,2,1", by[g, r])
    assert not slots and counts == {"symbols": 190, "increment": 1317}
    print("changed diagrams", 95, dict(counts))
    p = HERE / "rank6.csv"
    fields = "group dots diagram weight_copies length identities split_in split_out ideal_H into_stable kernel".split()
    if emit:
        with p.open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([fields, *report])
    with p.open(newline="") as f:
        assert list(csv.reader(f)) == [fields, *[list(map(str, z)) for z in report]]
    print("rank six rows", len(report), sha256(p.read_bytes()).hexdigest())
    return by


def compare(by):
    for r, v in rows(10):
        if r < 5:
            continue
        u = [x + y for x, y in zip(v[::2], v[1::2])]

        def expand(g):
            q = by[g, min(r, 8)]
            return [x - z + w for x, z, w in zip(u, q[::2], q[1::2])]

        b, c = expand("B"), expand("C")
        assert by["B", min(r, 8)][1::2] == [5, 10, 10]
        assert by["C", min(r, 8)][1::2] == [0, 1, 0]
        answer = b[1] - 5 - 10
        assert answer == c[1] == u[1] - (444 if r == 5 else 447)
        assert b[0] - 5 == c[0] and b[2] - 20 == c[2]
        print(
            r,
            "universal",
            u,
            "SO",
            b,
            "Sp",
            c,
            "units",
            answer,
            answer - 1,
            "survivors",
            answer,
        )
        if r == 6:
            assert b == [96187, 74012, 50407] and c == [96182, 73997, 50387]
            assert answer - 3287 == 70710


def package():
    for f in [
        *sorted(HERE.glob("*.py")),
        HERE / "profiles.cpp",
        HERE / "four.patch",
        recompute.DATA,
        *BASE.values(),
        recompute.THIRD,
        ALG / "sp_product_family_20261221/skew.py",
        ALG / "sp_product_family_20261221/marked.py",
        ALG / "sp4_product_20261221/terminal.py",
        ALG / "so9_window_20261221/audit.py",
        ALG / "so9_sp4_window_20261221/products.py",
        *sorted(recompute.SRC.glob("*.cpp")),
        recompute.SRC / "identities.py",
        recompute.SRC / "replay.py",
        ALG / "su_windows_20261220/characters.py",
        *[
            ALG / "frontier_20261220" / f
            for f in ("paths.hpp", "slots.cpp", "prefix.cpp", "field.hpp", "field.cpp")
        ],
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ALG))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--matrices"], ["--write"]):
        raise ValueError("run with assertions and a supported option")
    package()
    tail()
    if "--matrices" in sys.argv:
        recompute.run()
    current.run()
    review.run()
    compare(incidents("--write" in sys.argv))
