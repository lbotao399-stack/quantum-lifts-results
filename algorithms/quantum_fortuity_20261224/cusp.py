"""All physical product shifts at the weak ends. This uses no dot filtration."""

from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
QUANTUM = ALG / "su_quantum_20261221"
sys.path.insert(0, str(QUANTUM))
import primary as base  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def top(t, y):
    """Level, the three doubled R_i+J_L, dotted spin twice, left spin twice."""
    z = sum(t[3:])
    return base.level(t), *(2 * q + z for q in t[:3]), t[3:].count(1), sum(t) - y


def inputs(t, y, sign=None):
    # v adds both dots in going from the input to the excess.
    out = set()
    for v in range(2 - t[2], t[3:].count(2) + 1):
        u = tuple(k + v for k in t[:3]) + (2,) * (-v) + t[3 + max(0, v) :]
        z = y + v
        assert top(t, y) == top(u, z)
        if 2 <= z <= sum(u) and (-1) ** z == (sign if sign else 1):
            out.add((base.code(u), z))
    return out


def unitary(verbose=False):
    lowest = Counter()
    keys = set()
    labels = Counter()
    for s, row in sorted(
        base.rows.items(), key=lambda p: (base.level(base.shape(p[0])), p[0])
    ):
        t = base.shape(s)
        for y, (h, k) in enumerate(zip(row["H"], row["stable"], strict=True)):
            # The first hit is subtracted from both the survivor and the product
            # dimension. Only the paired source changes their difference.
            h -= int((s, y) == ("FFF", 11))
            for sign in (1, -1):
                opposite = row["opposite"][y]
                m = opposite if sign != (-1) ** y else h - k - opposite
                m -= sum(
                    a
                    for (u, b, c), a in lowest.items()
                    if y == b and sign == c and base.vertical(u, t)
                )
                if not m:
                    continue
                assert m == 1
                lowest[t, y, sign] = m
                candidates = inputs(t, y, sign)
                # Independently find every coincident physical label.
                same = {
                    (a, i)
                    for a in base.rows
                    if len(a) >= 3
                    for i in range(2, base.degree(a) + 1)
                    if (-1) ** i == sign and top(base.shape(a), i) == top(t, y)
                }
                assert candidates == same, (s, y, candidates, same)
                keys.update(candidates)
                labels[top(t, y), sign] += 1
                if verbose:
                    print("SU3", base.level(t), s, y, sign, sorted(candidates))
    assert len(lowest) == 26
    assert not labels[top(base.shape("EEEB"), 11), -1]
    assert labels[top(base.shape("CCCBBB"), 10), 1] == 1
    assert ("BBBBB", 7) in keys
    keys.remove(("BBBBB", 7))  # No cubic trace fits inside this diagram.
    old = base.candidates()
    assert len(old) == 14 and old <= keys and len(keys) == 39
    return keys


def closure(keys):
    nodes = set()

    def visit(s, y):
        if (s, y) in nodes:
            return
        nodes.add((s, y))
        for a, b, _ in base.parents(s, y):
            visit(a, b)

    for key in sorted(keys):
        visit(*key)
    assert len(nodes) == 1165
    return nodes


def signed():
    with (ALG / "so9_sp4_33_20261221/data/comparison.csv").open() as f:
        rows = {(r["shape"], int(r["Y"])): r for r in csv.DictReader(f)}
    with (ALG / "so9_sp4_marked_20261221/data/gains.csv").open() as f:
        gains = list(csv.DictReader(f))
    expected = {
        "FCCB-12": 12,
        "CCCBBA-12": 2,
        "GCCAA-12": 18,
        "DCCBB-12": 7,
        "GCCB-12": 19,
        "FDCB-12": 24,
        "FCCBA-12": 26,
        "FEE-14": 29,
        "EEEA-14": 17,
    }
    for group in ("SO9", "Sp4"):
        inc = Counter(
            (v["target"], int(v["length"])) for v in gains if v["group"] == group
        )
        loss = Counter((v["source"], int(v["Y"])) for v in gains if v["group"] == group)
        tests = set()
        for (s, y), row in sorted(rows.items()):
            raw = int(row[group + "_outside"])
            m = raw - inc[s, y]
            assert 0 <= m <= 1
            if m or (group == "SO9" and raw):
                cases = inputs(base.shape(s), y)
                print(group, s, y, "before/after", raw, m, sorted(cases))
                for a, b in cases:
                    v = rows[a, b]
                    name = f"{a}-{b}"
                    count = int(v["stable"]) - int(v[group + "_leading"])
                    assert count == expected[name] + loss[a, b]
                    tests.add(name)
        assert tests == set(expected) - (
            {"EEEA-14", "CCCBBA-12"} if group == "Sp4" else set()
        )
    return expected


def relations(n, s, y):
    from counts import powers, evaluate

    with gzip.open(ALG / f"su_windows_20261220/data/su{n}.json.gz") as f:
        rows = {tuple(v["t"]): v for v in json.load(f)}
    end = base.shape(s)
    primary = {}
    for t in sorted(rows, key=lambda t: (sum(t), t)):
        if sum(t) < y or not base.inside(t, end):
            continue
        free = sum(v * evaluate(t, c) for c, v in powers(n, y, sum(t) - y).items())
        assert free.denominator == 1
        finite = rows[t]["stable"][y]
        prior = sum(m for u, m in primary.items() if base.vertical(u, t))
        primary[t] = int(free) - finite - prior
        assert primary[t] >= 0
        if t == end:
            result = (int(free), finite, prior, primary[t])
            print(f"SU{n}", s, y, "free, stable, translated relations, rest", result)
    return result


if __name__ == "__main__":
    assert relations(3, "BBBBB", 7) == (0, 0, 0, 0)
    assert relations(3, "DDD", 9) == (9, 1, 6, 2)
    assert relations(4, "DBBBB", 9) == (11, 8, 3, 0)
    assert relations(4, "FDD", 11) == (139, 30, 90, 19)
    assert inputs(base.shape("DBBBB"), 9, -1) == {("FDD", 11), ("DBBBB", 9)}
    keys = unitary(True)
    print("SU3 inputs, closure", len(keys), len(closure(keys)))
    print("signed kernel counts", signed())
