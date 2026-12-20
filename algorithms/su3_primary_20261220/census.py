"""Compact singlet branching, all Taylor descendants, both conjugation signs and all lower levels."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import gzip
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parent
FILE = ROOT.parent / "frontier_20261220/data/su3-32.json.gz"


def low(t):
    return 2 * sum(t) + sum(t[3:])


def vertical(s, t):
    return len(s) <= len(t) and all(
        i - j in (0, 1) for i, j in zip(t, s + (0,) * len(t))
    )


def label(t):
    return "".join(chr(64 + i) for i in t)


def remove(a):
    # A shortened one-row module has only its hook descendants. Omit the vacuum.
    roots = {}
    for t in sorted(a, key=lambda t: (sum(t), t)):
        n = a[t]
        for s, v in roots.items():
            if vertical(s, t) and (len(s) > 1 or t[0] == s[0]):
                n -= v
        assert n >= 0, (t, n)
        if n:
            roots[t] = n
    return roots


def branch(theta, dots, t):
    # Multiplicity of the compact dotted singlet from the two vertical strips.
    theta = tuple(i for i in theta if i)
    if len(theta) > len(t) or sum(theta) + 2 * dots != sum(t):
        return 0
    pad = theta + (0,) * (len(t) - len(theta))
    more = []
    fixed = []
    for i, (x, y) in enumerate(zip(t, pad, strict=True)):
        if x - y not in (0, 1, 2):
            return 0
        if x - y == 1:
            more.append(i)
        if x - y == 2:
            fixed.append(i)

    def ways(k):
        if not 0 <= k - len(fixed) <= len(more):
            return 0
        n = 0
        for u in combinations(more, k - len(fixed)):
            shape = list(pad)
            for i in (*u, *fixed):
                shape[i] += 1
            n += all(i >= j for i, j in zip(shape, shape[1:]))
        return n

    result = ways(dots) - ways(dots + 1)
    assert result >= 0
    return result


def top(t):
    n = list(t[:3]) + [0] * 3
    p = len(t[3:])
    q = t[3:].count(2)
    return (p, q, *n[:3])


def main():
    raw = FILE.read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "9bc3dabd5a308324d0a49aa8e24798bc787f0ab70d2f35d76daebe428b505aaa"
    )
    table = {
        tuple(v["t"]): v for v in json.loads(gzip.decompress(raw)) if low(v["t"]) <= 30
    }
    assert len(table) == 424
    primary = []
    for y in range(1, 16):
        for sign in (-1, 1):

            def values(t):
                if not t or sum(t) < y:
                    return 0, 0
                a = table[t]
                opp = a["opposite"][y]
                return (
                    (a["H"][y] - opp, a["stable"][y]) if sign == (-1) ** y else (opp, 0)
                )

            full, stable = (remove({t: values(t)[j] for t in table}) for j in range(2))
            for t in sorted(full.keys() | stable.keys()):
                h, s = full.get(t, 0), stable.get(t, 0)
                assert 0 <= s <= h
                primary.append([list(t), y, sign, low(t), list(top(t)), h, s])
    extra = [(label(t), y, e, j, h - s) for t, y, e, j, _, h, s in primary if h > s]
    assert extra == [("BBBBB", 7, -1, 24, 1), ("GDD", 10, -1, 30, 1)]
    print("all lower diagrams", len(table), "nonstable primary multiplicities", extra)
    rows = []
    for n, spin in ((7, 5), (4, 3)):
        for spin2 in (spin + 1, spin, spin - 1):
            for s in range(5):
                theta = (n - s, 4 - s, 4 - s)
                y = n + 8 - s - spin2
                weight = (s, s, *theta)
                C = Counter()
                for t, v in table.items():
                    b = branch(theta, s, t)
                    if not b:
                        continue
                    out = v["rank_by_sign"][y][1]
                    inc = v["rank_by_sign"][y - 1][1]
                    count = v["C"][y][1]
                    proper = v["proper_by_sign"][y][1]
                    stable = v["stable"][y] if y % 2 else 0
                    for i, x in enumerate(
                        (count, inc, out, count - inc - out, stable, proper)
                    ):
                        C[i] += x * b
                matches = [
                    (label(t), h, k)
                    for t, a, e, j, q, h, k in primary
                    if e == -1 and y == a and tuple(q) == weight
                ]
                h = sum(t[1] for t in matches)
                stable = sum(t[2] for t in matches)
                row = [n, spin2, s, y, *(C[i] for i in range(6)), h, stable]
                rows.append(row)
                if matches:
                    print(row, matches)
    totals = [
        list(map(sum, zip(*(r[4:] for r in rows[i : i + 5]), strict=True)))
        for i in range(0, 30, 5)
    ]
    assert totals[:3] == [
        [42725, 8251, 34206, 268, 268, 268, 1, 1],
        [100623, 34206, 65857, 560, 559, 559, 14, 13],
        [130080, 65857, 63579, 644, 643, 643, 8, 8],
    ]
    assert [r[-2:] for r in totals[3:]] == [[0, 0], [2, 1], [0, 0]]
    print("full compact sectors", totals)
    result = dict(
        primary_columns=["t", "Y", "C", "j", "lowest_weight", "H", "stable"],
        primary=primary,
        counts_columns=[
            "R1_plus_JL",
            "twice_JL",
            "dot_pairs",
            "Y",
            "cochains",
            "in",
            "out",
            "H",
            "stable",
            "proper",
            "primaries",
            "stable_primaries",
        ],
        counts=rows,
    )
    data = (json.dumps(result, sort_keys=True, indent=1) + "\n").encode()
    dest = ROOT / "census.json"
    if sys.argv[1:] == ["--record"]:
        dest.write_bytes(data)
    assert dest.read_bytes() == data
    print("census", len(primary), "rows", hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    assert sys.argv[1:] in ([], ["--record"])
    main()
