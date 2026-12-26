"""The remaining physical arrows, lower products and possible changes of rank."""

from collections import Counter, defaultdict
from fractions import Fraction
import csv
import gzip
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
B = ROOT / "so7_window_20261221" / "level30" / "data"
C = ROOT / "sp3_window_20261221" / "level30" / "data"
MIXED = ROOT / "so7_sp3_mixed_20261223" / "exact" / "results"
sys.path.insert(0, str(ROOT / "so9_window_20261221"))
from audit import weights  # noqa: E402


def shape(name):
    return tuple(ord(x) - 64 for x in name)


def name(t):
    return "".join(chr(x + 64) for x in t)


def level(t):
    return 2 * sum(t) + sum(t[3:])


def size(t):
    return sum(n for w, n in weights(t).items() if 2 * sum(t) + sum(w[3:]) <= 30)


def amount(tab):
    return sum(n * size(t) for (t, y), n in tab.items() if n)


def label(t, y):
    tail = sum(t[3:])
    return (*(2 * i + tail for i in (t + (0,) * 3)[:3]), t[3:].count(1), sum(t) - y)


def sub(u, t):
    return len(u) <= len(t) and all(i <= j for i, j in zip(u, t))


def vertical(u, t):
    return sub(u, t) and all(b - a <= 1 for a, b in zip(u + (0,) * len(t), t))


def rows(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def read(group):
    folder = B if group == "SO7" else C
    with gzip.open(folder / (group.lower() + ".json.gz"), "rt") as f:
        table = {tuple(v["t"]): v for v in json.load(f)}
    assert len(table) == 424

    def col(key):
        return Counter(
            {(t, y): n for t, v in table.items() for y, n in enumerate(v[key]) if n}
        )

    return table, col("H"), col("stable_image"), col("stable"), col("products")


def signed(group):
    table, full, stable, universal, products = read(group)
    diagonal = Counter({((), 0): 1})
    for v in (C / "cartan.txt").read_text().splitlines():
        tag, k, _, a = v.split()
        diagonal[shape(tag), int(k)] = int(a)
    native = full - stable
    assert stable + native == full
    out, inc = Counter(), Counter()
    if group == "SO7":
        for v in rows(B / "arrows.csv"):
            t = shape(v["source"])
            u = shape(v["target"])
            y, n = int(v["length"]), int(v["rank"])
            assert native[t, y] == int(v["outside_stable"])
            assert n * size(t) == int(v["components"])
            out[t, y] = inc[u, y] = n
    leading = stable - inc
    final = full - inc - out
    assert leading + inc == stable and final + inc + out == full
    assert not (diagonal - leading)
    simple, source = Counter(), Counter()
    for v in rows(B / "orders.csv"):
        if v["order"] != "1":
            continue
        t, u = map(shape, (v["input"], v["target"]))
        y, k = map(int, (v["Y"], v["length"]))
        n = int(v[group + "_simple"])
        if n:
            assert not inc[t, y] and not leading[u, k]
            assert label(t, y) == label(u, k) and k == y - 1
            assert universal[t, y] - stable[t, y] >= n
            assert final[u, k] == n
            simple[u, k] = source[t, y] = n
    assert amount(simple) == amount(source)
    residual = final - leading - simple
    assert leading + simple + residual == final
    initial = "DCCB" if group == "SO7" else "CBBBB"
    seeds = [(shape(initial), 10 if group == "SO7" else 9), (shape("ECCAA"), 10)]
    desc = Counter()
    for t, y in seeds:
        assert residual[t, y] == 1
        if name(t) == "ECCAA":
            assert full[t, y] - products[t, y] == 1
            assert products[t, y] - stable[t, y] == out[t, y]
            # A lower class of the same length outside proper products would
            # obstruct the lowering argument in the quotient by products.
            assert not any(k == y and u != t and sub(u, t) for u, k in full - products)
        else:
            assert not any(k == y and u != t and sub(u, t) for u, k in native)
        additions = {u: size(u) for u in table if vertical(t, u)}
        for u in additions:
            assert not simple[u, y]
            desc[u, y] += 1
        print(
            group,
            "base",
            name(t),
            y,
            level(t),
            "family",
            sum(additions.values()),
            *(f"{name(u)}={n}" for u, n in sorted(additions.items())),
        )
    assert desc == residual and len(residual) == 9
    index = defaultdict(list)
    for t, v in table.items():
        for y in range(len(v["H"])):
            index[label(t, y)].append((t, y))
    if group == "Sp3":
        first = shape("EBBB")
        assert not any(k == 9 and u != first and sub(u, first) for u, k in native)
        assert {u: n for (u, k), n in simple.items() if k == 9} == {
            u: 1 for u in table if vertical(first, u)
        }
    assert {k for t, k in simple} == ({11} if group == "SO7" else {9, 11})
    assert not any(k == 11 for t, k in residual)
    arrows = set()
    for (t, y), n in (final - leading).items():
        *w, e = label(t, y)
        for u, k in index[*w, e - 1]:
            arrows.add(
                (
                    group,
                    name(t),
                    y,
                    n,
                    y + 1 - k,
                    name(u),
                    k,
                    final[u, k],
                    diagonal[u, k],
                )
            )
    book = {
        tuple(int(x) if x.lstrip("-").isdigit() else x for x in v.values())
        for v in rows(B / "partners.csv")
        if v["group"] == group
    }
    assert book == arrows
    disputed = sorted(v for v in arrows if v[-2] != v[-1])
    extra = Counter()
    for _, tag, y, n, shift, dest, k, h, b in disputed:
        t = shape(tag)
        if simple[t, y]:
            assert simple[t, y] == n
            term = "divided"
        else:
            assert y == seeds[0][1] and vertical(seeds[0][0], t) and t != seeds[0][0]
            assert residual[t, y] == n
            term = "translated"
        extra[term] += 1
        print(group, tag, y, n, shift, dest, k, term)
    print(
        group,
        "tests",
        len(arrows),
        "nonempty",
        sum(v[-2] > 0 for v in arrows),
        dict(extra),
    )
    # For every remaining lowest product target find all even-length inputs,
    # matching charges directly with no imposed direction of shift.
    choices = Counter()
    for (t, y), n in residual.items():
        for u, k in index[label(t, y)]:
            if k % 2 == 0:
                diff = universal[u, k] - leading[u, k] - source[u, k]
                assert diff >= 0
                choices[u, k] = diff
    assert len(choices) == 10 and choices[shape("BBBBBB"), 8] == 0
    for t, y in seeds:
        inputs = [
            (name(u), k, universal[u, k], choices[u, k])
            for u, k in index[label(t, y)]
            if not k % 2
        ]
        expected = (
            [("ECCAA", 10, 87, 16)] if name(t) == "ECCAA" else [("DCCB", 10, 13, 7)]
        )
        assert inputs == expected
        assert not any(simple[u, k] for u, k in index[label(t, y)])
        print(group, "inputs to", name(t), y, inputs)
    # The only new low relations in the two propagation tests come from these
    # parents. Check their ranks after all hits, including hits at length eight.
    for tag, y, n in (
        ("CCBB", 8, 1),
        ("DCBA", 8, 1),
        ("DCBB", 10, 4),
        ("DCC", 8, 1),
        ("DCCA", 10, 1),
        ("DCBAA", 8, 1),
        ("DCCA", 8, 1),
        ("DCCAA", 10, 3),
        ("ECBA", 8, 1),
        ("ECBAA", 10, 9),
        ("ECCA", 10, 9),
    ):
        t = shape(tag)
        assert universal[t, y] - leading[t, y] == n
        assert leading[t, y] == diagonal[t, y] and not source[t, y]
        assert not any(simple[u, k] for u, k in index[label(t, y)])
        assert not any(residual[u, k] for u, k in index[label(t, y)])
    # The two components of the mixed product have no lowest output in the quotient.
    for z, dim in [("EDCB", 8), ("FCCB", 10)]:
        key = label(shape(z), 12)
        assert level(shape(z)) == 30 and size(shape(z)) == dim
        assert all(not residual[u, k] for u, k in index[key])
    numbers = tuple(map(amount, (full, out, final, leading, simple, residual)))
    assert (
        numbers
        == {
            "SO7": (20642218, 9568, 20623082, 20620824, 1388, 870),
            "Sp3": (20623082, 0, 20623082, 20616249, 5963, 870),
        }[group]
    )
    print(group, "states, pairs, final, leading, simple, outside", *numbers)
    return len(disputed)


def mixed():
    for tag in ("EDCB", "FCCB"):
        data = (MIXED / (tag + ".quot")).read_text().splitlines()
        assert data[0] == "8 15"
        entries = Counter()
        for row in data[1:]:
            i, j, v = row.split()
            entries[int(i), int(j)] = Fraction(v)
        assert entries[0, 0] == Fraction(-2048, 105) and entries[6, 1] == Fraction(
            -11773411328, 13365
        )
        assert all(not entries[i, 1] for i in range(6))
        print(tag, "nonzero coordinates", entries[0, 0], entries[6, 1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    assert signed("SO7") + signed("Sp3") == 13
    mixed()
