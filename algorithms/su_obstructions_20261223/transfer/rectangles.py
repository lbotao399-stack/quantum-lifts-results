"""The nine-letter SU(3) singlet and two nonzero quadratic products."""

import argparse
import gzip
import json
import re
import sys
from contextlib import redirect_stdout
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from ihf import HERE, PY, build, cartan, pcode, run, sha, shape, tables
from primaries.verify import PREVIOUS, c, code, level

if not __debug__:
    raise RuntimeError("enable assertions")

# Negative charge conjugation. Length, incoming, outgoing, difference.
BASES = {
    "BBBBB": (7, 42, 25, 1),
    "BBBBBAAA": (7, 1280, 1462, 1),
    "BBBBBBAAA": (9, 7438, 4543, 1),
    "BBBBBBB": (7, 749, 1133, 0),
    "BBBBBBBA": (9, 4589, 2913, 0),
    "BBBBBBBB": (9, 5635, 4434, 1),
    "BBBBBBBBB": (11, 18612, 8369, 1),
}

MIDDLE = {
    "CCCBBBB": (9, 115080, 153756, 84),
    "CCCBBBA": (9, 91303, 101552, 94),
    "CCBBBBB": (9, 42051, 43167, 28),
    "CCCBBB": (9, 19447, 17825, 28),
    "CCBBBBA": (9, 32898, 27423, 28),
    "CCBBBB": (9, 6756, 4515, 7),
}
DIAGONAL = dict(CCCBBBB=81, CCCBBBA=90, CCBBBBB=27, CCCBBB=27, CCBBBBA=26, CCBBBB=6)


def horizontal(tag):
    t = shape(tag)
    for s in product(*(range(j, i + 1) for i, j in zip(t, (*t[1:], 0)))):
        yield sum(t) - sum(s), code(tuple(i for i in s if i))


def parent_test():
    rows = json.load(gzip.open(PREVIOUS))
    assert min(level(r["t"]) for r in rows if r["stable"] != r["H"]) == 24
    assert set(horizontal("BBBBBBBB")) == {
        (0, "BBBBBBBB"),
        (1, "BBBBBBBA"),
        (2, "BBBBBBB"),
    }
    assert (2, "BBBBBAAA") in set(horizontal("BBBBBBAAA"))
    assert (2, "BBBBBBBB") in set(horizontal("BBBBBBBBB"))
    print("nonstable threshold 24", sha(PREVIOUS))


def primitive():
    p = list(horizontal("CCCBBBB"))
    assert len(p) == len(MIDDLE) and {s for _, s in p} == MIDDLE.keys()
    for packet in (dict((s, v[-1]) for s, v in MIDDLE.items()), DIAGONAL):
        terms = [(-1) ** k * packet[s] for k, s in p]
        assert sum(terms) == 11
        print("lowest", terms, sum(terms))
    # Check every scalar in the vertical-strip decomposition through this top.
    tested = []
    for t in sorted(c.shapes(shape("CCCBBBB")), key=lambda u: (sum(u), u)):
        if sum(t) <= 9:
            continue
        for k in product((0, 1), repeat=len(t)):
            s = tuple(v - i for v, i in zip(t, k))
            if sum(s) < 9 or not any(k) or tuple(sorted(s, reverse=True)) != s:
                continue
            n = sum(k)
            value = (
                n * (sum(t) - 1)
                - sum(v - i for i, (v, b) in enumerate(zip(t, k), 1) if b)
                - n * (n - 1) // 2
            )
            assert 0 < value < 251
            tested.append(value)
    print("strip units", len(tested), min(tested), max(tested))


def table(d, prime, tags):
    setup = tables.setup

    def restrict(*args):
        setup(*args)
        allrows = sorted(
            set().union(*(tables.c.shapes(shape(t)) for t in tags)),
            key=lambda u: (sum(u), u),
        )
        tables.c.diagrams = lambda _: allrows

    tables.setup = restrict
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 48, prime, 1, d / "table")
    finally:
        tables.setup = setup
    print(prime, "table", sha(d / "table"))
    (d / "frames").mkdir()


def split(d, tag, expected, options):
    y, i, j, h = expected
    log = run(d, ["./kernel", "table", tag], tag + ".split", LAST_Y=y + 1, **options)
    r = pcode(log)
    assert r[y - 1] == (i, 0) and r[y] == (j, h) and r[y + 1][1] == 0, (tag, r)
    print("ranks", tag, y, i + j + h, i, j, h, r[y - 2][0], r[y + 1][0])


def augmented(d, s, y, log, options, **extra):
    pivot = d / f"piv.{s}.1.{y}"
    parked = d / "plain"
    pivot.rename(parked)
    try:
        v = run(
            d, ["./kernel", "table", s], log, AUGMENT=y, LAST_Y=y, **options, **extra
        )
    finally:
        parked.rename(pivot)
    assert "verified on all" in v
    return v


def cycle(d, s, options):
    y, i, j, h = BASES[s]
    assert h == 1
    v = augmented(d, s, y, s + ".cycle", options)
    assert f"total {i} + rank {j} + free 1 = {i + j + 1} + 0" in v
    seed = d / (s + ".seed")
    (d / "solution.bin").rename(seed)
    assert seed.stat().st_size == 4 + i + j + 1
    print("cycle", s, y, sha(seed))


def quadratic(d, s, t, options):
    y = BASES[s][0]
    z, b, c, h = BASES[t]
    assert z == y + 2 and h == 1
    (d / "plan").write_text(f"2\n{s} {y} 1 0\n{t} {z} 1 1\n{s} {y} 1 0 0\n")
    log = run(d, ["./words", "0"], t + ".product", **options)
    assert f"closed {t} " in log
    if b + c + 1 < 15000:
        assert f"old product comparisons {b + c + 1}" in log
    v = augmented(d, t, z - 1, t + ".minor", options, EXTRA="marked.bin", COLUMNS=1)
    assert f"+ rank {b + 1} + free 0 =" in v
    assert (
        "augmented 0 from 0 excluding 1" in v
        and f"verified on all {b + c + 1} rows" in v
    )
    print("product", s, t, b, b + 1, sha(d / "marked.bin"))


def pairing(d, prime, opts):
    log = run(d, [*PY, HERE / "zero_weight.py", str(prime)], "edges.log")
    assert f"zero weight {prime} 70 exchange and bracket tests 472" in log
    print(log.strip(), sha(d / f"z.{prime}"))
    for tag, cols in (("BBBBB", 73), ("BBBBBAAA", 1881), ("BBBBBBBB", 9989)):
        y = BASES[tag][0]
        v = run(d, ["./diagonal_cycle", tag, str(y), "1"], tag + ".functional", **opts)
        vals = list(map(int, re.findall(r" pairing (-?\d+)", v)))
        assert len(vals) == 3 and any(vals)
        assert v.count(f"verified on {cols} inputs") == 3, (tag, v)
        print("Cartan pairing", tag, prime, vals, "on", cols)
        if tag == "BBBBBBBB":
            assert vals == {251: [-12, 14, 125], 239: [88, 48, 2]}[prime]


def check(d):
    parent_test()
    build(d, ("kernel", "words", "diagonal_cycle"))
    for prime in (239, 251):
        at = d / str(prime)
        at.mkdir()
        for exe in ("kernel", "words", "diagonal_cycle"):
            (at / exe).symlink_to(d / exe)
        cases = dict(BASES)
        if prime == 251:
            cases.update(MIDDLE)
        table(at, prime, cases)
        opts = dict(
            SU_RUNS=at / "frames",
            SIGN_ONLY=1,
            THRESH=520,
            FRAME_MIB=96,
            STREAM=11500,
            KEEP=321,
            CHUNK=1984,
            SLAB=280,
            DETAIL=1,
        )
        if prime == 239:
            opts["ALLROWS"] = 1
        for tag, expected in BASES.items():
            split(at, tag, expected, opts)
        for tag in ("BBBBB", "BBBBBAAA", "BBBBBBBB"):
            cycle(at, tag, opts)
        pairing(at, prime, opts)
        quadratic(at, "BBBBBAAA", "BBBBBBAAA", opts)
        quadratic(at, "BBBBBBBB", "BBBBBBBBB", opts)
        if prime == 251:
            for tag, expected in MIDDLE.items():
                key = at / (tag + ".keys")
                run(
                    at,
                    [*PY, HERE / "dimensions.py", "table", tag, "1", "0", "11", key],
                    tag + ".layout",
                )
                split(at, tag, expected, dict(opts, SIZES=key))
            cartan(at, [(tag, 9, n) for tag, n in DIAGONAL.items()])
            diag = (at / "cart" / "ranks").read_text().splitlines()
            for tag, n in DIAGONAL.items():
                row = next(line for line in diag if line.startswith(tag + " "))
                assert re.search(rf" 9:{n}/[0-9]+(?: |$)", row)
            print("Cartan table", sha(at / "cart" / "table"))
            primitive()
    print("rectangular tests passed")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path)
    arg = p.parse_args()
    if arg.work:
        arg.work.mkdir()
        check(arg.work.resolve())
    else:
        with TemporaryDirectory() as folder:
            check(Path(folder).resolve())
