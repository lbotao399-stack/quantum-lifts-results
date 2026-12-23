"""Test both signs and all lengths on the 28 registered dotted targets."""

import argparse
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from rectangles import HERE, PREVIOUS, PY, build, code, level, run, sha, shape, table
from verify import BASE, CXX, LIB, WINDOW

if not __debug__:
    raise RuntimeError("enable assertions")


def selected():
    docs = (HERE.parent / "DOTTED_TARGETS.md").read_text()
    rows = re.findall(r"^\| (\d+) \| ([A-Z]+) \| ([A-Z]+) \| ([A-Z]+) \|$", docs, re.M)
    assert len(rows) == 28
    result = []
    for j, x, n, s in rows:
        t = shape(x)
        assert len(t) >= 3 and t[2] >= 4 and level(t) == int(j)
        for r, target in enumerate((n, s), 1):
            shifted = tuple(v - r for v in t[:3]) + (2,) * r + t[3:]
            assert code(shifted) == target and level(shifted) == int(j)
        result.append(s)
    assert len(set(result)) == 28
    return sorted(result)


def profiles(d, tags):
    work = d / "full"
    work.mkdir()
    table(work, 251, tags)
    assert (
        sha(work / "table")
        == "0091e66709a08bb7172b1f92cc24fa1bc6405bc0776b1510b3a5853f332f1ce4"
    )
    build(work, ("kernel",))
    result = {}
    for s in tags:
        for bit in (0, 1):
            name = f"{s}.{bit}"
            key = work / (name + ".keys")
            run(
                work,
                [
                    *PY,
                    HERE / "dimensions.py",
                    "table",
                    s,
                    str(bit),
                    "0",
                    str(sum(shape(s))),
                    key,
                ],
                name + ".layout",
            )
            run(
                work,
                ["./kernel", "table", s],
                name + ".split",
                SIGN_ONLY=bit,
                SU_RUNS=work / "frames",
                SIZES=key,
                THRESH=520,
                FRAME_MIB=93,
                STREAM=11500,
                CHUNK=1984,
                KEEP=321,
                SLAB=280,
                ALLROWS=1,
            )
            result[s, bit] = parse(work, s, bit)
            print("profile", s, bit, sum(h for rank, h in result[s, bit]), flush=True)
    return result


def parse(work, s, bit):
    lines = (work / f"{s}.{bit}.split").read_text().splitlines()
    parts = lines[-1].split(" elapsed ")[0].split()
    assert parts[:3] == ["row", s, str(bit)]
    v = list(map(int, parts[3:]))
    assert len(v) == 2 * (1 + sum(shape(s))) and min(v) >= 0 and not v[-2]
    return list(zip(v[::2], v[1::2], strict=True))


def cartan_images(d, tags, seed):
    w = d / ("enlarged" if seed else "ordinary")
    w.mkdir()
    run(w, [*PY, BASE / "cartan.py", "table", *tags], "plan")
    assert (
        sha(w / "table")
        == "f7e18aa2dbde00ad98ae990854c6e2e4b8bd79223c576b85e3eab4cea47e9c0c"
    )
    source = BASE / "cartan.cpp"
    if seed:
        # At Y=7 there is exactly one diagonal cochain on this shape.
        # Its nonzero lift is checked in rectangles.py.
        raw = source.read_text()
        key = "        h = g.data.all;"
        assert raw.count(key) == 1
        source = w / "enlarged.cpp"
        source.write_text(
            raw.replace(
                key,
                """        if (t == Shape(5, 2) && y == 7) {
          assert(g.data.all == 0 && n == 1);
          g.data.X = scatter(eye(n), s);
          g.data.stable = g.data.generated = g.data.all = n;
        }
        h = g.data.all;""",
            )
        )
    run(
        w,
        [
            CXX,
            "-O3",
            "-std=c++17",
            "-I",
            BASE,
            WINDOW / "solve.cpp",
            *[
                BASE / (s + ".cpp")
                for s in "differential slots prefix tail products generated rank".split()
            ],
            source,
            *LIB,
            "-o",
            "diagonal",
        ],
    )
    run(w, ["./diagonal", "table"], "ranks")
    return read_diagonal(w)


def read_diagonal(w):
    out = {}
    for line in (w / "ranks").read_text().splitlines():
        if not line or not line[0].isupper():
            continue
        s, *entries = line.split()
        out[s] = {
            int(k): int(n) for k, n, _ in (re.split("[:/]", item) for item in entries)
        }
    return out


def vertical(start, end):
    s, t = shape(start), shape(end)
    assert len(t) >= len(s)
    assert all(
        i - j in (0, 1) for i, j in zip(t, (*s, *(0,) * (len(t) - len(s))), strict=True)
    )


def audit(raw, old, new):
    prior = {code(x["t"]): x for x in json.load(gzip.open(PREVIOUS))}
    assert prior["BBBBBBB"]["opposite"][9] == 1
    assert prior["BBBBBBA"]["opposite"][9] == 0
    assert new["BBBBBBBB"].get(9, 0) == 0
    plus = {"BBBBBBBA", "BBBBBBBAA", "BBBBBBBAAA", "CBBBBBB", "CBBBBBBA", "CCBBBBB"}
    minus = {"BBBBBBBB", "BBBBBBBBA", "BBBBBBBBAA"}
    for s in plus:
        vertical("BBBBBBB", s)
    for s in minus:
        vertical("BBBBBBBB", s)
    expected = {(s, 0, 9): 1 for s in plus}
    expected.update({(s, 1, 9): 1 for s in minus})
    expected["BBBBBBBBB", 1, 11] = 1
    difference = {}
    total = Counter()
    rows = [
        "target sign letters dimension incoming outgoing cohomology ordinary enlarged"
    ]
    for s, bit in sorted(raw):
        i = 0
        for y, (j, h) in enumerate(raw[s, bit]):
            a = old[s].get(y, 0) if bit == y % 2 else 0
            b = new[s].get(y, 0) if bit == y % 2 else 0
            assert 0 <= a <= b <= h, (s, bit, y, a, b, h)
            if b < h:
                difference[s, bit, y] = h - b
            total.update(dict(cohomology=h, ordinary=a, enlarged=b))
            rows.append(
                f"{s} {'-' if bit else '+'} {y} {i + j + h} {i} {j} {h} {a} {b}"
            )
            i = j
    assert difference == expected, difference
    assert total == dict(cohomology=6894, ordinary=6844, enlarged=6884)
    print("blocks", len(raw), "profiles by length", len(rows) - 1)
    print(
        "cohomology",
        total["cohomology"],
        "ordinary",
        total["ordinary"],
        "enlarged",
        total["enlarged"],
    )
    print(
        "additional",
        len(plus),
        len(minus),
        "remaining",
        len(difference) - len(plus) - len(minus),
    )
    return "\n".join(rows) + "\n"


def check(d):
    tags = selected()
    old = cartan_images(d, tags, False)
    new = cartan_images(d, tags, True)
    report = audit(profiles(d, tags), old, new)
    assert report == (HERE / "dotted.txt").read_text()
    print("dotted.txt", sha256(report.encode("ascii")).hexdigest())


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
