"""Rebuild the one-hook calculation. Check the joint minors without the C++ solver."""

import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
SO = HERE.parent / "so11_window_20261220"
BASE = HERE.parent / "frontier_20261220"
CXX = os.environ.get("CXX", "c++")
BLAS = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
ENV = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
for k in (
    "PYTHONPATH",
    "PYTHONOPTIMIZE",
    "NOSECTION",
    "SHORT",
    "DETAIL",
    "EXCESS",
    "FULL",
):
    ENV.pop(k, None)


def columns(a, p):
    basis = {}
    result = []
    for j in reversed(range(len(a[0]))):
        v = [r[j] % p for r in a]
        for i, lead in basis.items():
            v = [(x - v[i] * y) % p for x, y in zip(v, lead, strict=True)]
        if any(v):
            i = next(k for k, x in enumerate(v) if x)
            basis[i] = [x * pow(v[i], -1, p) % p for x in v]
            result.append(j)
    return result


def det(a, cols):
    # Cofactor expansion by subsets in Z. No modular division in the certificate.
    d = {0: 1}
    for row in a:
        e = {}
        for mask, v in d.items():
            for i, j in enumerate(cols):
                if mask & (1 << i):
                    continue
                sign = (-1) ** (mask >> i).bit_count()
                index = mask | (1 << i)
                e[index] = e.get(index, 0) + sign * v * row[j]
        d = e
    return d[(1 << len(a)) - 1]


def read(group):
    folder = "so11_window_20261220" if group == "so11" else "so9_window_20261221"
    with gzip.open(HERE.parent / folder / "data" / (group + ".json.gz")) as f:
        return {"".join(chr(64 + i) for i in t["t"]): t for t in json.load(f)}


def level(t):
    return 2 * sum(t) + sum(t[3:])


def vertical(s, t):
    return len(s) <= len(t) and all(
        x - y in (0, 1) for x, y in zip(t, s + [0] * len(t))
    )


def check_rows():
    so, nine = read("so11"), read("so9")
    data = HERE.parent / "so9_sp4_33_20261221" / "data"
    with (data / "comparison.csv").open() as f:
        diff = {
            (x["shape"], int(x["Y"])): int(x["SO9_outside"])
            for x in csv.DictReader(f)
            if int(x["SO9_outside"])
        }
    assert diff == {
        (s, 12): 1 + int(s == "DCCBB")
        for s in ("FCCB", "GCCB", "FCCBA", "FDCB", "GCCAA", "CCCBBA", "DCCBB")
    }
    for g in [so, nine]:
        assert not any(any(x["H"][1::2]) for x in g.values() if level(x["t"]) <= 33)
    roots = ("GCC", "EEC", "ECCB")
    counts = [0] * 3
    for s, x in so.items():
        t = x["t"]
        if level(t) > 33:
            continue
        for y, n in enumerate(x["H"]):
            extra = n - x["stable_image"][y]
            if y == 12:
                parents = [
                    i for i, name in enumerate(roots) if vertical(so[name]["t"], t)
                ]
                assert len(parents) == extra
                for i in parents:
                    counts[i] += 1
            elif y != 14:
                assert not extra
    print(
        "SO11 vertical strips",
        list(zip(roots, counts)),
        "SO9 outside",
        sorted(diff.items()),
    )
    for s in ("FBBB", "DDBB", "DBBBB", "BBBBBB", "CBBBBB", "BBBBBBA"):
        x = so[s]
        assert x["H"][12] == x["stable"][12] == x["stable_image"][12] > 0
    for s in ("CCCBB", "DCCBB", "CCCBBA"):
        assert so[s]["H"][12] == so[s]["stable_image"][12]
    for s in ("EEE", "FEE", "EEEA"):
        x = so[s]
        assert x["H"][14] - x["stable_image"][14] == (1 if s == "EEE" else 2)
    for target in diff:
        t = so[target[0]]["t"]
        if t[3:5] == [2, 2]:
            assert [i + 2 for i in t[:3]] + t[5:] == so[
                {"DCCBB": "FEE", "CCCBBA": "EEEA"}[target[0]]
            ]["t"]
    for s in ("EDDB", "DDDBA"):
        t = so[s]["t"]
        raw = [
            v
            for v, z in so.items()
            if sum(z["t"]) == 12
            and len(z["t"]) <= len(t)
            and all(x <= y for x, y in zip(z["t"], t))
            and z["relations"][12]
        ]
        assert raw == ["DDD"] and so["DDD"]["ideal_H"][12] == 1
    return so


def check_hook(tmp, so):
    def run(*a, **kw):
        return subprocess.run(a, check=True, cwd=tmp, env=ENV, text=True, **kw)

    flags = ["-O3", "-std=c++20", "-I", SO, "-I", BASE]
    run(CXX, *flags, "-c", BASE / "field.cpp", "-o", "field.o")
    for name, home in [("base", SO), ("hook", HERE)]:
        run(CXX, *flags, home / (name + ".cpp"), "field.o", "-lz", *BLAS, "-o", name)
    for prime in (251, 239):
        p = str(prime)
        for prog, output in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
            with (tmp / (output + p)).open("w") as out:
                run(sys.executable, "-B", SO / (prog + ".py"), p, stdout=out)
        run(
            tmp / "base",
            "rules" + p,
            "b" + p,
            "DDD",
            "EDDB",
            "DDDBA",
            stdout=subprocess.DEVNULL,
        )
        raw = run(tmp / "hook", "rules" + p, "b" + p, stdout=subprocess.PIPE).stdout
        print(p, "matrix", hashlib.sha256(raw.encode()).hexdigest())
        lines = iter(raw.splitlines())
        for name in ("EDDB", "DDDBA"):
            s, n, r = next(lines).split()
            n, r = int(n), int(r)
            assert s == name and r == so[s]["ideal_H"][14]
            a = [list(map(int, next(lines).split())) for _ in range(r + 3)]
            assert all(len(row) == n for row in a)
            for part in [a[:r], a]:
                pick = columns(part, prime)
                assert len(pick) == len(part)
                v = det(part, pick) % prime
                assert v
                print(p, s, n, "rank", len(pick), "columns", *pick, "det", v)
        assert not list(lines)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    rows = check_rows()
    with tempfile.TemporaryDirectory() as work:
        check_hook(Path(work), rows)
