"""Test multiplication of the EEEB Cartan kernel by both scalar generators."""

import argparse
import gzip
from hashlib import sha256
import json
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from cubic import BASE, PY, PREVIOUS, present, run, sha, shape, tools
from primaries.verify import code

if not __debug__:
    raise RuntimeError("enable assertions")

WORK = {
    2: (
        ("GEEB", "FEEBA", "EEEBB"),
        (871, 21593, 734),
        7596,
        "4464e27a78661f3d52713fb8cb83ce8862669d1c03a4a94768156ad20dc60ebf",
        "596930fdc358a9ef7ed04cb24aba6d529af318d4e04a55452e258563ebaae84b",
        "6a62a160434787f16cb53869a68c92a2edbbbd1b8c81c771d7e6f32e19938006",
    ),
    3: (
        ("HEEB", "FEEBB", "GEEBA"),
        (1176, 44400, 1237),
        11619,
        "ae835085e59a33e8521c001c00771fc2f9eebe30199d8157e01527bda0d37293",
        "c9e180bb1bf6c7a2759efea4ded6a777f8b78957e7967c068de60e1a9931cae9",
        "85b69d3c875e9675f914aa4a332f971686c7d61edc85214fff18bb01025b1b1a",
    ),
}


OUTPUT = {
    "GEEB": (1116, 1087, 29, 29),
    "FEEBA": (2634, 2567, 67, 67),
    "EEEBB": (1067, 1046, 21, 21),
    "HEEB": (1783, 1744, 39, 39),
    "FEEBB": (3149, 3103, 46, 46),
    "GEEBA": (5106, 5003, 103, 103),
}


def horizontal(n):
    t = shape("EEEB")
    answer = set()
    for delta in product(range(n + 1), repeat=5):
        if sum(delta) != n:
            continue
        u = tuple(a + b for a, b in zip((*t, 0), delta))
        if any(x < y for x, y in zip(t, u[1:])) or u[3] > 2:
            continue
        answer.add(code(tuple(a for a in u if a)))
    assert answer == set(WORK[n][0])
    print("horizontal", n, sorted(answer))


def audit(data, n):
    rows = "".join(
        " ".join(map(str, (*key, *result))) + "\n" for key, result in data.items()
    )
    digest = sha256(rows.encode("ascii")).hexdigest()
    assert (len(data), digest) == {
        2: (39, "a8b36d1bd21820051d2d403bae7cc7801f855bba37a744fef3ba7f7e6d20b57b"),
        3: (82, "284146b20d2397b03392dcf03812b796f6f09333a380ea6623ed414fb8c302c1"),
    }[n]
    print("reduction records", len(data), digest)


def reduce(d, n, control, native=False):
    names, expected, count, table, labels, maps = WORK[n]
    horizontal(n)
    prior = {tuple(a["t"]): a for a in json.load(gzip.open(PREVIOUS))}
    assert sha(d / "table") == table
    goals = [(shape(s), 11 + n) for s in names]
    todo, cart = present.plan(d, prior, goals, expected)
    assert max(len(t) for t, y in todo) == 5
    assert sha(d / "lower13") == labels
    if not (d / "maps13").exists():
        run(d, ["./operators", "table", "lower13", "maps13"], "count")
    assert int((d / "count").read_text().split()[0]) == count
    assert sha(d / "maps13") == maps
    print("Cartan operations", count, maps)
    if native:
        from compressed import reduce_all
    else:
        reduce_all = present.reduce_all
    data, pairs, D = reduce_all(d, prior, todo, cart, control)
    audit(data, n)
    assert len(pairs) == count and data["EEEB", 11] == (138, 127, 11, 9)
    src = (shape("EEEB"), 11)
    r = present.r
    M, k = r.flint(D[src]).nullspace()
    V = np.array(M.tolist(), np.int64)[:, :k]
    assert V.shape == (11, 2) and r.flint(V).rank() == 2
    assert not (D[src] @ V % 251).any()
    print("EEEB", 11, *data["EEEB", 11])
    for tag, dst in zip(names, goals):
        size, relations, h, q = data[tag, 11 + n]
        assert (size, relations, h, q) == OUTPUT[tag]
        assert size - relations == h == q == cart[dst]
        assert r.flint(D[dst]).rank() == q
        assert not (r.A[src, dst] @ V % 251).any()
        print(tag, 11 + n, size, relations, h, q, "kernel image rank", 0, flush=True)


def check(d, n, control, native):
    tools(d, excess=11)
    run(d, [*PY, BASE / "cartan.py", "table", *WORK[n][0]])
    run(d, ["./evaluate", "table"], "log")
    reduce(d, n, control, native)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("degree", type=int, choices=(2, 3))
    p.add_argument("--work", type=Path)
    p.add_argument("--compare", action="store_true")
    p.add_argument("--native", action="store_true")
    a = p.parse_args()
    if a.work:
        a.work.mkdir()
        check(a.work.resolve(), a.degree, a.compare, a.native)
    else:
        with TemporaryDirectory() as w:
            check(Path(w).resolve(), a.degree, a.compare, a.native)
