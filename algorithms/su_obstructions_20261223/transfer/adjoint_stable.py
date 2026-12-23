"""Stable presentations for the positive adjoint and its first target."""

import argparse
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from cubic import BASE, PY, PREVIOUS, present, run, sha, shape, tools

if not __debug__:
    raise RuntimeError("enable assertions")


def check(d, control):
    names = ["IHG", "HGFB"]
    prior = {tuple(a["t"]): a for a in json.load(gzip.open(PREVIOUS))}
    tools(d, excess=11)
    run(d, [*PY, BASE / "cartan.py", "table", *names])
    run(d, ["./evaluate", "table"], "log")
    todo, cart = present.plan(
        d, prior, [(shape(t), 14) for t in names], (1319, 34138, 575)
    )
    run(d, ["./operators", "table", "lower13", "maps13"], "count")
    assert int((d / "count").read_text().split()[0]) == 11225
    print("Cartan operations", 11225, sha(d / "maps13"))
    data, pairs, D = present.reduce_all(d, prior, todo, cart, control)
    assert len(pairs) == 11225
    for key, expected in {
        ("FFFB", 12): (193, 164, 29, 24),
        ("GFFB", 12): (435, 343, 92, 85),
        ("HFFB", 14): (1857, 1787, 70, 70),
        ("HGFB", 14): (2175, 1987, 188, 183),
        ("IGG", 14): (19, 18, 1, 0),
        ("IHG", 14): (12, 11, 1, 0),
    }.items():
        assert data[key] == expected, (key, data[key])
        print(*key, *expected)
    r = present.r
    singlet = (shape("FFFB"), 12)
    triplet = (shape("GFFB"), 12)
    sextet = (shape("HFFB"), 14)
    adjoint = (shape("HGFB"), 14)
    M, k = r.flint(D[singlet]).nullspace()
    assert k == 5
    X = np.asarray(M.tolist(), np.int64)[:, :k]
    assert r.flint(X).rank() == 5 and not (D[singlet] @ X % 251).any()
    A = r.A[singlet, sextet] @ X % 251
    B = r.A[singlet, triplet] @ X % 251
    C = r.A[triplet, adjoint] @ B % 251
    assert not A.any()
    assert [r.flint(m).rank() for m in (B, C)] == [5, 4]
    assert not (D[adjoint] @ C % 251).any()
    print("Presented ranks on the five kernel columns", 0, 5, 4)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path)
    p.add_argument("--compare", action="store_true")
    a = p.parse_args()
    if a.work:
        a.work.mkdir()
        check(a.work.resolve(), a.compare)
    else:
        with TemporaryDirectory() as tmp:
            check(Path(tmp).resolve(), a.compare)
