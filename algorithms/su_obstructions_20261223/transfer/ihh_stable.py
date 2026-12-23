"""Count stable products at IHH and separate the possible first images in a presentation."""

import argparse
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from cubic import BASE, PY, PREVIOUS, present, run, sha, shape, tools

if not __debug__:
    raise RuntimeError("enable assertions")


def kernels(D, H, A):
    def key(t, y=14):
        return shape(t), y

    def rank(v):
        return present.r.flint(v % 251).rank()

    def invisible(k):
        X, n = present.r.flint(D[k]).nullspace()
        assert H[k] == D[k].shape[1]
        W = np.array(X.tolist(), np.int64)[:, :n]
        assert rank(W) == n and not (D[k] @ W % 251).any()
        return W

    a, b, c = [key(t, 12) for t in ("FFFB", "GFFB", "GGFB")]
    d, e = key("HGFB"), key("HGGB")
    X = invisible(a)
    Y = A[a, b] @ X % 251
    U = A[b, c] @ Y % 251
    V = A[b, d] @ Y % 251
    M = A[c, e] @ U % 251
    N = A[d, e] @ V % 251
    assert [rank(q) for q in (X, Y, U, V, M, N)] == [5, 5, 5, 4, 5, 4]
    assert not (D[e] @ M % 251).any() and not (D[e] @ N % 251).any()
    assert rank(np.column_stack((M, N))) == 9
    parents = [key(t) for t in ("HGFB", "GGGB", "HGGA")]
    maps = [A[u, e] @ invisible(u) % 251 for u in parents]
    assert [rank(q) for q in maps] == [5, 4, 2]
    L = np.column_stack(maps)
    counts = [rank(L), rank(np.column_stack((L, N))), rank(np.column_stack((L, M)))]
    assert counts == [11, 11, 14]
    print(
        "presentation only, first routes",
        5,
        4,
        9,
        "including all translated kernels",
        *counts,
    )


def check(d, control):
    names = ["HGGB", "IHH", "HGFB", "IHG"]
    prior = {tuple(a["t"]): a for a in json.load(gzip.open(PREVIOUS))}
    tools(d, excess=11)
    run(d, [*PY, BASE / "cartan.py", "table", *names])
    run(d, ["./evaluate", "table"], "log")
    todo, cart = present.plan(
        d, prior, [(shape(s), 14) for s in names], (1393, 34750, 575)
    )
    assert (
        sha(d / "lower13")
        == "2f6a851b225e9bf85f2e213fdd2c2239adbb0b2c3d5c2d46ab4a7a163fb83765"
    )
    run(d, ["./operators", "table", "lower13", "maps13"], "count")
    assert int((d / "count").read_text().split()[0]) == 11352
    assert (
        sha(d / "maps13")
        == "b3a2f6cb90fc2a187cf4cb74b3343ab6d769f24ef23147af341f199e6b528fd8"
    )
    print("Cartan operations", 11352, sha(d / "maps13"))
    data, pairs, D = present.reduce_all(d, prior, todo, cart, control)
    assert len(pairs) == 11352
    for k, v in {
        ("IGG", 14): (19, 18, 1, 0),
        ("IHG", 14): (12, 11, 1, 0),
        ("IHH", 14): (1, 0, 1, 0),
        ("FFFB", 12): (193, 164, 29, 24),
        ("GGFB", 12): (327, 251, 76, 69),
        ("GGGB", 14): (332, 322, 10, 6),
        ("HGGA", 14): (166, 162, 4, 2),
        ("HGFB", 14): (2175, 1987, 188, 183),
        ("HGGB", 14): (664, 593, 71, 55),
    }.items():
        assert data[k] == v, (k, data[k], v)
        print(*k, *v)
    kernels(D, present.r.H, present.r.A)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path)
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    if args.work:
        args.work.mkdir()
        check(args.work.resolve(), args.compare)
    else:
        with TemporaryDirectory() as tmp:
            check(Path(tmp).resolve(), args.compare)
