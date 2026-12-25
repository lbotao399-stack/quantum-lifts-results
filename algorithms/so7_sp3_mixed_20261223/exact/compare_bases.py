"""Compare complete split solutions in two fields with the sparse rational construction."""

from math import factorial
from pathlib import Path
import sys, os, shutil

import basis
from build import MIX, run, compile

sys.path.insert(0, str(MIX))
import tensor as t


def reduce(A, p):
    return t.Mat(
        A.nrows(),
        A.ncols(),
        [int(x.p) % p * pow(int(x.q), -1, p) % p for x in A.entries()],
        p,
    )


def project(A, tag):
    rows = []

    def degree(s):
        return sum(ord(c) - 64 for c in s)

    lines = Path(tag + ".in").read_text().splitlines()
    for i, l in enumerate(lines):
        w = l.split("/")[-1].split()
        if l.startswith("BB ") and all(
            degree(v) - degree(u) == 4 for u, v in zip(w, w[1:])
        ):
            rows.append(i)
    assert len(lines) == A.nrows()
    return t.cols(A.transpose(), rows).transpose()


def scale(source, target):
    assert source.ncols() == target.ncols() == 1
    i = next(i for i in range(source.nrows()) if source[i, 0])
    s = target[i, 0] / source[i, 0]
    assert s and source * s == target
    return int(s)


def compare(work, tag, p):
    b, c = [t.load(work, g, tag, p) for g in "BC"]
    assert b["labels"] == c["labels"] == Path(tag + ".in").read_bytes()
    assert (work / ("B" + tag + str(p)) / "low-labels").read_bytes() == Path(
        "DCCB.in"
    ).read_bytes()
    B, C = t.tail(b["A"]), t.tail(c["A"])
    Q, R = t.tail(b["Q"]), t.tail(c["Q"])
    K = t.span(B * t.ker(Q))
    assert K == t.span(C * t.ker(R))
    s, *_ = t.solve(Q, t.one(b["Q"]) - b["L"])
    h, *_ = t.solve(R, -c["L"])
    y = t.one(b["X"]) - t.one(b["A"]) + B * s
    z = C * h * b["angle"]
    V = t.tail(b["X"])
    k, v, r, x = [reduce(basis.load(tag + "." + a), p) for a in ["k", "v", "r", "x"]]
    assert t.span(k) == t.span(project(K, tag))
    assert t.span(v) == t.span(project(V, tag))
    assert t.span(r) == t.span(project(t.cat(B, C), tag))
    assert x == project(t.one(b["X"]), tag)
    G = reduce(basis.mapto("DCCB"), p)
    H = reduce(basis.mapto(tag) * basis.load("r6/" + tag + ".cup"), p)
    J = t.stack(G, H)
    T = t.stack(project(b["low"], "DCCB"), project(b["X"], tag) * 264)
    assert J.rank() == t.cat(J, T).rank() == 38
    target = reduce(basis.load(work / ("q" + str(p)) / "projection"), p)
    source = reduce(basis.load("../q0/projection") * basis.load("../C/source"), p)
    assert target.rank() == 31
    incoming = target * c["incoming"]
    m = scale(t.residue(incoming, source), t.residue(incoming, target * c["source"]))
    key = reduce(basis.load(tag + ".quot"), p)
    chart = t.cols(reduce(basis.load(tag + ".chart"), p), range(55, 63))
    A = t.residue(k, chart * t.cols(key, [0, 1]))
    Y = t.residue(k, project(t.cat(y, z), tag) * (2**12 * factorial(12) % p))
    assert t.one(A) == t.one(Y) and t.one(A, 1) * m == t.one(Y, 1)
    print(p, tag, "symplectic source scale", m, "all projected rows agree", A.nrows())
    return m


def review(work):
    from replay import build, marked

    build(work)
    t.check(work)
    for d in [work, work.parent]:
        shutil.copyfile(MIX / "frame.cpp", d / "frame.cpp")
    marked.compile_in(work, ["frame"])
    os.chdir(work.parent)
    compile("frame")
    os.chdir("plane")
    for p in [0, 251, 239]:
        root = work if p else work.parent
        target = root / ("q" + str(p))
        target.mkdir()
        run(root / "frame", work / "C", p, cwd=target)
    for p in [251, 239]:
        assert compare(work, "FCCB", p) == compare(work, "EDCB", p)
