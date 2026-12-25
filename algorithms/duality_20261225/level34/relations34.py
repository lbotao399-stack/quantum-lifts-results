"""Generate common relations and impose the independent rank-three constraints."""

import os
import struct
import sys
from tempfile import TemporaryDirectory
from pathlib import Path
from hashlib import sha256
from contextlib import redirect_stdout
from io import StringIO
from flint import nmod_mat

from data34 import (
    ALG,
    HERE,
    MARKED,
    ODD,
    PREVIOUS,
    OPEN,
    C,
    PLANE,
    Counter,
    diagram,
    level,
    name,
    read,
    rows,
)

sys.path.insert(0, str(ODD))
import common as previous

stage = previous.replay
BASE = ALG / "sp3_window_20261221/level30/data"
THREE = read(BASE / "sp3.json.gz")
KERNEL3 = {
    (diagram(v["input"]), int(v["Y"])): int(v["constant_kernel"])
    for v in rows(BASE / "orders.csv")
}
PRIOR = {
    (diagram(v["shape"]), int(v["Y"])): v for v in rows(PREVIOUS / "comparison.csv")
}
SHIFTS = {
    (diagram(v["input"]), int(v["Y"])) for v in rows(PREVIOUS / "marked-shifts.csv")
}
PLANE3 = Counter(
    {
        (diagram(v), int(y)): int(r)
        for v, y, _, r in map(str.split, (BASE / "cartan.txt").read_text().splitlines())
    }
)
# One sufficient horizontal strip for each nonzero lower bound.
LOWER = {
    "HCCB": ("FCCB", 1),
    "GDCB": ("EDCB", 1),
    "FECB": ("EDCB", 1),
    "GFD": ("GEC", 1),
    "GGC": ("GEC", 1),
    "HED": ("HDC", 2),
    "HFC": ("HDC", 3),
    "IDD": ("HDC", 2),
    "IEC": ("HDC", 3),
    "JDC": ("HDC", 3),
    "KCC": ("ICC", 1),
}
EXTRA = {a: n for a, (_, n) in LOWER.items()}
EXTRA.update({"FECB": 2, "FFE": 2, "GEE": 2})
P = None


def matrix(f):
    s = Path(f).read_bytes()
    a, b = struct.unpack("ii", s[:8])
    return nmod_mat(a, b, list(memoryview(s)[8:].cast("b")), P)


def columns(M, l):
    return nmod_mat(
        M.nrows(), len(l), [M[i, j] for i in range(M.nrows()) for j in l], P
    )


def cat(n, X):
    return nmod_mat(
        n,
        sum(u.ncols() for u in X),
        [x[i, j] for i in range(n) for x in X for j in range(x.ncols())],
        P,
    )


def kernel(M):
    U, n = M.nullspace()
    return columns(U, range(n))


def basis(M):
    A, n = M.transpose().rref()
    return columns(A.transpose(), range(n))


def build(r, goals=None, currents=None):
    done = {}
    diag = {}
    for row in Path("l7").read_text().splitlines():
        a, b, _, _, s, *_ = row.split()
        t = diagram(a)
        y = int(b)
        k = int(s)
        key = (t, y)
        tag = a + "-" + b
        if goals is not None and level(t) == 34 and tag not in goals:
            continue
        if not k or (r == 3 and (level(t) > 30 or y > 12)):
            continue
        S = THREE if r == 3 else C
        assert S[t]["stable"][y] == k, (r, a, y, k)
        picks = list(map(int, Path("pick", tag).read_text().split()))
        assert len(picks) == k
        D = matrix("r" + str(r) + "/" + tag)
        assert (PLANE3 if r == 3 else PLANE)[key] == D.nrows(), (r, a, y, k, D.nrows())
        M = columns(D, picks)
        if D.nrows() == k:
            assert M.rank() == k
            diag[key] = done[key] = nmod_mat(k, 0, P)
            continue
        diag[key] = K = kernel(M)
        assert K.ncols() == k - D.nrows()
        if r == 3:
            q = KERNEL3.get(key, K.ncols())
            if key not in KERNEL3:
                done[key] = K
                continue
        else:
            q = K.ncols()
            if key in PRIOR:
                record = PRIOR[key]
                q = k - max(int(record["SO9_leading"]), int(record["Sp4_leading"]))
            if level(t) < 34 and key not in SHIFTS and q == K.ncols():
                done[key] = K
                continue
        A = matrix("r7/" + tag)
        off = 0
        parts = []
        act = None
        for line in Path("source", tag).read_text().splitlines():
            c, i, h = line.split()
            R = done[diagram(c), int(i)]
            if h in ("3", "-1") and act is None:
                act = cat(k, parts).rank()
            if (
                currents is not None
                and h in ("3", "-1")
                and c not in currents.get(tag, ())
            ):
                off += R.nrows()
                continue
            if R.ncols():
                I = range(off, off + R.nrows())
                parts.append(columns(A, I) * R)
                assert not columns(D, I) * R
            off += R.nrows()
        assert off + (len(t) == 1 and t[0] == y) == A.ncols()
        Z = basis(cat(k, parts))
        L = columns(A, picks).solve(Z) if Z.ncols() else nmod_mat(k, 0, P)
        assert not M * L
        print(
            "rank",
            r,
            tag,
            k,
            K.ncols(),
            act if act is not None else "-",
            L.ncols(),
            K.ncols() - L.ncols(),
        )
        assert L.ncols() <= q and (r == 4 or L.ncols() == q), (r, tag, q, L.ncols())
        if goals is not None and tag in goals:
            assert L.ncols() == goals[tag], (tag, L.ncols())
        elif r == 4 and level(t) == 34:
            assert K.ncols() - L.ncols() == (EXTRA.get(a, 0) if y == 14 else 0)
        done[key] = L
    return done, diag


def mixed_changes(A, X, B, Y):
    # Coordinates of the quadratic multiplication in the free recipe basis.
    tag = "FECB-14"
    t = diagram("FECB")
    d = matrix("r7/" + tag)
    m = columns(d, list(map(int, Path("pick", tag).read_text().split())))
    pos = 0
    for line in Path("source", tag).read_text().splitlines():
        c, y, h = line.split()
        k = len(Path("pick", c + "-" + y).read_text().split())
        if (c, y, h) == ("FCCB", "12", "2"):
            break
        pos += k
    else:
        raise ValueError("missing quadratic")
    W = m.solve(columns(d, range(pos, pos + k)))
    U = B[t, 14]
    K = Y[t, 14]

    def project(T):
        return kernel(T.transpose()).transpose()

    v = W.rank(), (project(U) * W).rank(), (project(K) * W).rank()
    assert v == (77, 65, 65)
    assert not project(U) * W * Y[diagram("FCCB"), 12]
    print("quadratic FCCB FECB", *v)
    for label, y in (("FCCB", 12), ("FECB", 14)):
        E = Y[diagram(label), y]
        R = B[diagram(label), y]
        full = []
        for f in sorted(Path("del").glob(f"{label}-{y}-*")):
            end = f.name.split("-")[-1]
            key = diagram(end), y - 2
            D = matrix(f)
            Z = project(A[key]) * D
            assert not project(X[key]) * D * E
            assert not Z * R
            cols = [(Z * E).rank()]
            if label == "FECB":
                cols.extend([(Z * W).rank(), (project(X[key]) * D * W).rank()])
            print("change", label, end, *cols)
            full.append(Z.transpose())
        assert len(full) == (5 if label == "FCCB" else 8)
        T = cat(E.nrows(), full).transpose()
        print("stack", label, (T * E).rank(), T.rank())


def projections():
    A, X = build(3)
    B, Y = build(4)
    mixed_changes(A, X, B, Y)
    for a, n in EXTRA.items():
        t = diagram(a)
        assert Y[t, 14].ncols() - B[t, 14].ncols() == n
    for a, (b, n) in LOWER.items():
        t = diagram(a)
        s = diagram(b)
        K = Y[t, 14]
        L = B[t, 14]
        J = A[s, 12]
        R = X[s, 12]
        M = matrix("del/" + a + "-14-" + b)
        assert not kernel(R.transpose()).transpose() * M * K
        F = kernel(J.transpose()).transpose() * M
        # Rank on the entire diagonal kernel, modulo the previous
        # characteristic-zero kernel lifted from its own unit minor.
        assert not F * L
        z = (F * K).rank()
        assert z == n
        print("deletion", a, b, K.ncols(), L.ncols(), J.ncols(), z)


def programs(w):
    with redirect_stdout(StringIO()):
        previous.sources(w)
    tags = sorted(name(t) for t in OPEN) + ["FECB", "GDCB", "HCCB", "HDAA"]
    replace = previous.replace
    f = w / "assembly.py"
    v = replace(f.read_text(), '["FECB","GFD"]', repr(tags))
    f.write_text(replace(v, "in (4, 7)", "in (3, 4, 7)"))
    f = w / "planes.cpp"
    v = replace(
        f.read_text(),
        "  if (y == 14 && d == 16) {",
        """
  if(y==12 && d==14) {
    for(auto &[key,v]:history){
      auto &[s,k]=key;
      if(k!=10 || degree(s)!=11 || !horizontal(s,t))continue;
      auto Z=zeros(space,v.n);Paths q(s,0);vary(q,p,v.x,Z);
      sources.push_back({key,3});M=hcat(M,gather(Z));
    }
  }
  if (y == 14 && d == 16) {""",
    )
    f.write_text(replace(v, "n - y <= (y<=12?4:3)", "n - y <= 3"))
    flags = [stage.CXX, "-std=c++20", "-O3", "-I", stage.FRONT, "-I", MARKED / "planes"]
    previous.call(w, *flags, "planes.cpp", *stage.SOURCES, *stage.LIB, "-o", "planes")
    previous.call(
        w,
        *flags,
        HERE / "deletion.cpp",
        stage.FRONT / "field.cpp",
        *stage.LIB,
        "-o",
        "deletion",
    )


def field(w, p):
    d = w / str(p)
    d.mkdir()
    for z in ("r7", "r4", "r3", "source", "pick", "del"):
        (d / z).mkdir()
    for r in ("7", "4", "3"):
        with (d / ("w" + r)).open("w") as f:
            previous.call(
                d, sys.executable, "-B", w / "assembly.py", ALG, r, str(p), stdout=f
            )
        with (d / ("l" + r)).open("w") as f:
            previous.call(d / ("r" + r), w / "planes", "../w" + r, stdout=f)
        print(
            p, r, "planes", sha256((d / ("w" + r)).read_bytes()).hexdigest(), flush=True
        )
    with (d / "stats").open("w") as f:
        previous.call(d, w / "deletion", str(p), stdout=f)
    row = (d / "stats").read_text().split()
    assert row[:4] == ["deletion", str(p), "1613", "47213491"]
    print(*row[:4])
    home = Path.cwd()
    try:
        os.chdir(d)
        projections()
    finally:
        os.chdir(home)


if __name__ == "__main__":
    if sys.argv[1:]:
        raise ValueError
    for k in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[k] = "1"
    with TemporaryDirectory(suffix=".nosync") as root:
        w = Path(root).resolve()
        programs(w)
        for P in (251, 239):
            field(w, P)
