"""Full differentials and all parent products on subdiagrams at a second prime.

Use the same Chevalley and Young coordinate construction, changing the prime
only inside a private scratch directory.  No call to the filtered algorithm,
boundary complement, production rank profiles or stored product routes.
"""

import os
import sys
from pathlib import Path
import argparse
import tempfile
import subprocess
import hashlib
import json
import gzip
import time

HERE = Path(__file__).resolve().parent
MAIN = HERE.parent
SHARED = MAIN.parent / "g2_d2_20261219"

P = 239


def start(N, scratch, extra):
    # Compile just the generic prefix arithmetic at this prime.
    with tempfile.TemporaryDirectory(dir=scratch, suffix=".nosync") as tmp:
        d = Path(tmp).resolve()
        s = (MAIN / "colour.py").read_text()
        assert s.count("P = 251") == 1
        (d / "colour.py").write_text(s.replace("P = 251", f"P = {P}"))
        (d / "field.cpp").write_text(
            (SHARED / "field.cpp").read_text().split("#include <fstream>")[0]
        )
        (d / "field.py").write_text(
            (SHARED / "field.py")
            .read_text()
            .split("assert P == 251")[0]
            .replace("field.so", "numeric.so")
        )
        cxx = os.getenv("CXX", "c++")
        blas = (
            ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
        )
        subprocess.run(
            [
                cxx,
                "-O3",
                "-std=c++17",
                "-fPIC",
                "-shared",
                f"-DPRIME={P}",
                str(d / "field.cpp"),
                "-o",
                str(d / "numeric.so"),
                *blas,
            ],
            check=True,
        )
        env = dict(
            os.environ, G2_WORK=str(d), WINDOW_COLOURS=str(N), PYTHONHASHSEED="0"
        )
        env.pop("PYTHONOPTIMIZE", None)
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-u",
                str(Path(__file__).resolve()),
                "--worker",
                str(N),
                *(["--extra"] if extra else []),
            ],
            check=True,
            env=env,
        )
        return (d / "rank.json").read_bytes()


def worker(N, extra):
    import numpy as np
    from functools import cache

    d = Path(os.environ["G2_WORK"])
    sys.path[:0] = [str(d), str(MAIN), str(SHARED)]
    import colour
    import young
    from products import applyH, clearcup, needs
    from characters import cochains, shapes

    assert colour.P == young.P == P
    young.pathw = lambda s, a: d / (
        "p" + "_".join(map(str, s)) + "-" + "_".join(map(str, a)) + ".npz"
    )

    @cache
    def incoming(s, b):
        selection = {}
        n = 0
        # Reverse the ordering of all possible incoming edges.
        for a, mult in sorted(colour.moves(b, 1), reverse=True):
            if a not in colour.edges(sum(s)):
                continue
            r = young.dim(s, a)
            if not r:
                continue
            assert mult == len(colour.high(a, b))
            for i in range(mult):
                selection[a, i] = slice(n, n + r)
                n += r
        return n, selection

    young.pathidx = incoming

    def rank(A, cuts):
        # Eliminate all boundary columns first. Use FLINT pivots on row
        # strips and conventional binary64 on the remaining rectangle.
        m, n = A.shape
        assert A.dtype == np.int8 and max(m, n) < 20000
        if not m or not n:
            return [0] * len(cuts), []
        rows = np.arange(m)
        np.random.default_rng(m + n).shuffle(rows)
        labels = []
        reached = []
        low = 0
        for high in cuts:
            for j in range(low, high, 192):
                end = min(high, j + 192)
                while len(rows):
                    active = np.flatnonzero(A[rows, j:end].any(axis=1))
                    if not len(active):
                        break
                    sample = rows[active[:240]]
                    H = A[sample, j:end]
                    r = colour.pivs(H)
                    c = colour.pivs(H[r].T)
                    assert len(r) == len(c) > 0
                    i = sample[r]
                    k = np.array(c) + j
                    labels.extend(k.tolist())
                    T = colour.inverse(A[np.ix_(i, k)]).astype("d")
                    U = (T @ A[i, j:]) % P
                    assert np.array_equal(U[:, c], np.eye(len(k)))
                    rows = np.setdiff1d(rows, i, assume_unique=True)
                    for l in range(0, len(rows), 768):
                        g = rows[l : l + 768]
                        L = A[np.ix_(g, k)].astype("d")
                        v = A[g, j:] - L @ U
                        A[g, j:] = ((v.astype(np.int32) + P // 2) % P - P // 2).astype(
                            "b"
                        )
                    assert not A[rows, j:end][:, c].any()
            reached.append(len(labels))
            low = high
        return reached, labels

    def matrix(t, y):
        n, src = young.whole(t, y)
        m, dst = young.whole(t, y + 1)
        A = np.zeros((m, n), dtype="b")
        for w, iw in src.items():
            for v in young.qlinks(w):
                if v not in dst:
                    continue
                a = A[dst[v], iw]
                for u, h, k, B, C in young.packet(t, w, v):
                    U = a[u, h]
                    if not k:
                        continue
                    stride = max(1, 8000000 // max(1, len(C) * U.shape[1]))
                    for i in range(0, len(B), stride):
                        V = U[i * len(C) : (i + stride) * len(C)]
                        raw = np.kron(B[i : i + stride].astype("i"), C.astype("i"))
                        V[:] = (
                            (V.astype("i") + int(k) * raw + P // 2) % P - P // 2
                        ).astype("b")
        return A

    groups = {
        3: [(7, 4, 4), (3, 3, 3, 2, 2), (2, 2, 2, 2, 2, 1, 1), (3, 2, 2, 2, 2, 1)],
        4: [(9, 3, 2), (4, 3, 2, 2), (2, 2, 2, 2, 2), (3, 3, 2, 1, 1)],
    }
    if extra:
        assert N == 4
        groups[N] = [(4, 2, 2, 2, 2)]
    work = sorted(
        set(s for t in groups[N] for s in shapes(t) if s), key=lambda t: (sum(t), t)
    )
    series = {}
    data = []
    for t in work:
        c = list(map(sum, cochains(N, t)))
        parent = list(needs(t, N))
        r = [0]
        h = [0]
        g = [0]
        Q = np.empty((c[1], 0), "b")
        for y in range(1, sum(t) + 1):
            q = Q
            Q = matrix(t, y)
            assert q.shape == (c[y], c[y - 1]) and Q.shape == (
                c[y + 1] if y < sum(t) else 0,
                c[y],
            )
            M = young.whole(t, y)[1]
            if not c[y]:
                r.append(0)
                h.append(0)
                g.append(0)
                continue
            generated = []
            if len(t) == 1 and t[0] == y <= N:
                generated.append(np.eye(c[y], dtype="b"))
            for s, op, k in parent:
                u = y if op == "T" else y - sum(t) + sum(s)
                if (s, u) not in series:
                    continue
                a = applyH(s, t, u, series[s, u], op, k)
                generated.append(np.vstack([a[w] for w in M]))
            R = np.hstack(generated) if generated else np.zeros((c[y], 0), "b")
            if R.shape[1] and Q.shape[0]:
                for i in range(0, len(Q), 256):
                    assert not ((Q[i : i + 256].astype("d") @ R) % P).any(), (N, t, y)
            m = q.shape[1]
            (left, total), idx = rank(np.hstack([q, R]), [m, m + R.shape[1]])
            assert left >= r[y - 1]
            r.append(0)
            r[y - 1] = left
            if y > 1:
                h[y - 1] = c[y - 1] - r[y - 2] - left
            h.append(c[y] - left)
            g.append(total - left)
            if total > left:
                chosen = R[:, np.array(idx[left:]) - m]
                series[t, y] = {w: chosen[a] for w, a in M.items()}
        assert min(h) >= 0 and all(a >= b for a, b in zip(h, g))
        clearcup()
        item = dict(t=list(t), H=h, stable=g, ranks=r)
        data.append(item)
        if t in groups[N] or len(data) % 20 == 0:
            print(N, len(data), t, r, h, g, flush=True)
    (d / "rank.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--colours", type=int, choices=(3, 4))
    p.add_argument("--worker", type=int, choices=(3, 4), help=argparse.SUPPRESS)
    p.add_argument("--scratch", type=Path)
    p.add_argument("--record", action="store_true")
    p.add_argument(
        "--extra",
        action="store_true",
        help="check the SU(4) length-nine class separately",
    )
    p.add_argument(
        "--compare",
        action="store_true",
        help="compare saved independent ranks to the primary packet",
    )
    a = p.parse_args()
    if a.worker:
        worker(a.worker, a.extra)
        return
    print(
        "alternate.py",
        hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        flush=True,
    )
    if a.extra:
        assert a.colours in (None, 4)
        a.colours = 4
    for N in [a.colours] if a.colours else [3, 4]:
        starttime = time.monotonic()
        path = HERE / ("su4-excess-239.json" if a.extra else f"su{N}-239.json")
        if not a.compare:
            raw = start(N, a.scratch, a.extra)
            if a.record:
                path.write_bytes(raw)
            assert path.read_bytes() == raw
        else:
            raw = path.read_bytes()
        table = json.loads(raw)
        print(
            N,
            len(table),
            hashlib.sha256(raw).hexdigest(),
            round(time.monotonic() - starttime, 1),
        )
        if not a.record or a.compare:
            primary = json.loads(
                gzip.decompress((MAIN / "data" / f"su{N}.json.gz").read_bytes())
            )
            index = {tuple(r["t"]): r for r in primary}
            for row in table:
                expected = index[tuple(row["t"])]
                assert all(row[k] == expected[k] for k in row), (
                    N,
                    row,
                    expected["H"],
                    expected["stable"],
                    expected["ranks"],
                )
            print("MATCHED COMPLETE SUBDIAGRAMS", N, len(table))


if __name__ == "__main__":
    main()
