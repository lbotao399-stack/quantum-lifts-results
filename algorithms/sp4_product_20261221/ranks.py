"""Reconstruct all compact ranks used for the rank-four comparison."""

from conventions import W, ROOT, ALG, PRIME
from endpoints import atoms, emit, move, proj
from sp3_native import dimensions
from collections import Counter, defaultdict
import gzip
import csv
import os
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from flint import nmod_mat


def weyl(q):
    vec = {q: 1}
    for i, j in ((0, 1), (2, 3), (2, 4), (3, 4)):
        z = Counter(vec)
        for w, n in vec.items():
            if w[j]:
                t = list(w)
                t[i] += 1
                t[j] -= 1
                z[tuple(t)] -= n
        vec = z
    return {v: n for v, n in vec.items() if n}


def orthogonal():
    # Independent use of raw native weights, including all positive roots.
    keys = defaultdict(list)
    for q in (*W, (0, 0, 8, 3, 2), (1, 1, 6, 2, 2)):
        for v, n in weyl(q).items():
            keys[v].append((q, n))
    result = defaultdict(Counter)
    with gzip.open(ALG / "so9_window_20261221/data/so9.csv.gz", "rt") as f:
        z = csv.reader(f)
        labels = next(z)[8:21]
        for row in z:
            w = tuple(map(int, row[1:6]))
            for q, n in keys.get(w, []):
                result[q, int(row[6])].update(
                    {k: n * int(x) for k, x in zip(labels, row[8:21], strict=True)}
                )
    for i, q in enumerate(W):
        out = []
        for y in range(11 - i, 14 - i):
            r = result[q, y]
            assert r["finite_cochains"] == r["Q0_in"] + r["Q0_out"] + r["classical"]
            out.append((r["classical"], r["stable_image"]))
        print("SO9", q, out)
        assert (
            out
            == [
                [(0, 0), (86, 85), (0, 0)],
                [(512, 512), (0, 0), (179, 179)],
                [(0, 0), (442, 441), (0, 0)],
                [(61, 61), (0, 0), (27, 27)],
            ][i]
        )
    assert result[(0, 0, 8, 3, 2), 12]["stable_image"] == 42
    assert result[(1, 1, 6, 2, 2), 12]["stable_image"] == 25
    return result


# (weight number, length) -> (dimension of I, Q0, augmented dimension).
# Zero second entries in the tuple are terminal spaces. None uses an adjacent bound.
sp = {
    (0, 10): (16, 16, None),
    (0, 11): (132, 116, None),
    (0, 12): (311, 184, 195),
    (0, 13): (242, 58, None),
    (0, 14): (59, 0, None),
    (1, 10): (172, 171, 172),
    (1, 11): (526, 355, None),
    (1, 12): (589, 189, 233),
    (1, 13): (189, 0, None),
    (2, 10): (105, 98, 105),
    (2, 11): (156, 58, None),
    (2, 12): (63, 0, None),
    (3, 10): (4, 1, 4),
    (3, 11): (1, 0, None),
}


def sizes(result):
    for (i, y), (n, r, _) in sp.items():
        m = sum(dimensions(W[i], y, (y + 1) // 2).values())
        b = sum(dimensions(W[i], y, 4).values())
        assert m == result[W[i], y]["stable_cochains"] and m - b == n
        print("Sp4", W[i], y, m, b, n)
    for i, q in enumerate(W):
        observed = []
        for y in range(11 - i, 14 - i):
            v = result[q, y]
            dim, rank, _ = sp.get((i, y), (0, 0, None))
            prev = sp.get((i, y - 1), (0, 0, None))[1]
            defect = int((i, y) == (1, 11))
            incoming = result[q, y - 1]["stable_Q0_out"] - prev - int((i, y) == (1, 12))
            outgoing = v["stable_Q0_out"] - rank - defect
            finite = v["stable_cochains"] - dim
            observed.append(finite - incoming - outgoing)
            print("finite", q, y, finite, incoming, outgoing, observed[-1])
        assert observed == [[0, 84, 0], [512, 1, 178], [0, 441, 0], [61, 0, 26]][i]


def pivot(R, k):
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(k)]


def check(M, p):
    independent = []
    for offset in range(0, len(M), 500):
        u = independent + list(range(offset, min(offset + 500, len(M))))
        reduced, k = nmod_mat(M[u].tolist(), p).transpose().rref()
        independent = [u[i] for i in pivot(reduced, k)]
    B = nmod_mat(M[independent].tolist(), p)
    J = pivot(*B.rref())
    d = nmod_mat(M[np.ix_(independent, J)].tolist(), p).det()
    assert d
    return len(independent), int(d)


def images(work, i, y, seed, terminal=None, *, rank=4, weights=W, table=sp):
    w = weights[i]
    a = list(atoms(w, y, rank))
    assert len(a) == len(set(a))
    pos = {x: i for i, x in enumerate(a)}
    with open(work / "src", "w") as f:
        emit(f, a, y, rank)
    mode = "c" if terminal else ("j" if table[i, y][2] else "q")
    with open(work / "src") as f, open(work / "out", "wb") as g:
        subprocess.run([work / "tape", mode, str(seed)], stdin=f, stdout=g, check=True)
    b = np.fromfile(work / "out", dtype=np.int32).reshape(len(a), -1)
    c = []
    indices = []
    ptr = [0]
    for x in a:
        for v, u in proj(x, w).items():
            c.append(u if u <= PRIME // 2 else u - PRIME)
            indices.append(pos[v])
        ptr.append(len(c))
    A = csr_matrix((np.array(c, dtype=np.int64), indices, ptr), shape=(len(a), len(a)))
    move.cache_clear()
    assert abs(b).max().item() * np.diff(ptr).max().item() * (PRIME // 2) < 2**63
    C = (A @ b) % PRIME
    data = [check(C[:, :440], PRIME)]
    if mode == "j":
        data.append(check(C, PRIME))
    print("minor", seed, i, y, len(a), data, flush=True)
    expected = [terminal] if terminal else [r for r in table[i, y][1:] if r]
    assert [d[0] for d in data] == expected


def replay():
    sizes(orthogonal())
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                ROOT / "tape.cpp",
                "-o",
                d / "tape",
            ],
            check=True,
        )
        for i, y in sp:
            if sp[i, y][1]:
                images(d, i, y, 17)
        # Exclude the two possible terminal identity kernels as well.
        images(d, 0, 14, 17, 1)
        images(d, 2, 12, 17, 5)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    replay()
