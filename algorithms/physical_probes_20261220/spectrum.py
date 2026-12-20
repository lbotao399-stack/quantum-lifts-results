"""Simultaneous full-pencil eigenvalue enclosures from integer quadratic forms."""

import os

for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import gzip
import json
import sys
import time
from hashlib import sha256
from pathlib import Path
import numpy as np
from flint import fmpz_mat as Z, fmpq as Q, arb_mat, arb, ctx
from forms import commutant
from statistics143 import N, statistics, calibration, label, rank_probability

bits = 192
unit = 1 << bits
fractional = 352
grid = 1 << fractional
diagonal = grid * unit**2
keys = ["energy", "internal"]


def integer(x, scale=unit):
    q = x.mid().fmpq() * scale
    return int((q + Q(1, 2)).floor())


def input_matrix(A):
    def floor(x):
        z = Q(x)
        return (z.p * grid) // z.q

    return Z([[floor(x) for x in row] for row in A])


def setup(A):
    return arb_mat([[arb(Q(x)) for x in row] for row in A])


def whiten(G):
    n = G.nrows()
    L = arb_mat(n, n)
    for j in range(n):
        for i in range(j, n):
            r = G[i, j] - sum(
                L[i, k] * L[j, k] for k in range(j) if L[j, k] and L[i, k]
            )
            if i == j:
                assert r > 0
                L[i, j] = r.sqrt()
            else:
                L[i, j] = r / L[j, j]
    return L.inv().mid()


def approximate(A, linv):
    H = (linv * A * linv.transpose()).mid()
    n = A.nrows()
    approx = np.array([[float(x) for x in row] for row in H.tolist()])
    values, B = np.linalg.eigh(approx)
    assert np.all(np.isfinite(values)) and np.min(np.diff(values)) > 0
    X = arb_mat(B.tolist())
    for step in range(5):
        gram = (X.transpose() * X).mid()
        t = (X.transpose() * H * X).mid()
        d = [(t[i, i] / gram[i, i]).mid() for i in range(n)]
        update = arb_mat(n, n)
        for j in range(n):
            for i in range(n):
                if i == j:
                    update[i, i] = 1 / gram[i, i].sqrt()
                else:
                    update[i, j] = (t[i, j] - gram[i, j] * d[j]) / (d[j] - d[i])
        X = (X * update).mid()
    v = (linv.transpose() * X).mid()
    return [integer(x) for x in d], Z([[integer(x) for x in row] for row in v.tolist()])


def residual(G, P, l, V):
    # G and P use the floor grid. Each entry of V has denominator unit.
    assert G == G.transpose() and P == P.transpose()
    assert len(l) == V.ncols() == V.nrows() == G.nrows() == P.nrows() == N
    T = V.transpose()
    colnorm = max(sum(abs(int(x)) for x in row) for row in T.tolist())

    def defect(matrix, expected):
        z = T * (matrix * V)
        assert z == z.transpose()
        for i, v in enumerate(expected):
            z[i, i] -= v
        return max(abs(int(x)) for x in z.entries())

    orth = defect(G, [diagonal] * N)
    r = defect(P, [x * grid * unit for x in l])
    bound = N * (orth + colnorm**2)
    assert bound < diagonal
    e = N * (r + colnorm**2) * unit + max(map(abs, l)) * bound
    radius = -(-e // (diagonal - bound))
    assert radius < 1 << (bits - 100)
    lo = [x - radius for x in l]
    hi = [x + radius for x in l]
    assert all(u < v for u, v in zip(hi, lo[1:]))
    return dict(
        colnorm=colnorm,
        orth_max=orth,
        residual_max=r,
        radius=radius,
        centres=l,
        minimum_gap_lower=min(y - x for x, y in zip(hi, lo[1:])),
        statistics=statistics(lo, hi),
    )


def symmetry(row):
    rev = dict(row)
    rev["energy"], rev["internal"] = row["internal"], row["energy"]
    result = []
    for p in (1000003, 1000033):
        for t in [row, rev]:
            r = commutant(t, p)
            assert r == [143, 142]
            result.append([p, *r])
    return result


def analyse(ref, out):
    groups = {}
    for g in ["structured", "random"]:
        data = gzip.decompress((ref / (g + ".jsonl.gz")).read_bytes())
        groups[g] = [json.loads(row) for row in data.splitlines()]
        assert len(groups[g]) == 2048
    validation = calibration(groups)
    assert (
        validation == json.loads((ref / "references.json").read_text())["calibration"]
    )
    assert validation["passes"]
    ranks = {}
    for k in keys:
        obs = out[k]["statistics"]
        ranks[k] = {
            g: [
                rank_probability(x, [u["statistics"][i] for u in rows])
                for i, x in enumerate(obs)
            ]
            for g, rows in groups.items()
        }
        out[k]["classification"] = label(obs)
    decision = "mixed or inconclusive"
    for g, h in [("random", "structured"), ("structured", "random")]:
        if all(
            out[k]["classification"] == g
            and all(r["reject"] for r in ranks[k][h])
            and all(not r["possible"] for r in ranks[k][g])
            for k in keys
        ):
            decision = g
    out["decision"] = decision
    out["comparisons"] = ranks
    return out


def check_singletons(data, out):
    res = out["isolated"] = {}
    for y in ["5", "9"]:
        item = data[y]
        g = Q(item["metric"][0][0])
        assert g > 0
        row = res[y] = {}
        for k in keys:
            f = Q(item[k][0][0]) / g
            assert all(abs(unit * f - v) > out[k]["radius"] for v in out[k]["centres"])
            row[k] = str(f)
    for k in keys:
        assert res["5"][k] != res["9"][k]


def run(data, ref, dest):
    raw = gzip.decompress((data / "forms.json.gz").read_bytes())
    full = json.loads(raw)
    row = full["7"]
    out = {
        "bits": bits,
        "input_fractional_bits": fractional,
        "forms_sha256": sha256(raw).hexdigest(),
        "commutant": symmetry(row),
    }
    ctx.prec = 416
    for y, item in full.items():
        for field in ("metric", *keys):
            a = item[field]
            assert all(len(b) == len(a) for b in a)
            assert all(a[i][j] == a[j][i] for i in range(len(a)) for j in range(i))
    start = time.monotonic()
    G = input_matrix(row["metric"])
    linv = whiten(setup(row["metric"]))
    for k in keys:
        P = input_matrix(row[k])
        l, V = approximate(setup(row[k]), linv)
        out[k] = residual(G, P, l, V)
        vfile = (
            json.dumps([[int(x) for x in r] for r in V.tolist()], separators=(",", ":"))
            + "\n"
        ).encode()
        (dest / (k + ".vectors.gz")).write_bytes(gzip.compress(vfile, mtime=0))
        out[k]["vectors_sha256"] = sha256(vfile).hexdigest()
        print(
            k,
            "radius",
            out[k]["radius"],
            "min gap lower",
            out[k]["minimum_gap_lower"],
            "statistics",
            out[k]["statistics"],
            "elapsed",
            round(time.monotonic() - start, 3),
            flush=True,
        )
    check_singletons(full, out)
    analyse(ref, out)
    print(out["decision"], json.dumps(out["comparisons"]))
    (dest / "spectrum.json").write_text(
        json.dumps(out, sort_keys=True, indent=1) + "\n"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(*map(Path, sys.argv[1:]))
