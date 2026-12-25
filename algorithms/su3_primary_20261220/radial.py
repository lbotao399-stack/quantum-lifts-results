"""Rational radial orthogonalization with all rows of the normal equations checked."""

import gzip
from pathlib import Path
import hashlib
import json
import sys
import time
import resource
from flint import fmpq as Q, fmpq_mat as M


def mark(*x):
    print(
        *x,
        round(time.process_time(), 3),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )


def residues(s, p):
    return [[int(x.p) * pow(int(x.q), -1, p) % p for x in row] for row in s.tolist()]


def exact(name):
    file = Path(name + ".rows")
    with file.open() as f:
        n, r, low, h = map(int, f.readline().split())
        pivots = list(map(int, f.readline().split()))
        assert len(pivots) == r == len(set(pivots))
        m = r + low
        k = h - low
        G = M(m, m)
        C = M(m, k)
        W = M(k, k)
        nnz = 0
        for i in range(r + h):
            row = iter(f.readline().split())
            seen = set()
            for j, x in zip(row, row, strict=True):
                j = int(j)
                assert 0 <= j <= i and j not in seen
                seen.add(j)
                v = Q(x)
                if i < m:
                    G[i, j] = v
                    if i != j:
                        G[j, i] = v
                elif j < m:
                    C[j, i - m] = v
                else:
                    W[i - m, j - m] = v
                    W[j - m, i - m] = v
                nnz += 1
            assert i in seen
        assert not f.read().strip()
    mark("gram", name, n, r, low, k, nnz)
    X = G.solve(C, algorithm="dixon")
    mark("solved", m, k)
    # Exact product checks with integer matrices and explicit denominators.
    Y, d = X.numer_denom()
    del X
    print("denominator digits", len(str(d)), flush=True)
    U, e = G.numer_denom()
    del G
    V, a = C.numer_denom()
    del C
    assert (U * Y) * a == V * (e * d)
    del U
    mark("all equations checked", m * k)
    S = W - M(V.transpose() * Y) / (a * d)
    g = {"GDD10": 18, "BBBBB7": 900, "FCCB9": 96, "EBBBB7": 216, "EBBBB9": 216}[name]
    S /= g
    if name == "BBBBB7":
        assert S[0, 0] == Q(918943467282315270553600000, 20864637144374383953)
        assert S[0, 0] / 1920 == Q(1435849167628617610240000, 62593911433123151859)
    if name == "GDD10":
        assert 0 < S[0, 0] < 2404682560
    assert S == S.transpose()
    for i in range(1, k + 1):
        assert M([row[:i] for row in S.tolist()[:i]]).det() > 0
    for p in (251, 239):
        raw = residues(S, p)
        print("reduction", p, raw[0], flush=True)
    mark("reduced", name)
    out = dict(
        name=name,
        dimensions=[n, r, low, h],
        pivots=pivots,
        numerator=[[str(v) for v in row] for row in Y.tolist()],
        denominator=str(d),
        gram=[[str(v) for v in row] for row in S.tolist()],
    )
    path = Path(name + ".json.gz")
    data = json.dumps(out, separators=(",", ":"), sort_keys=True).encode()
    path.write_bytes(gzip.compress(data, mtime=0))
    print("gram[0,0]", str(S[0, 0])[:180], "digits", len(str(S[0, 0])))
    print("uncompressed", name, len(data), hashlib.sha256(data).hexdigest())
    del out["numerator"]
    out.update(
        uncompressed_sha256=hashlib.sha256(data).hexdigest(),
        lower_triangle_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
        polarization_denominator=g,
        verified_equations=m * k,
        nonzero_lower_triangle=nnz,
    )
    Path(name + ".summary").write_text(json.dumps(out, sort_keys=True, indent=1) + "\n")
    mark("done", name)


if __name__ == "__main__":
    exact(sys.argv[1])
