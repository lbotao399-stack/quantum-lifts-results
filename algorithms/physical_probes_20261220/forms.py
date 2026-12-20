"""All direct Wick pairings. Each rectangular coupling keeps both of its harmonic bases."""

from flint import fmpz_mat as Z, fmpq_mat as M, fmpq as Q, nmod_mat
import gzip
import json
import sys
import time
import hashlib
from pathlib import Path


def columns(t):
    with open(t + ".kernel") as stream:
        n, h, d = map(int, stream.readline().split())
        k = [list(map(int, line.split())) for line in stream]
        assert len(k) == n and all(len(row) == h for row in k)
    return d, k


def readmats(file, m, n):
    z = M(m, n)
    it = iter(file.readline().split())
    for i, x in zip(it, it, strict=True):
        z[divmod(int(i), n)] = Q(x)
    return z.numer_denom()


def to_list(m):
    return [[str(x) for x in row] for row in m.tolist()]


def piece(l, r, x, y, file):
    lden, left = columns(l)
    rden, right = columns(r)
    h, k = len(left[0]), len(right[0])
    sums = [M(h, k) for _ in range(3)]
    while True:
        line = file.readline()
        if not line.startswith("B "):
            break
        b, w, offset, other, a, m, n, f = line.split()
        o, p, a, m, n = map(int, [offset, other, a, m, n])
        c, d = readmats(file, a, a)
        L = Z(left[o : o + a * m]).transpose()
        R = right[p : p + a * n]
        z = c * Z(a, n * k, [v for row in R for v in row])
        t = Z(a * n, k, z.entries()).tolist()
        # Contract the prefix index just once for all three forms.
        for i in range(3):
            g, e = readmats(file, m, n)
            if g.is_zero():
                continue
            u = Z(n, a * k, [v for j in range(n) for row in t[j::n] for v in row])
            v = (g * u).tolist()
            V = Z(
                a * m,
                k,
                [b for j in range(a) for row in v for b in row[j * k : j * k + k]],
            )
            sums[i] += M(L * V) * (Q(f) / (d * e))
    sums = [s / (Q(lden) * rden) for s in sums]
    if l == r:
        assert all(s == s.transpose() for s in sums)
    else:
        assert sums[0].numer_denom()[0].is_zero()
    for i, s in enumerate(sums):
        for j in range(h):
            for b in range(k):
                x[i][y[l] + j, y[r] + b] = s[j, b]
                x[i][y[r] + b, y[l] + j] = s[j, b]
    return line


def matrices(s, other=False):
    names = [
        row.split()[0]
        for row in Path("jobs").read_text().splitlines()
        if int(row.split()[1]) == 9 - s
    ]
    offsets = {}
    count = 0
    for name in names:
        offsets[name] = count
        count += len(columns(name)[1][0])
    assert count == {0: 1, 2: 143, 4: 1}[s]
    out = [M(count, count) for i in range(3)]
    seen = set()
    with open(("other" if other else "pairs") + str(s)) as file:
        line = file.readline()
        start = time.monotonic()
        while line:
            mode, l, r = line.split()
            assert mode == "T" and (l, r) not in seen
            seen.add((l, r))
            line = piece(l, r, out, offsets, file)
            print(l, r, len(seen), round(time.monotonic() - start, 3), flush=True)
    assert all((t, t) in seen for t in names)
    assert all(out[0][i, i] > 0 for i in range(count))
    return {
        "origins": offsets,
        "metric": to_list(out[0]),
        "energy": to_list(out[1]),
        "internal": to_list(out[2]),
    }


def finite(a, p):
    def reduce(x):
        q = Q(x)
        return int(q.p) * pow(int(q.q), -1, p) % p

    return nmod_mat([[reduce(x) for x in row] for row in a], p)


def commutant(item, p):
    g, a, b = [finite(item[k], p) for k in ("metric", "energy", "internal")]
    a = g.inv() * a
    b = g.inv() * b
    n = a.nrows()
    v = nmod_mat(n, 1, list(range(1, n + 1)), p)
    u = b * v
    basis = nmod_mat(n, n, p)
    constraints = nmod_mat(n, n, p)
    for i in range(n):
        c = b * v - u
        for j in range(n):
            basis[j, i] = v[j, 0]
            constraints[j, i] = c[j, 0]
        v = a * v
        u = a * u
    return [basis.rank(), constraints.rank()]


def run(other):
    data = {str(9 - s): matrices(s, other) for s in [0, 4, 2]}
    raw = (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if other:
        assert gzip.decompress(Path("forms.json.gz").read_bytes()) == raw
    else:
        Path("forms.json.gz").write_bytes(gzip.compress(raw, mtime=0))
    print("forms", len(raw), hashlib.sha256(raw).hexdigest(), flush=True)
    for p in (1000003, 1000033):
        print("commutant", p, commutant(data["7"], p), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    run(sys.argv[1:] == ["--other"])
