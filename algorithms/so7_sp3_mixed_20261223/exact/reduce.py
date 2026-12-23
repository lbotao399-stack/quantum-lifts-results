from minor import load, write
from pathlib import Path
import sys
from flint import nmod_mat, fmpq_mat, fmpz_mat
from math import lcm


def clock(*x):
    print(*x, flush=True)


def coefficients(g, t):
    d = Path(g)
    a = load(d / ({"EDCB": "DCBBB", "FCCB": "EBBBB"}[t] + "-11.dat"))
    q = load(d / (t + ".first"))
    l = load(d / ("weighted-" + t if g == "B" else t + ".incoming"))
    m, n = a.nrows(), a.ncols()
    r = {
        ("B", "FCCB"): 899,
        ("B", "EDCB"): 1573,
        ("C", "FCCB"): 981,
        ("C", "EDCB"): 1753,
    }[g, t]
    assert (
        l.nrows() == m == q.nrows() and l.ncols() == 1 and q.ncols() >= 1 + (g == "B")
    )
    b = fmpq_mat(m, 1)
    for i in range(m):
        b[i, 0] = (q[i, 0] if g == "B" else 0) - l[i, 0]
    clock(g, t, "shape", m, n)
    p = 251
    residue = lambda x: int(x.p) % p * pow(int(x.q), -1, p) % p
    mod = nmod_mat(m, n, p)
    for i in range(m):
        for j in range(n):
            x = a[i, j]
            if x:
                mod[i, j] = residue(x)
    R, k = mod.rref()
    assert k == r
    ids = [next(j for j in range(i, n) if R[i, j]) for i in range(r)]
    del mod, R
    clock("pivots", len(ids))
    for c in range(int(g == "B"), q.ncols()):
        s = nmod_mat(r + 1, m, p)
        for i in range(r + 1):
            for j in range(m):
                x = a[j, ids[i]] if i < r else q[j, c]
                if x:
                    s[i, j] = residue(x)
        R, k = s.rref()
        if k > r:
            break
    assert k == r + 1
    rows = [next(j for j in range(i, m) if R[i, j]) for i in range(k)]
    X = fmpz_mat(m, k)
    Y = fmpz_mat(m, 1)
    for i in range(m):
        v = [a[i, j] for j in ids] + [q[i, c], b[i, 0]]
        h = lcm(*(int(z.q) for z in v))
        for j, z in enumerate(v[:-1]):
            if z:
                X[i, j] = (h * z).p
        Y[i, 0] = (h * b[i, 0]).p
    A = fmpz_mat(k, k, [X[i, j] for i in rows for j in range(k)])
    B = fmpz_mat(k, 1, [Y[i, 0] for i in rows])
    clock("solving", k, "column", c)
    x = A.solve(B)
    clock("multiplier", x[r, 0], "residue", residue(x[r, 0]))
    z, h = x.numer_denom()
    assert X * z == Y * h
    full = fmpq_mat(n + q.ncols(), 1)
    for j, i in enumerate(ids):
        full[i, 0] = x[j, 0]
    full[n + c, 0] = x[r, 0]
    write(d / (t + ".certificate"), full)
    clock("all rows verified", m)


if __name__ == "__main__":
    coefficients(*sys.argv[1:])
