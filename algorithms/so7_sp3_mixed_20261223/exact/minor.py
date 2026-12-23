from flint import fmpz_mat, fmpq_mat, fmpq
from math import lcm
from pathlib import Path


def load(p):
    with Path(p).open() as f:
        m, n = map(int, next(f).split())
        v = fmpq_mat(m, n)
        for ln in f:
            i, j, z = ln.split()
            v[int(i), int(j)] = fmpq(z)
    return v


def write(name, mat):
    with open(name, "w") as f:
        print(mat.nrows(), mat.ncols(), file=f)
        for i in range(mat.nrows()):
            for j in range(mat.ncols()):
                if mat[i, j]:
                    print(i, j, mat[i, j], file=f)


def main():
    a = load("minor.in")
    b = load("rhs.in")
    m, n = a.nrows(), b.ncols()
    X = fmpz_mat(m, m)
    Y = fmpz_mat(m, n)
    for i in range(m):
        r = [a[i, j] for j in range(m)]
        c = [b[i, j] for j in range(n)]
        h = lcm(*(int(x.q) for x in r + c))
        for j, x in enumerate(r):
            X[i, j] = (x * h).p
        for j, x in enumerate(c):
            Y[i, j] = (x * h).p
    ans = X.solve(Y)
    assert a * ans == b
    write("minor.out", ans)


def large_inverse():
    a = load("invert.in")
    n = a.nrows()
    X = fmpz_mat(n, n)
    den = []
    for i in range(n):
        r = [a[i, j] for j in range(n)]
        h = lcm(*(int(x.q) for x in r))
        den.append(h)
        for j, x in enumerate(r):
            if x:
                X[i, j] = (x * h).p
    y = X.inv()
    for j, h in enumerate(den):
        for i in range(n):
            y[i, j] *= h
    write("invert.out", y)


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["invert"]:
        large_inverse()
    else:
        main()
