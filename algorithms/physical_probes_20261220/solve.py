"""Complete characteristic-zero harmonic systems in the rational path frame."""

from flint import fmpq as F, fmpq_mat as M, fmpz_mat
from hashlib import sha256
from pathlib import Path
import sys
import time


def solve(name):
    t = time.monotonic()
    f = Path(name + ".system")
    with f.open() as file:
        rows, n, r, s, h = map(int, file.readline().split())
        assert r + s + h == n
        a, b, c = [list(map(int, file.readline().split())) for i in range(3)]
        assert len(set(a)) == len(a) == len(b) == r + s
        assert sorted(b + c) == list(range(n))
        take = {k: i for i, k in enumerate(a)}
        pos = {k: i for i, k in enumerate(b + c)}
        u = M(r + s, r + s)
        v = M(r + s, h)
        for i in range(rows):
            line = iter(file.readline().split())
            if i not in take:
                continue
            ii = take[i]
            for index, d in zip(line, line, strict=True):
                j = pos[int(index)]
                if j < r + s:
                    u[ii, j] = F(d)
                else:
                    v[ii, j - r - s] = -F(d)
        assert file.read() == ""
    x = u.solve(v, algorithm="dixon")
    t0, d = x.numer_denom()
    out = fmpz_mat(n, h)
    for i, k in enumerate(b):
        for j in range(h):
            out[k, j] = t0[i, j]
    for j, k in enumerate(c):
        out[k, j] = d
    # Verify all rows, including those not used in the solve.
    with f.open() as file:
        for i in range(4):
            file.readline()
        for step in range(0, rows, 96):
            sub = M(min(rows - step, 96), n)
            for i in range(sub.nrows()):
                line = iter(file.readline().split())
                for j, x in zip(line, line, strict=True):
                    sub[i, int(j)] = F(x)
            assert (sub.numer_denom()[0] * out).is_zero()
    path = Path(name + ".kernel")
    with path.open("w") as file:
        print(n, h, d, file=file)
        for i in range(n):
            print(*(out[i, j] for j in range(h)), file=file)
    print(
        name,
        n,
        h,
        len(str(d)),
        rows * h,
        sha256(path.read_bytes()).hexdigest(),
        round(time.monotonic() - t, 3),
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    for name in sys.argv[1:]:
        solve(name)
