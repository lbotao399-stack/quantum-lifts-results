from collections import Counter
from itertools import product, combinations_with_replacement
from math import comb
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import sys

HERE = Path(__file__).resolve().parent
D1 = HERE.parent / "su3_d1_20261221"
WIN = HERE.parent / "su3_window_20261221"
sys.path[:0] = [str(D1), str(WIN)]
from verify import casimir
from replay import BASE, CXX, LIB, PY, call

if not __debug__:
    raise RuntimeError("assertions required")

sys.path.insert(0, str(HERE.parent / "g2_d2_20261219/checks"))
from components import (
    averages,
    theta_terms,
    omega,
    sign,
    component,
    physical,
    mixed,
    inversions,
    norm,
)
from flint import fmpq_mat


def letters(n):
    return [
        s
        for s in combinations_with_replacement(range(5), n)
        if all(s.count(k) <= 1 for k in range(3))
    ]


def exact(raw):
    n = sum(map(len, raw)) - 3
    out = Counter()
    theta, dots = zip(*(mixed(t) for t in raw))
    r, s = map(len, dots)
    for f, t, u in theta_terms(theta):
        for left in [0, n] if n else [0]:
            if (left == 0 and t) or (left and u):
                continue
            dot = sum(dots, ())
            v = sum(
                (-1) ** k * comb(r, k) * Q(2, (s + k + 2) * (s + k + 1 if left else 1))
                for k in range(r + 1)
            )
            for g, p, q in omega(1):
                a, b = (
                    physical(t, p + (dot if left else ())),
                    physical(u, q + (() if left else dot)),
                )
                out[a, b] += f * g * norm(a) * norm(b) * v
    return out


def test(raw, k):
    n = sum(map(len, raw)) - 3
    bs = tuple(
        tuple((x, 3 * i + j) for j, x in enumerate(t)) for i, t in enumerate(raw)
    )
    src = component(bs)[0] * sign(sum(x >= 3 for t in raw for x in t))
    out = Counter()
    i = len(bs[0])
    for h, w in averages(bs):
        t = w[:k] + w[i : i + n - k]
        tri = tuple(x for x, _ in w[k:i] + w[i + n - k :])
        if set(tri) != {0, 1, 2}:
            continue
        val = src * h * sign(inversions(tri))
        for g, p, q in omega(1):
            a = ((p[0], 10),)
            b = ((q[0], 11),) + t
            v, (x, y) = component((a, b))
            out[x, y] += v * val * g * norm(x) * norm(y)
    return out


def solve(i, j):
    n = i + j - 3
    for left in [0, n] if n else [0]:
        r = []
        for raw in product(letters(i), letters(j)):
            m = exact(raw)
            a = [test(raw, k) for k in range(n + 1)]

            def flip(x, y):
                if left:
                    return y, x
                return x, y

            keys = set().union(*a) | {
                flip(x, y) for x, y in m if x[0] + x[1] + len(x[2]) == left + 1
            }
            for x, y in sorted(keys):
                f = sign((1 + len(x[2])) * (1 + len(y[2]))) if left else 1
                r.append([str(t[x, y]) for t in a] + [str(m[flip(x, y)] * f)])
        z = fmpq_mat(r)
        u, b = z.rref()

        got = [str(u[h, n + 1]) for h in range(b)]
        want = {
            (1, 2, 0): ["1"],
            (2, 2, 0): ["-4/3", "2/3"],
            (2, 2, 1): ["-2/3", "4/3"],
            (2, 3, 0): ["3/2", "1", "1/6"],
            (2, 3, 2): ["1/2", "1", "1/2"],
        }
        assert b == n + 1 and got == want[i, j, left]
        print("angular", i, j, left, "rows", len(r), "coefficients", *got, flush=True)


def run(d):
    for i, j in [(1, 2), (2, 2), (2, 3)]:
        solve(i, j)
    call(d, [*PY, D1 / "components.py"])
    call(
        d,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            "-I",
            BASE,
            "-I",
            D1,
            HERE / "ordered.cpp",
            WIN / "solve.cpp",
            BASE / "prefix.cpp",
            BASE / "tail.cpp",
            BASE / "rank.cpp",
            *LIB,
            "-o",
            "ordered",
        ],
    )
    for p in (251, 239):
        work = d / str(p)
        work.mkdir()
        (work / "cas").write_text(casimir())
        call(work, [*PY, BASE / "tables.py", "SU3", 38, p, 1, "table"])
        call(work, [d / "ordered", "table"])
        for f in ["table", "chosen.bin", "image.bin", "projected.bin"]:
            print(p, f, sha256((work / f).read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        run(Path(temp).resolve())
