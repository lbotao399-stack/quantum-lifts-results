"""The fixed 143-level validation. Use python3 -B reference.py NEW_DIRECTORY."""

import os

for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[name] = "1"
import ctypes
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import subprocess
import sys
import time
import numpy as np
from flint import fmpz_mat
from statistics143 import N, statistics, calibration

base = Path(__file__).resolve().parent
pin = "ecc91f109f0e77a4035b2ff86fefc9bea57a4837"
seeds_sha = "0ce4d9aa0c5e3cea505a559a3372447cdd3ace142ea62a47274c62344cef91b7"
n = N
eye = np.eye(n, dtype=np.int64)


def get_seeds():
    for f in ["seeds.txt", "REGISTRATION.md"]:
        blob = subprocess.check_output(
            ["git", "show", pin + ":algorithms/" + base.name + "/" + f], cwd=base
        )
        assert blob == (base / f).read_bytes()
    data = (base / "seeds.txt").read_bytes()
    assert sha256(data).hexdigest() == seeds_sha
    seeds = [bytes.fromhex(x) for x in data.decode().splitlines()]
    assert len(seeds) == len(set(seeds)) == 4096 and all(len(s) == 32 for s in seeds)
    return seeds


def stream(seed):
    j = 0
    while True:
        block = sha256(seed + j.to_bytes(8, "big")).digest()
        yield from np.frombuffer(block, dtype=">u8").tolist()
        j += 1


def model(seed, kind):
    pool = stream(seed)
    if kind == "random":
        s = np.fromiter((next(pool) for _ in range(n * (n + 1) // 2)), dtype=np.uint64)
        upper = np.triu_indices(n)
        a = np.zeros((n, n), dtype=np.int64)
        a[upper] = (s & ((1 << 21) - 1)).astype(np.int64) - (1 << 20)
        a[upper[::-1]] = a[upper]
        return a, None
    levels = set()
    while len(levels) < n:
        levels.add(next(pool) & ((1 << 40) - 1))
    d = np.array(sorted(levels), dtype=np.int64)
    q = eye.copy()
    for start in [0, 15, 0, 15]:
        v = np.zeros(n, dtype=np.int64)
        v[start : start + 128] = [2 * (next(pool) & 1) - 1 for _ in range(128)]
        q = 64 * q - np.outer(q @ v, v)
        assert np.max(np.abs(q)) <= 1 << 24
    assert np.array_equal(q.T @ q, eye * (1 << 48))
    return np.ascontiguousarray(q.T), d


def numeric(a, d):
    if d is None:
        m = a * 2.0**-20
    else:
        q = a.T * 2.0**-24
        z = (q * (d * 2.0**-40)) @ q.T
        m = np.triu(z) + np.triu(z, 1).T
    assert np.all(np.isfinite(m)) and np.max(np.abs(m)) <= 1
    return m


def load_checker(dest):
    so = dest / "residual.so"
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-fPIC",
            "-shared",
            base / "residual.cpp",
            "-o",
            so,
        ],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    fun = lib.check_reference
    fun.restype = None
    fun.argtypes = [ctypes.c_void_p] * 5
    return fun


def quantize(x, bits):
    assert np.all(np.isfinite(x)) and np.max(np.abs(x)) < 256
    return np.ascontiguousarray(np.rint(x * (2.0**bits)), dtype=np.int64)


def residual(check, a, d, l, v):
    out = np.empty(4, dtype=np.int64)
    assert all(x.flags.c_contiguous and x.dtype == np.int64 for x in (a, l, v, out))
    assert a.shape == v.shape == (n, n) and l.shape == (n,)
    if d is not None:
        assert d.shape == (n,) and d.dtype == np.int64 and d.flags.c_contiguous
    check(*(None if x is None else x.ctypes.data for x in [a, d, l, v, out]))
    m, u, t, w = map(int, out)
    defect = (m << 60) + u
    r = (t << 60) + w
    shift = n + 1 if d is None else 1
    scale = 96 if d is None else 120
    assert n * defect < (1 << 100)
    # Weyl bound from the polar factor, in units 2^-60.
    # All norms here are for matrices with the scalar offset removed.
    h = n if d is None else 1
    assert max(abs(int(i)) for i in l) <= h << 45
    e = F(n * r, 2**scale) + F(2 * h * n * defect, 1 << 102)
    width = -((-e.numerator << 60) // e.denominator)
    z = [(int(x) << 15) + (shift << 60) for x in l]
    bounds = ([x - width for x in z], [x + width for x in z])
    if d is not None:
        actual = [(1 << 60) + (int(x) << 20) for x in d]
        assert all(x <= t <= y for x, y, t in zip(*bounds, actual))
        bounds = (actual, actual)
    assert all(x < y for x, y in zip(bounds[1], bounds[0][1:]))
    return dict(
        orth=defect, residual=r, radius=width, centre=z, statistics=statistics(*bounds)
    ), bounds


def change_basis(m):
    # A real shear, applied on every other coordinate. Use the full new
    # metric, including the final singleton of the odd-dimensional matrix.
    b = eye.copy()
    for i in range(0, n - 1, 2):
        b[i, i + 1] = 1
    inv = 2 * eye - b
    assert np.array_equal(b @ inv, eye)
    g = b.T @ b
    r = b.T @ m @ b
    c = np.linalg.cholesky(g)
    z = np.linalg.solve(c, np.linalg.solve(c, r).T)
    l, v = np.linalg.eigh(z)
    return l, b @ np.linalg.solve(c.T, v)


def exact_roots(a, bounds):
    coef = [int(x) for x in fmpz_mat(a.tolist()).charpoly().coeffs()]
    assert len(coef) == n + 1 and coef[-1] == 1

    def evaluate(x):
        y = x - ((n + 1) << 60)
        z = 1
        for j, c in enumerate(reversed(coef[:-1]), start=1):
            z = z * y + (c << (40 * j))
        return z

    assert all(evaluate(x) * evaluate(y) < 0 for x, y in zip(*bounds))
    return sha256((" ".join(map(str, coef))).encode()).hexdigest()


def graph(one, two):
    def get(item):
        a, d, v, data, (lo, hi) = item
        if d is not None:
            return a.astype(object), 24, F(0)
        gap = min(y - x for y, x in zip(lo[1:], hi[:-1]))
        err = F(12 * data["residual"], gap << 36)
        dist = F(n * data["orth"], 1 << 102) + 2 * err
        return v.astype(object), 51, dist

    u, r, x = get(one)
    v, s, y = get(two)
    a = u @ v.T
    # For normalized exact eigenvectors use ||u||, ||v|| <= 1+dist.
    bound = (x + y + x * y) * (1 << (r + s))
    edges = []
    seen = {0}
    queue = [0]
    while queue:
        i = queue.pop()
        for j in range(n):
            k = j + n if i < n else j
            if k in seen:
                continue
            dot = abs(a[i, j] if i < n else a[j, i - n])
            if dot > bound:
                edges.append([i, k, int(dot)])
                queue.append(k)
                seen.add(k)
    assert len(seen) == 2 * n
    return dict(edges=edges, threshold=str(bound), bits=r + s)


def controls():
    packet = json.loads(
        (base.parent / "physical_diagnostic_20261204/half-bps-control.json").read_text()
    )
    g, m = (
        [list(map(int, row)) for row in packet[k]]
        for k in ["radial_gram", "product_radial_gram"]
    )
    assert g == [[46080, 1920], [1920, 6800]] and m == [
        [5160960, 215040],
        [215040, 277760],
    ]

    def det(a, x):
        return (a[0][0] - x * g[0][0]) * (a[1][1] - x * g[1][1]) - (
            a[0][1] - x * g[0][1]
        ) ** 2

    for x in [40, 112]:
        assert not det(m, x)
    z = np.array([[1, 1, 0, 0], [1, 1, 0, 0], [0, 0, 2, 0], [0, 0, 0, 3]])
    assert np.array_equal(z @ [1, -1, 0, 0], np.zeros(4))
    try:
        statistics([0, 2, 2, 3] + list(range(4, n)), [0, 2, 2, 3] + list(range(4, n)))
    except AssertionError:
        pass
    else:
        raise AssertionError("accepted double root")
    return dict(protected=[40, 112], null=[0, 2, 2, 3])


def digest(a, d):
    return sha256(
        a.astype("<i8").tobytes()
        + (d.astype("<i8").tobytes() if d is not None else b"")
    ).hexdigest()


def run(dest):
    start = time.monotonic()
    seeds = get_seeds()
    dest.mkdir(parents=True, exist_ok=False)
    check = load_checker(dest)
    result = controls()
    rows = {}
    for j, kind in enumerate(("structured", "random")):
        group = rows[kind] = []
        twopairs = []
        with (dest / (kind + ".jsonl")).open("w") as file:
            for i, seed in enumerate(seeds[2048 * j : 2048 * (j + 1)]):
                a, d = model(seed, kind)
                m = numeric(a, d)
                w, v = np.linalg.eigh(m)
                w = quantize(w, 45)
                v = quantize(v.T, 51)
                data, bounds = residual(check, a, d, w, v)
                data.update(matrix=digest(a, d))
                if d is not None:
                    data["exact_40"] = d.tolist()
                if i < 2:
                    x, y = change_basis(m)
                    second, other = residual(
                        check, a, d, quantize(x, 45), quantize(y.T, 51)
                    )
                    assert all(
                        max(p, q) <= min(u, z) for p, u, q, z in zip(*bounds, *other)
                    )
                    if d is None:
                        data["polynomial_sha256"] = exact_roots(a, bounds)
                    data["shear"] = second
                    twopairs.append((a, d, v, data, bounds))
                print(
                    json.dumps(data, sort_keys=True, separators=(",", ":")),
                    file=file,
                    flush=True,
                )
                group.append(data)
                if i % 256 == 0:
                    print(kind, i, round(time.monotonic() - start, 3), flush=True)
        result[kind + "_commutant"] = graph(*twopairs)
    result["calibration"] = calibration(rows)
    print("outcome", result["calibration"], flush=True)
    for kind in rows:
        src = dest / (kind + ".jsonl")
        data = src.read_bytes()
        result[kind + "_sha256"] = sha256(data).hexdigest()
        (dest / (kind + ".jsonl.gz")).write_bytes(
            gzip.compress(data, compresslevel=9, mtime=0)
        )
    (dest / "references.json").write_text(
        json.dumps(result, sort_keys=True, indent=1) + "\n"
    )
    print("hash", sha256((dest / "references.json").read_bytes()).hexdigest())
    print(
        "elapsed",
        time.monotonic() - start,
        "cpu",
        time.process_time(),
        "rss",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )


if __name__ == "__main__":
    assert len(sys.argv) == 2
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]).resolve())
