"""Act on the entire length-seven generator in divided jets, then certify the exact return in the finite colour frame."""

from collections import Counter
from fractions import Fraction as F
import gzip
import hashlib
import json
import sys
from pathlib import Path
from collections import defaultdict
import functools
import math

base = Path(__file__).resolve().parent
root = base.parent
src = root / "su3_generator_20261124"
raw = b"".join(
    x.read_bytes()
    for x in sorted((src / "artifact_chunks").glob("basis.json.gz.part*"))
)
assert (
    hashlib.sha256(raw).hexdigest()
    == "b490bc860f044331b3fe29ef477e2bb52d09d2dd4b439ca9dc8c60722960cbe1"
)
data = json.loads(gzip.decompress(raw))
assert (
    hashlib.sha256((src / "certificate/generator.json.gz").read_bytes()).hexdigest()
    == "8f8235fd5a6903c1f97a78d9ca238ea7f692f1707475abac01929f7fe40a2530"
)
D = json.load(gzip.open(src / "certificate/generator.json.gz"))
tot = math.lcm(*(r[2] for r in D["full_polynomial"]))
assert tot == 2687385600
print("common denominator", tot)


def key(p, q, m):
    return p * 40 + q * 8 + m


def unpack(i):
    return (i // 40, i // 8 % 5, i % 8)


def sign(x):
    return 1 - 2 * (x & 1)


odd = [(1 + x.bit_count()) % 2 for x in range(8)] * 25


@functools.lru_cache(maxsize=65000)
def cyclic(w):
    v = min(w[i:] + w[:i] for i in range(len(w)))
    f = sum(odd[x] for x in w)
    m = 0
    c = None
    for i, x in enumerate(w):
        if w[i:] + w[:i] == v:
            u = sign(m * (f - m))
            if c and c != u:
                return 0, v, 0
            c = u
        m += odd[x]
    return c, v, f % 2


def add(row, w, r):
    s = []
    o = []
    for z in w:
        d, v, p = cyclic(z)
        if not d:
            return
        if p:
            if v in o:
                return
            for a in o:
                if a > v:
                    r = -r
            o.append(v)
        s.append(v)
        r *= d
    row[tuple(sorted(s))] += r


def read():
    letters = [key(*x) for x in data["letters"]]
    out = defaultdict(int)
    for i, x, q in D["full_polynomial"]:
        w = tuple(bytes(letters[j] for j in z) for z in data["words"][i])
        add(out, w, x * (tot // q))
    return out


def op(row, bit, dot):
    # dot = 0 is the adjoint of appending this flavour. -3 appends it.
    # Positive dot replaces it by the flavour. -1,-2 are the reverse maps.
    # At any step in the return, each raised dotted total is at most four.
    if dot in (-1, -2):
        assert all(sum(unpack(i)[-dot - 1] for z in w for i in z) < 4 for w in row)
    sub = {}
    for i in range(200):
        p, q, m = unpack(i)
        c = sign((m // (bit * 2)).bit_count())
        if dot == -3 and not m & bit:
            sub[i] = (key(p, q, m + bit), c)
        if dot in (-1, -2) and m & bit and (p, q)[-dot - 1] < 4:
            sub[i] = (
                key(p + (dot == -1), q + (dot == -2), m - bit),
                c * ((p, q)[-dot - 1] + 1),
            )
        if dot > 0 and not m & bit and (p, q)[dot - 1]:
            sub[i] = (key(p - (dot == 1), q - (dot == 2), m + bit), c)
        if not dot and m & bit and p + q + m.bit_count() > 1:
            sub[i] = (key(p, q, m - bit), c * (p + q + m.bit_count() - 1))
    out = defaultdict(int)
    for w, r in row.items():
        for u, t in enumerate(w):
            for j, x in enumerate(t):
                if x in sub:
                    y, k = sub[x]
                    z = t[:j] + bytes([y]) + t[j + 1 :]
                    add(out, w[:u] + (z,) + w[u + 1 :], r * k)
                if odd[x]:
                    r = -r
    return {w: r for w, r in out.items() if r}


def digest(row):
    d = hashlib.sha256()
    for w in sorted(row):
        d.update(
            b"|".join(t.hex().encode() for t in w) + b":" + str(row[w]).encode() + b"\n"
        )
    return d.hexdigest()


def frame():
    raw = b"".join(
        i.read_bytes()
        for i in sorted((src / "artifact_chunks").glob("frames.json.gz.part*"))
    )
    assert (
        hashlib.sha256(raw).hexdigest()
        == "268c11ecfc8dc4feebf74d4e9668a5db504bf89cd068280fb49159054fe0ec4d"
    )
    basis = []
    matrix = {}
    for z in json.loads(gzip.decompress(raw))["7"]:
        n = len(basis)
        basis.extend(z["indices"][j] for j in z["basis_rows"])
        for j, col in zip(z["indices"], z["coordinates"], strict=True):
            matrix[j] = [(i + n, F(x, d)) for i, x, d in col]
    assert [matrix[k] for k in basis] == [[(i, 1)] for i in range(len(basis))]
    return matrix


def finite(data, row):
    a = data["cochains"]["7"]
    letters = [key(*x) for x in data["letters"]]
    h = Counter(r[0] for w in a for r in w)
    images = {}
    for i in h:
        z = tuple(bytes(letters[j] for j in t) for t in data["words"][i])

        w = defaultdict(int)
        add(w, z, 1)
        ((target, coef),) = w.items()
        assert target not in images
        images[target] = (i, coef)
    U = {images[k][0]: v * images[k][1] for k, v in row.items()}
    f = frame()
    R = defaultdict(F)
    for i, v in enumerate(a):
        j, c, d = next(u for u in v if h[u[0]] == 1)
        n = F(U.get(j, 0) * d, c * tot)
        if n:
            for r, x, y in v:
                U[r] = U.get(r, 0) - n * tot * x / y
            for r, b in f[i]:
                R[r] += b * n
    assert not any(U.values())
    return {k: v for k, v in R.items() if v}


def check(data, row):
    Fout = finite(data, row)
    dual = {j: F(x, d) for j, x, d in D["dual"]}
    print(
        "terms", len(Fout), "pairing", sum(r * dual.get(i, 0) for i, r in Fout.items())
    )
    return Fout


def maps():
    raw = b"".join(
        i.read_bytes()
        for i in sorted((src / "artifact_chunks").glob("maps.json.gz.part*"))
    )
    assert (
        hashlib.sha256(raw).hexdigest()
        == "ca6672bb5267f9bd98ac282b5e25edc9ba1795369996c58a7c956174be9fc37b"
    )
    return json.loads(gzip.decompress(raw))


def sparse(entries):
    return {i: F(x, d) for i, x, d in entries}


def act(col, m):
    out = defaultdict(F)
    for r, c in col.items():
        for i, x, d in m[r]:
            out[i] += c * x / d
    return {i: c for i, c in out.items() if c}


def solve(back):
    m = maps()
    cols = [sparse(x) for x in m["6"]["finite"] + D["finite_proper"]] + [
        sparse(D["representative"])
    ]
    assert len(cols) == 1203
    dual = sparse(D["dual"])

    def test(r):
        return sum(c * dual.get(k, 0) for k, c in r.items())

    assert all(test(x) == 0 for x in cols[:-1]) and test(cols[-1]) == 1
    assert all(test(sparse(x)) == 0 for x in D["finite_products"])
    assert test(back) == 1920 and not act(back, m["7"]["finite"])
    assert not act(cols[-1], m["7"]["finite"])
    indices = D["closed_span_independent_indices"][:-1] + [1202]
    pivots = D["dual_columns"]
    assert indices[825:] == list(range(1169, 1203))
    path = base / "return.json"
    if "--solve" not in sys.argv:
        vec = sparse(json.loads(path.read_bytes()))
    else:
        from flint import fmpz_mat

        C = [cols[i] for i in indices]

        def gcd(r):
            return math.lcm(*(v.denominator for v in r.values()))

        d = [gcd(r) for r in C]
        t = gcd(back)
        idj = {k: i for i, k in enumerate(pivots)}
        B = fmpz_mat(len(pivots), len(indices))
        for i, v in enumerate(C):
            for j, k in v.items():
                if j in idj:
                    B[idj[j], i] = int(k * d[i])
        x = B.solve(fmpz_mat(len(pivots), 1, [int(back.get(j, 0) * t) for j in pivots]))
        vec = {
            i: F(int(u.numerator) * n, int(u.denominator) * t)
            for i, u, n in zip(indices, x.entries(), d)
            if u
        }
        assert vec == sparse(json.loads(path.read_bytes()))
    print(
        "nonzero boundaries, products, B05 coefficient",
        sum(i < 1169 for i in vec),
        sum(1169 <= i < 1202 for i in vec),
        vec[1202],
    )
    assert set(vec) <= set(indices)
    assert (
        sum(i < 1169 for i in vec),
        sum(1169 <= i < 1202 for i in vec),
        vec[1202],
    ) == (819, 30, 1920)
    res = defaultdict(F, back)
    for j, u in vec.items():
        for k, v in cols[j].items():
            res[k] -= u * v
    assert not any(res.values())
    print("all 1896 coordinates agree")


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    assert sys.argv[1:] in ([], ["--solve"])
    row = read()
    assert check(data, row) == sparse(D["representative"])
    print("input", len(row), digest(row))
    for a, n in zip(
        [
            (1, 0),
            (2, 1),
            (2, 2),
            (4, 1),
            (4, 2),
            (4, -2),
            (4, -1),
            (2, -2),
            (2, -1),
            (1, -3),
        ],
        (5893, 19000, 29621, 75673, 88204, 75673, 29621, 19000, 5893, 24999),
        strict=True,
    ):
        row = op(row, *a)
        assert len(row) == n
        print(a, len(row), digest(row))
    solve(check(data, row))


if __name__ == "__main__":
    main()
