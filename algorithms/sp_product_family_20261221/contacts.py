"""Construct the full closed-relation basis over Q. Re-evaluate every signed cut and join."""

from shared import HERE, build
from detector import detector, q
import ordered
import sp
from flint import nmod_mat, fmpz_mat, fmpq_mat
from pathlib import Path
from tempfile import TemporaryDirectory
from math import lcm
from fractions import Fraction
import ctypes
import itertools
import json
import subprocess


def basis(work):
    lib = ctypes.CDLL(str(work / "paths.so"))
    action = lib.tabulate
    action.argtypes = [ctypes.c_int] * 5
    action.restype = ctypes.c_char_p
    domain, h, raw, rows = sp.parse(action(5, 1, 2, 2, 0).decode())
    sel = sp.basis(raw, len(h))
    assert (len(domain), len(h), sel["rank"]) == (4701, 526, 315)
    print("raw minor", sel["rank"], sel["residue"])
    sel = sel["columns"]
    diff = {k: v for k, v in rows.items() if k.startswith("t")}
    stable = {k: v for k, v in rows.items() if k.startswith("s")}

    def pivrows(data):
        cols = {k: i for i, k in enumerate(sel)}
        a = {}
        for k, v in data.items():
            y = {cols[j]: n for j, n in v.items() if j in cols}
            if y:
                a[k] = y
        z = sp.basis(a, len(sel))
        print("minor", z["rank"], z["residue"])
        return z["rows"]

    out = pivrows(diff)
    both = pivrows({**{k: diff[k] for k in out}, **stable})
    idx = [k for k in both if k[0] == "s"]
    assert len(out) == 188 and len(idx) == 11
    tests = [rows[k] for k in out + idx]
    matrix = nmod_mat([[v.get(j, 0) for j in sel] for v in tests], sp.prime)
    ids = [sel[j] for j in sp.piv(matrix)]
    square = fmpz_mat([[v.get(j, 0) for j in ids] for v in tests])
    det = int(square.det()) % sp.prime
    print("joint determinant", det)
    assert det
    inv = fmpq_mat(square).inv()
    columns = []
    for i, k in enumerate(idx, len(out)):
        den = lcm(*[int(inv[j, i].q) for j in range(len(ids))])
        x = [0] * len(h)
        for j, n in enumerate(ids):
            x[n] = int(inv[j, i] * den)
        assert all(sp.dot(v, x) == 0 for v in diff.values())
        assert [sp.dot(rows[v], x) for v in idx] == [den * int(v == k) for v in idx]
        a = sp.mix(h, x)
        recipe = {domain[j]: v for j, v in a.items()}
        print("pivot", i - len(out), k, "entry", den, "paths", len(recipe), flush=True)
        columns.append(recipe)
    assert columns[7] == json.loads((HERE / "relation.json").read_text())
    return columns


def code(t):
    return 8 * t[0] + 16 * t[1] + sum(1 << i for i in t[2])


def rules():
    row = detector()

    def letters(k):
        return tuple(i for i in range(3) if (k >> i) & 1)

    pairs = []
    for i, j in itertools.product(range(1, 8), repeat=2):
        a, b = letters(i), letters(j)
        t = ordered.terms(a, b)
        assert sorted(t) == sorted(q.pair_rule(a, b))
        for s, v, w in t:
            pairs.append((i, j, s, code(v), code(w)))
    assert len(pairs) == 124 and len(row) == 968
    assert sum(x.denominator == 3 for x in row.values()) == 584
    assert min(map(len, row)) == 3
    data = [str(len(pairs)), *(" ".join(map(str, r)) for r in pairs), str(len(row))]
    for w, n in row.items():
        # Three clears the detector denominator. The pair itself carries a half.
        assert 3 * n == int(3 * n)
        data.append(f"{len(w)} {int(3 * n)}")
        for t in w:
            data.append(" ".join(map(str, [len(t), *map(code, t)])))
    return data


def check(work):
    build(work)
    columns = basis(work)
    prefix = rules()
    numbers = []
    for i, z in enumerate(columns):
        print("basis", i, flush=True)
        data = [*prefix, str(len(z)), *(f"{k} {n}" for k, n in z.items())]
        out = subprocess.check_output(
            [work / "verify"], input="\n".join(data) + "\n", text=True
        )
        assert "classical derivative 0" in out
        a, b, c = [
            Fraction(int(t.split()[-1]), 6)
            for t in out.splitlines()
            if "numerator" in t
        ]
        assert b + c == 0
        print(
            out.splitlines()[0],
            "closed",
            "inherited",
            a,
            "loop",
            b,
            "emitted trace",
            c,
            flush=True,
        )
        numbers.append(a)
    assert numbers == [18247680, 0, 0, 0, 0, -18247680, 0, 18247680, 0, 0, 0]
    print("rank 1, contact combination zero on all eleven classes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as work:
        check(Path(work))
