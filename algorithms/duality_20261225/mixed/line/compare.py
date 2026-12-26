"""Recover the two product columns in the fixed rational chart."""

from pathlib import Path
from fractions import Fraction
from hashlib import sha256
from tempfile import TemporaryDirectory
from flint import nmod_mat
from frame import FRAME
from engine import HERE, build, tables, run


def reduce(p):
    with (HERE / "projection.txt").open() as f:
        assert next(f).split() == ["2", "69"]
        m = nmod_mat(2, 69, p)
        for line in f:
            i, j, v = line.split()
            x = Fraction(v)
            m[int(i), int(j)] = x.numerator * pow(x.denominator, -1, p) % p
    assert m.rank() == 2
    return m


def compare(d, p):
    M = reduce(p)
    vals = []
    frame = nmod_mat(
        2, 2, [int(x.p) * pow(int(x.q), -1, p) % p for x in FRAME.entries()], p
    )
    assert frame.det()
    for g, n in [("B", 2), ("C", 3)]:
        w = d / (g + str(p))
        x = (w / "eval").read_bytes()
        z = M * nmod_mat(69, n, list(memoryview(x).cast("b")), p)
        assert z.rank() == 2
        if g == "C":
            assert z[0, 1] * z[1, 2] != z[1, 1] * z[0, 2]
        digest = sha256(
            b"".join(
                (w / f).read_bytes()
                for f in (["pre", "unit"] if g == "B" else [])
                + ["right", "part", "check", "eval"]
            )
        ).hexdigest()
        print(g, p, "data", digest)
        print(g, p, "columns", *(f"({z[0, j]},{z[1, j]})" for j in range(n)))
        coords = frame.inv() * z
        assert coords[0, 0] and 940 * coords[1, 0] + 609 * coords[0, 0] == 0
        if g == "B":
            assert coords[0, 1] and not coords[1, 1]
        print(g, p, "chart", *(f"({coords[0, j]},{coords[1, j]})" for j in range(n)))
        vals.append((int(z[0, 0]), int(z[1, 0])))
    (a, b), (c, e) = vals
    assert a and c
    det = (a * e - b * c) % p
    print(
        "determinant",
        p,
        det,
        "ratios",
        b * pow(a, -1, p) % p,
        e * pow(c, -1, p) % p,
        flush=True,
    )
    assert not det


def compute(d, g, p):
    w = d / (g + str(p))
    w.mkdir()
    for k in (["source", "routes"] if g == "B" else []) + ["main", "symbol"]:
        cmd = [d / k if k in ("source", "routes") else d / "product", d / (g + k), p]
        if k == "main":
            cmd += ["first"]
        if k == "symbol":
            cmd += ["symbol", HERE / "paths.txt"]
        data = run(*cmd, cwd=w, capture_output=False, stdout=-1).stdout
        for line in data.splitlines():
            if line.startswith(
                (
                    "orthogonal ",
                    "angular ",
                    "low ",
                    "split ",
                    "route ",
                    "universal ",
                    "sym ",
                    "rank ",
                    "chosen ",
                    "consistency ",
                    "adjust ",
                )
            ):
                print(
                    g,
                    p,
                    line.split(" cpu ")[0]
                    if not line.startswith("rank ")
                    else "split rank " + line.split()[1],
                    flush=True,
                )
        for f in w.glob("p[A-Z]*-[0-9]*-[0-9]*"):
            f.unlink()


def main():
    with TemporaryDirectory() as tmp:
        d = Path(tmp).resolve()
        build(d)
        tables(d)
        for p in (251, 239, 233, 229, 227, 223, 211):
            for g in "BC":
                compute(d, g, p)
            compare(d, p)


if __name__ == "__main__":
    main()
