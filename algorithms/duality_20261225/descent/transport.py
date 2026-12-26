"""Deletion of the first-scalar quadratic on two adjacent ideal complexes."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from subprocess import PIPE
from hashlib import sha256
from flint import nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "window"))
from charges import code, sizes, OLD  # noqa: E402
from matrices import call, old  # noqa: E402


def compile_cpp(d):
    for f in [*sorted(old.SRC.glob("*.cpp")), old.SRC / "identities.py"]:
        (d / f.name).write_bytes(f.read_bytes())
    call(d, "patch", "-s", "-p0", "-i", old.THIRD)
    src = (OLD / "profiles.cpp").read_text()
    (d / "profiles.hpp").write_text(src[: src.index("int main(")])
    (d / "removal.cpp").write_bytes((HERE / "removal.cpp").read_bytes())
    old.colour.HERE = d
    old.colour.compile_in(d, ["removal"])


def typ(g, r):
    return (2 * r - 2, 3, 3, 2) if g == "B" else (2 * r - 3, 2, 2, 2, 2)


def combined(d, g, r):
    tails = {}
    frames = {}
    for rank in (r, r - 1):
        name = code(typ(g, rank))
        p = call(
            d,
            sys.executable,
            "-B",
            HERE.parent / "window/prefixes.py",
            str(rank),
            g,
            name,
            stdout=PIPE,
        )
        a = p.stdout.splitlines()
        n = int(a[0].split()[1])
        for v in a[1 : n + 1]:
            y = int(v.split()[0])
            tails[y] = v
        for v in a[n + 1 :]:
            t, c, k = v.split()
            assert frames.setdefault((t, c), k) == k
    with (d / "input").open("w") as f:
        print(g, len(tails), file=f)
        for y in sorted(tails):
            print(tails[y], file=f)
        for (t, c), k in sorted(frames.items()):
            print(t, c, k, file=f)


def stack(*matrices):
    n = matrices[0].ncols()
    return nmod_mat(
        sum(x.nrows() for x in matrices),
        n,
        [v for x in matrices for v in x.entries()],
        matrices[0].modulus(),
    )


def multiple(q, u):
    # Rank of the induced map on the kernel of q, modulo the columns of u[1].
    a, b = u
    null, k = q.nullspace()
    assert k == q.ncols() - q.rank() and not (q * null).rank()
    z = a * null
    return stack(z.transpose(), b.transpose()).rank() - b.rank()


def test(base, g, r, p):
    with TemporaryDirectory(dir=base) as sub:
        d = Path(sub)
        combined(d, g, r)
        args = [base / "removal", "input", str(p), str(r), code(typ(g, r))]
        run = call(d, *args, stdout=PIPE)
        out = {
            s.split()[0]: list(map(int, s.split()[1:]))
            for s in run.stdout.splitlines()
            if s.startswith(("sizes ", "rows "))
        }
        a, b, c, A, B, C = out["sizes"]
        assert (a, b, c) == sizes(g, r, typ(g, r))[-3:]
        assert (A, B, C) == sizes(g, r - 1, typ(g, r - 1))[-3:]
        digest = sha256()

        def read(s, h, n):
            raw = (d / s).read_bytes()
            digest.update(raw)
            return nmod_mat(h, n, list(memoryview(raw).cast("b")), p)

        lo, low = read("lo", B, A), read("low", C, B)
        hi, high = read("hi", b, a), read("high", c, b)
        D, E = read("D", B, b), read("E", C, c)
        assert not (low * D * hi).rank()
        assert D.rank() == B and E.rank() == C
        assert stack((D * hi).transpose(), lo.transpose()).rank() == lo.rank()
        h = b - hi.rank() - high.rank()
        k = B - lo.rank() - low.rank()
        s = multiple(high, (D, lo))
        expected = {
            "B": {3: (306, 86), 4: (701, 247), 5: (822, 307), 6: (832, 312)},
            "C": {3: (25, 4), 4: (55, 16), 5: (59, 18)},
        }[g]
        assert (hi.rank(), high.rank()) == expected[r]
        assert (lo.rank(), low.rank()) == expected[r - 1]
        assert s == k
        print(
            g,
            r,
            p,
            "splits",
            hi.rank(),
            high.rank(),
            lo.rank(),
            low.rank(),
            "cohomology",
            h,
            k,
            s,
            flush=True,
        )
        if g == "C":
            m, M = (
                read("upper-rows", out["rows"][0], b),
                read("lower-rows", out["rows"][1], B),
            )
            x, y = stack(high, m), stack(low, M)
            data = (
                b - hi.rank() - x.rank(),
                B - lo.rank() - y.rank(),
                multiple(x, (D, lo)),
                stack(x, M * D).rank() - x.rank(),
            )
            assert data == (1, 1, 1, 0)
            print("symbols", *data, flush=True)
        print("digest", digest.hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as tmp:
        base = Path(tmp).resolve()
        compile_cpp(base)
        for g, last in [("C", 5), ("B", 6)]:
            for r in range(4, last + 1):
                for p in [251, 239]:
                    test(base, g, r, p)
