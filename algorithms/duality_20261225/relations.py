"""Force simultaneous physical relations from lower levels, allowing all dot shifts."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OTHER = ROOT / "sp3_window_20261221/level30"
sys.path.insert(0, str(OTHER))
import span  # noqa: E402

TARGETS = ("DCCB", "ECCAA")


def check(p):
    span.p = p
    for label in TARGETS:
        name = label + "-10"
        parts = {1: [], 2: []}
        A = span.read(6, name)
        D = span.read(3, name)
        n = A.nrows()
        start = 0
        parents = []
        for line in Path("source", name).read_text().splitlines():
            s, y, h = line.split()
            key = s + "-" + y
            assert int(h) == 1 or int(h) % 2 == 0
            picks = list(map(int, Path("pick", key).read_text().split()))
            first = span.cols(span.read(6, key), picks)
            finite = span.cols(span.read(3, key), picks)
            assert first.rank() == first.nrows() == len(picks)
            assert finite.rank() == finite.nrows()
            K, k = finite.nullspace()
            if k:
                indices = range(start, start + len(picks))
                v = span.cols(K, range(k))
                X = span.cols(A, indices) * v
                assert not span.cols(D, indices) * v
                parents.append((s, int(y), k, X.rank()))
                parts[1 if h == "1" else 2].append(X)
            start += len(picks)
        assert start == A.ncols() == D.ncols()
        a, b = (span.concatenate(n, v) for v in parts.values())
        both = span.concatenate(n, [a, b])
        z = A.rank(), D.rank(), a.rank(), b.rank(), both.rank()
        print(p, name, "large, diagonal, translations, products, joint", z, flush=True)
        print("parents", parents, flush=True)
        assert z[0] == n and z[1] == D.nrows()
        assert z == {"DCCB": (13, 6, 5, 3, 7), "ECCAA": (87, 71, 14, 3, 16)}[label]
        assert z[4] == z[0] - z[1]
        assert (
            parents
            == {
                "DCCB": [
                    ("CCBB", 8, 1, 1),
                    ("DCBA", 8, 1, 1),
                    ("DCBB", 10, 4, 4),
                    ("DCC", 8, 1, 1),
                    ("DCCA", 10, 1, 1),
                ],
                "ECCAA": [
                    ("DCBAA", 8, 1, 1),
                    ("DCCA", 8, 1, 1),
                    ("DCCAA", 10, 3, 3),
                    ("ECBA", 8, 1, 1),
                    ("ECBAA", 10, 9, 9),
                    ("ECCA", 10, 9, 9),
                ],
            }[label]
        )


def main():
    # Retain only the two required diagrams and their subdiagrams in
    # the rank-three engine. No quartic operation is needed at length ten.
    file = OTHER / "planes.py"
    s = file.read_text()
    assert s.count("    tags = ") == 1
    s = (
        s[: s.index("    tags = ")]
        + "    tags = "
        + repr(list(TARGETS))
        + "\n"
        + s[s.index("    s = s[: s.index") :]
    )
    keep = '        call([sys.executable, "-B", HERE / "span.py", p])'
    assert s.count(keep) == 1
    s = s.replace(keep, "        with chdir(work):\n            check(int(p))")
    s = s.replace('"y <= 12"', '"y <= 10"').replace('"n - y <= 5"', '"n - y <= 3"')
    from contextlib import chdir

    env = dict(__file__=str(file), __name__="make_parents", check=check, chdir=chdir)
    exec(compile(s, str(file), "exec"), env)
    with TemporaryDirectory() as d:
        env["run"](Path(d).resolve())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
