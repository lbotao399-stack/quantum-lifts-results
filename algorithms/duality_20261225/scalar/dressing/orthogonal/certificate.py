"""Read integer highest sections and a residue-class linear functional."""

from pathlib import Path
import gzip
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "mixed/orthogonal"))
from section import code  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")

SOURCE = code("IBBBB")
TARGET = code("JCCB")
P = 251


def factor(f):
    return (
        f[0],
        -1 if f[1] == "s" else int(f[1]),
        tuple(int(j) - 1 for j in f[2:]),
    )


def vector(stream, n):
    v = {}
    for _ in range(int(n)):
        c, *s = stream.readline().split()
        w = tuple(map(factor, s))
        assert w not in v and int(c)
        v[w] = int(c)
    return v


def read():
    result = []
    with gzip.open(HERE / "vectors.txt.gz", "rt", encoding="ascii") as stream:
        for key in ["X", "T6", "T4", "T4", "T2", "T2", "row"]:
            tag, n = stream.readline().split()
            assert tag == key
            result.append(vector(stream, n))
        assert not stream.read()
    return result[0], result[1:-1], result[-1]


def residue(x):
    return x.numerator * pow(x.denominator, -1, P) % P


def pair(row, v):
    return residue(sum(c * row.get(w, 0) for w, c in v.items()))
