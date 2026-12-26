"""Check all six spaces at each endpoint independently of the prefix frames."""

from functools import cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "window"))
from charges import code, contents, skew  # noqa: E402


@cache
def trace(g, r, c, cyc):
    assert sum(cyc) <= 10
    v = sum(
        x * n * skew.skew(t, u, k)
        for k, x in skew.expand(g, cyc).items()
        for (t, u), n in skew.loss(g, r, c, sum(cyc)).items()
    )
    assert v % 2 ** len(cyc) == 0
    return v // 2 ** len(cyc)


if __name__ == "__main__":
    skew.trace = trace
    for g, want in [
        ("B", [(79317, 41858, 8819), (10228, 5743, 1230)]),
        ("C", [(92552, 47256, 9703), (14647, 7884, 1620)]),
    ]:
        for t, dims in zip([(6, 5, 3, 2), (5, 4, 2, 2, 2)], want):
            measured = tuple(
                sum(
                    n * skew.multiplicity(g, 4, y - 8, h)
                    for h, n in contents(t, y).items()
                )
                for y in range(sum(t) - 2, sum(t) + 1)
            )
            assert measured == dims
            print(g, code(t), *measured, flush=True)
