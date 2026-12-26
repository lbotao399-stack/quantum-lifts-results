"""End-to-end rational test, from a clean copy of the trace chart."""

import os
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
import symbols
import marks
import overlap
import cycles
import crossing


def stable():
    p = Path.cwd()
    with TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            symbols.chart.construct()
            symbols.chart.check()
            return marks.image(symbols.get())
        finally:
            os.chdir(p)


def verify():
    if not __debug__:
        raise RuntimeError("enable assertions")
    m = stable()
    overlap.verify()
    a, b = map(crossing.image, cycles.inputs())
    i, j = 68725800960, 68870737920
    for z in (a, b, m):
        print("pure coefficients", len(z), z[i], z[j])
    det = a[i] * b[j] - a[j] * b[i]
    print("minor", det)
    assert det == -516096
    f = F(a[i], m[i])
    assert f and not cycles.combine([a, m], [1, -f])
    print("full equality", len(m), f)
    print("annihilator 609 940")


if __name__ == "__main__":
    verify()
